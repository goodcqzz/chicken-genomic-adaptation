#!/bin/bash
# Selection-signal pipeline on imputed autosome data (N vs S cluster contrast)
# Inputs : ../01.vcf_qc/1555_imp_qc.{bed,bim,fam}, popN.txt, popS.txt (FID_IID)
# Outputs: sel_auto.vcf.gz, windowed FST / pi(N) / pi(S) / XP-nSL
# Env    : BEAGLE_JAR  path to beagle.jar (default: beagle.jar in the working directory)
set -eo pipefail
source ~/miniconda3/etc/profile.d/conda.sh
conda activate mybios
cd "${PROJ_ROOT:-.}/02.GEA_1555_imputed/10.selection"

echo "[$(date +%H:%M:%S)] step1: bed -> autosome VCF (chr1-28, MAF>=0.05)"
if [ ! -f sel_auto.vcf.gz ]; then
  plink --bfile ../01.vcf_qc/1555_imp_qc --chr-set 38 no-xy no-mt --allow-extra-chr \
        --chr 1-28 --maf 0.05 --recode vcf-iid bgz --out sel_auto > plink_vcf.log 2>&1
  tabix -f -p vcf sel_auto.vcf.gz
fi

# sample lists: VCF 样本名即 FID_IID, 直接用原始文件

echo "[$(date +%H:%M:%S)] step2: windowed Weir-Cockerham FST (50kb/10kb)"
vcftools --gzvcf sel_auto.vcf.gz \
  --weir-fst-population popN.txt --weir-fst-population popS.txt \
  --fst-window-size 50000 --fst-step 10000 --out win50k_fst

echo "[$(date +%H:%M:%S)] step3: nucleotide diversity windows (N, S)"
vcftools --gzvcf sel_auto.vcf.gz --keep popN.txt --window-pi 50000 \
         --window-pi-step 10000 --out win50k_piN
vcftools --gzvcf sel_auto.vcf.gz --keep popS.txt --window-pi 50000 \
         --window-pi-step 10000 --out win50k_piS

echo "[$(date +%H:%M:%S)] step4: beagle phasing per chromosome"
BEAGLE_JAR="${BEAGLE_JAR:-beagle.jar}"
if [ ! -f sel_auto.phased.vcf.gz ]; then
  for c in $(seq 1 28); do
    echo "  phasing chr$c"
    java -Xmx8g -jar "$BEAGLE_JAR" \
         gt=sel_auto.vcf.gz chrom=$c out=phased_chr$c nthreads=2 \
         > beagle_chr$c.log 2>&1
  done
  bcftools concat --allow-overlaps -O z -o sel_auto.phased.vcf.gz phased_chr*.vcf.gz
  tabix -f -p vcf sel_auto.phased.vcf.gz
fi

echo "[$(date +%H:%M:%S)] step5: XP-nSL"
selscan --xpnsl --vcf sel_auto.phased.vcf.gz \
        --pop1 popN.txt --pop2 popS.txt \
        --out xpnsl --threads 8 > selscan.log 2>&1 || \
  { echo "selscan hap-list retry with _0/_1 suffixes"; \
    awk '{print $1"_0"; print $1"_1"}' popN.txt > popN.haps; \
    awk '{print $1"_0"; print $1"_1"}' popS.txt > popS.haps; \
    selscan --xpnsl --vcf sel_auto.phased.vcf.gz \
            --pop1 popN.haps --pop2 popS.haps \
            --out xpnsl --threads 8 > selscan.log 2>&1; }

echo "[$(date +%H:%M:%S)] ALL SELECTION STEPS DONE"
ls -la
