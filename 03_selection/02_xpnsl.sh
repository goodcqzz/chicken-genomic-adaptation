#!/bin/bash
# selscan XP-nSL 按染色体, 2 并行 x 8 线程
source ~/miniconda3/etc/profile.d/conda.sh
conda activate mybios
cd "${PROJ_ROOT:-.}/02.GEA_1555_imputed/10.selection"

one() {
  c=$1
  [ -f xpnsl_chr$c.out ] && { echo "chr$c skip"; return; }
  bcftools view -r $c -Oz -o /tmp/n$c.vcf.gz phased_N.vcf.gz 2>/dev/null
  bcftools view -r $c -Oz -o /tmp/s$c.vcf.gz phased_S.vcf.gz 2>/dev/null
  selscan --xpnsl --vcf /tmp/n$c.vcf.gz --vcf-ref /tmp/s$c.vcf.gz \
          --out /tmp/xp_chr$c --threads 8 > /dev/null 2>&1
  cp /tmp/xp_chr$c.xpnsl.out xpnsl_chr$c.out 2>/dev/null \
    && echo "chr$c done $(date +%H:%M)" || echo "chr$c FAIL"
  rm -f /tmp/n$c.vcf.gz /tmp/s$c.vcf.gz /tmp/xp_chr$c*
}
export -f one
export -n _

seq 1 28 | xargs -P 2 -I CHR bash -c 'one CHR'
cat xpnsl_chr*.out > xpnsl_N.xpnsl.out
echo "TOTAL: $(wc -l < xpnsl_N.xpnsl.out) loci"
