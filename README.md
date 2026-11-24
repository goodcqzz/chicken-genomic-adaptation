# Genomic adaptation and genomic offset pipeline for Chinese indigenous chickens

Analysis pipeline for climate-associated genomic adaptation, run on whole-genome
genotype data and CHELSA bioclimatic layers. In order, it (i) summarises population
structure and diversity, (ii) runs genotype–environment association (GEA) scans and
annotates the candidate loci, (iii) scans for selection signals, (iv) projects genomic
offset under future climate scenarios and validates it by cross-validation, (v) integrates
the offset with METAPOP2 diversity estimates and (vi) tests the candidate genes for GO and
KEGG over-representation.

The pipeline starts from QC-filtered, LD-pruned genotype data. Extracting the samples from
the imputed VCF, the PLINK QC and LD pruning, and the preparation of the genotype matrices
are not part of this repository; the files they produce must already exist under
`DATA_ROOT` (see [Data layout expected](#data-layout-expected)).

This repository contains the analysis code only. Genotype data, intermediate result
tables and the derived candidate lists are not included (see
[Data availability](#data-availability)).

---

## Repository layout

```
01_structure/         NJ tree, DAPC, FCT permutation, WC FST, sNMF, mtDNA
02_gea/               LFMM2 / pcadapt / RDA, annotation, clines, LD-eQTL integration
03_selection/         windowed FST and pi, XP-nSL, overlap with GEA candidates
04_offset/            genomic offset, climatic envelope, cross-validation, integration
05_enrichment/        GO and KEGG over-representation analysis
06_figures/           shared ggplot2 theme and colour constants
docs/                 script map and review notes
run_all.sh            ordered driver for the whole pipeline
```

## Data layout expected

Scripts address data through environment variables, so the code itself carries no
absolute paths:

| Variable | Default | Contents |
|---|---|---|
| `PROJ_ROOT` | parent of the script directory | repository root |
| `DATA_ROOT` | `PROJ_ROOT` | the three data trees below |
| `DERIVED_ROOT` | `PROJ_ROOT/derived` | intermediate results and annotation caches |
| `BEAGLE_JAR` | `beagle.jar` | path to the Beagle jar used by `03_selection/01_selection_signals.sh` |

`DATA_ROOT` must mirror the original analysis tree, because several scripts address
sibling directories with relative paths such as `../01.vcf_qc`:

```
$DATA_ROOT/
├── 00.raw_data/                      # CRAI/PLINK matrices, Pop.mean.2.Q.txt
├── 01.imputed_data/                  # reference-panel imputed VCF used in the rerun
└── 02.GEA_1555_imputed/
    ├── 01.vcf_qc/                    # PLINK bed/bim/fam, LD-pruned set
    ├── 02.gea/                       # GEA results, rda_* and lfmm_* matrices
    ├── 03.candidate_annotation/      # GTF, molQTL table, candidate gene tables
    ├── 04.freq_latlong/              # per-breed allele frequencies
    ├── 05.future_offset/             # integrated offset table, region abbreviations
    ├── 09.figures_R/                 # theme_R.R, figure scripts
    ├── 10.selection/                 # windowed selection statistics
    └── 11.structure_support/         # structure support tables
```

The PLINK files under `01.vcf_qc/` and the `rda_*`, `lfmm_geno.txt` and
`snp_info_ldprune.tsv` matrices under `02.gea/` are required inputs; no script in this
repository writes them.

`DERIVED_ROOT` receives METAPOP2 outputs (`11.metapop/`) and the GO/KEGG annotation
caches (`07.candidate/`).

## Software

| Tool | Version | Used for |
|---|---|---|
| PLINK | 1.9 | VCF export from binary genotype files |
| PLINK2 | 2.0 | Weir and Cockerham FST (`--fst method=wc`) |
| Beagle | 5.2 / 5.4 | phasing |
| ADMIXTURE | 1.3 | ancestry proportions, K = 2 |
| sNMF | R package LEA | cross-entropy check across K = 1–8 |
| METAPOP2 | 2.4 | gene diversity, K_i, coancestry, leave-one-out ΔH_T |
| selscan | 2.0 | XP-nSL |
| VCFtools | 0.1.16 | per-site statistics |
| bcftools / tabix | 1.x | VCF handling |
| R | 4.4.1 | vegan, lfmm, pcadapt, ape, adegenet, ggplot2, patchwork |
| Python | 3.10+ | numpy, pandas, scipy, statsmodels, openpyxl |

CHELSA v2.1 provides the bioclimatic layers; ChickenGTEx provides molQTL records.
Neither is redistributed here; download instructions are in
[Data availability](#data-availability).

## Quick start

```bash
git clone https://github.com/goodcqzz/chicken-genomic-adaptation.git
cd chicken-genomic-adaptation
export PROJ_ROOT=$(pwd)
export DATA_ROOT=/path/to/data          # tree shown above
export DERIVED_ROOT=$PROJ_ROOT/derived
mkdir -p "$DERIVED_ROOT"

# order of execution is documented in docs/SCRIPT_MAP.md
Rscript 02_gea/01_lfmm2_pcadapt_rda.R
python 02_gea/05_annotate_candidates.py
Rscript 04_offset/01_genomic_offset.R
...
```

The shell scripts were run under WSL (Linux tools); the R and Python steps were run on
Windows. Scripts that call `bcftools`, `plink`, `selscan` or `tabix` require a POSIX
shell with those tools on `PATH`; the R and Python scripts are platform independent.

Random seeds are fixed inside the scripts that use permutation or cross-validation.

## Script map

See [docs/SCRIPT_MAP.md](docs/SCRIPT_MAP.md) for a table that maps every pipeline step
to the script that runs it, together with the inputs and outputs of each script.

## Data availability

| Resource | Where to obtain |
|---|---|
| 40K liquid-phase chip genotypes and imputed calls | not redistributed with this repository |
| CHELSA v2.1 bioclimatic layers | https://chelsa-climate.org/ |
| ChickenGTEx molQTL and TWAS records | https://ngdc.cncb.ac.cn/chickengtex/home |
| Mitochondrial control-region data | Miao et al. 2013, Heredity, Table S1 (PMC3668654); Sha et al. 2019; Gao et al. 2017; Ran et al. 2023 |
| GO annotation (GAF 2.2, 2026-07-28) | http://current.geneontology.org/annotations/ |
| KEGG pathway links | KEGG REST API, retrieved 2026-09-16 |
| Ensembl GRCg6a release 105 xrefs | https://ftp.ensembl.org/pub/release-105/tsv/gallus_gallus/ |

## Notes on reproducibility

- Genomic offsets are on the allele-frequency scale (0 to 1). The genotype matrices
  store dosages on 0 to 2, so both observed and predicted matrices are divided by two
  before distances are computed.
- ΔH_T is used as a signed quantity (METAPOP2 header: loss (+) or gain (−)).

## License

MIT. See [LICENSE](LICENSE).

## Contact

Please open an issue for problems with the code.
