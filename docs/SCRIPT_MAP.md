# Script map

Each step of the pipeline maps to one script below. Paths are relative to the
repository root; data paths are relative to `DATA_ROOT`.

## Starting point

Genotype extraction, QC, LD pruning and the preparation of the GEA genotype matrices are
not part of this repository. The PLINK files under `01.vcf_qc/` and the `rda_*`,
`lfmm_geno.txt` and `snp_info_ldprune.tsv` matrices under `02.gea/` are therefore inputs
to the scripts below, not outputs of any script here.

## 1. Population structure and diversity

| Script | Inputs | Outputs |
|---|---|---|
| `01_structure/02_nj_tree.R` | Nei distance matrix | Newick tree for iTOL |
| `01_structure/03_dapc_fct.R` | `chip_pruned_raw.raw`, `05.future_offset/integration_breeds_full_1_33.tsv` | DAPC cross-validation table |
| `01_structure/04_fct_permutation.py` | PLINK bed set, `integration_breeds_full_1_33.tsv` | FCT null distribution, empirical P |
| `01_structure/01_plink2_wc_fst.sh` | VCF, population file | FST matrix and summary |
| `01_structure/05_region_fst.py` | PLINK bed set, FST matrix, `pop_region_abbr.csv` | regional and pairwise tables |
| `01_structure/06_snmf.R`, `01_structure/07_snmf_curve.R` | PLINK bed set | cross-entropy across K = 1 to 8 |
| `01_structure/08_mtdna_regional.py` | Miao et al. table, `00.raw_data/Pop.mean.2.Q.txt` | haplogroup frequencies, chi-square, correlates |

## 2. Genotype–environment association and candidates

| Script | Inputs | Outputs |
|---|---|---|
| `02_gea/01_lfmm2_pcadapt_rda.R` | `geno_ldprune.raw` and PLINK files, `env_current_55pop.csv` | `GEA_results_allSNPs.csv`, `GEA_candidates_union.csv` |
| `02_gea/02_partial_rda.R` | `rda_*` matrices, `pop_metadata_55.csv` | variance partition (climate, geography, shared) |
| `02_gea/03_lfmm_k_sensitivity.R` | `lfmm_geno.txt`, `snp_info_ldprune.tsv` | candidate retention across K = 1 to 5 |
| `02_gea/04_population_frequencies.py` | `1555_imp_qc.{bed,bim,fam}` | `allele_freq_55pop_allQC.tsv.gz` |
| `02_gea/05_annotate_candidates.py` | GEA results, GTF, molQTL table, frequencies, metadata | `candidate_snps_annotated.tsv`, `candidate_genes_priority_1_33.tsv` |
| `02_gea/06_ld_eqtl_integration.py` | candidate table, PLINK bim, molQTL table | `snp_eqtl_LD_links_exact.tsv`, gene tiers |

## 3. Selection signals

| Script | Inputs | Outputs |
|---|---|---|
| `03_selection/01_selection_signals.sh` | imputed VCF | 50 kb windows, top 5% union |
| `03_selection/02_xpnsl.sh` | phased VCF | per-chromosome XP-nSL |
| `03_selection/03_merge_selection_gea.py` | window tables, `GEA_candidates_union.csv` | Fisher exact overlap statistics |

## 4. Genomic offset and validation

| Script | Inputs | Outputs |
|---|---|---|
| `04_offset/01_genomic_offset.R` | `rda_*` and `lfmm_*` matrices, `env_current_55pop.csv`, `env_future_all.csv` | `genomic_offset.tsv`, `varpart.rds`, `rda_model_current.rds` |
| `04_offset/02_cross_validation.R` | `rda_*` matrices, `GEA_results_allSNPs.csv` | `offset_validation_per_fold.tsv` |
| `04_offset/03_integrate_offset.py` | `genomic_offset.tsv`, METAPOP2 tables, metadata | `integration_breeds_full_1_33.tsv` |

## 5. Functional enrichment

| Script | Inputs | Outputs |
|---|---|---|
| `05_enrichment/01_go_enrichment.py` | `candidate_genes_priority_1_33.tsv`, GAF, OBO | `enrichment_GO_strict.tsv` |
| `05_enrichment/02_kegg_enrichment.py` | candidate genes, Ensembl 105 xrefs, KEGG link file | `enrichment_KEGG_strict.tsv` |
| `05_enrichment/enrich_common.py` | annotation caches in `DERIVED_ROOT/07.candidate/` | shared mapping and statistics |

## 6. Shared figure theme

| Script | Notes |
|---|---|
| `06_figures/theme_R.R` | shared theme, colour constants, `save_fig()` |

## Environment variables used by each script

| Variable | Scripts |
|---|---|
| `PROJ_ROOT` | every R script (via `PROJ`), every Python script (via `PROJ`) |
| `DATA_ROOT` | Python scripts (`DATA`), R scripts use `file.path(PROJ, ...)` |
| `DERIVED_ROOT` | `02_gea/05_annotate_candidates.py`, `04_offset/03_integrate_offset.py`, `05_enrichment/enrich_common.py` |
| `BEAGLE_JAR` | `03_selection/01_selection_signals.sh` |
| `FIG_OUT` | `06_figures/theme_R.R` |

R scripts resolve data through `setwd(file.path(PROJ, ...))`, so `DATA_ROOT` is only
honoured by the Python side. If the data live outside the repository, set
`DATA_ROOT` and symlink the three data trees into `PROJ_ROOT`.
