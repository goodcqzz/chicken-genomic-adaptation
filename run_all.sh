#!/usr/bin/env bash
# Ordered driver for the analysis.
#
# The pipeline spans two runtimes. Steps marked [WSL] call bcftools, PLINK, selscan or
# tabix and were run under WSL with a conda environment; steps marked [R] and [PY] are
# platform independent.
#
# The QC-filtered, LD-pruned genotype files and the GEA genotype matrices must already
# exist under DATA_ROOT; no script in this repository generates them (see README).
#
# Required environment:
#   PROJ_ROOT     repository root
#   DATA_ROOT     root of 00.raw_data, 01.imputed_data, 02.GEA_1555_imputed
#   DERIVED_ROOT  intermediate results
set -euo pipefail

: "${PROJ_ROOT:=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}"
: "${DATA_ROOT:=$PROJ_ROOT}"
: "${DERIVED_ROOT:=$PROJ_ROOT/derived}"
export PROJ_ROOT DATA_ROOT DERIVED_ROOT
mkdir -p "$DERIVED_ROOT"

cd "$PROJ_ROOT"

step() { printf '\n[%s] %s\n' "$(date +%H:%M:%S)" "$*"; }

# ---------------------------------------------------------------- 1. structure
step "[WSL] Weir and Cockerham FST matrix"
bash 01_structure/01_plink2_wc_fst.sh \
     "$DATA_ROOT/01.imputed_data/1674.RJF.allchr_imput.CMP.DR20.8.restore_target.vcf.gz" \
     "$DATA_ROOT/00.raw_data/pop.group"
Rscript 01_structure/02_nj_tree.R        # [R] NJ tree
Rscript 01_structure/03_dapc_fct.R       # [R] DAPC
python 01_structure/04_fct_permutation.py
python 01_structure/05_region_fst.py
Rscript 01_structure/06_snmf.R           # [R] sNMF
Rscript 01_structure/07_snmf_curve.R     # [R] cross-entropy
python 01_structure/08_mtdna_regional.py

# ---------------------------------------------------------------- 2. GEA
step "[R] LFMM2, pcadapt and RDA"
Rscript 02_gea/01_lfmm2_pcadapt_rda.R
Rscript 02_gea/02_partial_rda.R
Rscript 02_gea/03_lfmm_k_sensitivity.R

step "[PY] allele frequencies, candidate annotation, LD-eQTL integration"
python 02_gea/04_population_frequencies.py
python 02_gea/05_annotate_candidates.py
python 02_gea/06_ld_eqtl_integration.py

# ---------------------------------------------------------------- 3. selection
step "[WSL] windowed FST and pi, XP-nSL"
bash 03_selection/01_selection_signals.sh
bash 03_selection/02_xpnsl.sh
python 03_selection/03_merge_selection_gea.py

# ---------------------------------------------------------------- 4. offset
step "[R] genomic offset and cross-validation"
Rscript 04_offset/01_genomic_offset.R
Rscript 04_offset/02_cross_validation.R

step "[PY] integration with METAPOP2 diversity"
python 04_offset/03_integrate_offset.py

# ---------------------------------------------------------------- 5. enrichment
step "[PY] GO and KEGG over-representation"
python 05_enrichment/01_go_enrichment.py
python 05_enrichment/02_kegg_enrichment.py

printf '\nDone. Results are under %s\n' "$DATA_ROOT/02.GEA_1555_imputed"
