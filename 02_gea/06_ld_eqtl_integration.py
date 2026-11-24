import os
PROJ = os.environ.get("PROJ_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
DATA = os.environ.get("DATA_ROOT", PROJ)
DERIVED = os.environ.get("DERIVED_ROOT", os.path.join(PROJ, "derived"))
# Tight SNP-gene-eQTL integration v2:
#  layer 1: candidate SNP --LD(r2>=0.6)--> eQTL variant exact match (platform overlap limited)
#  layer 2: gene-centric: candidate SNP inside the EMPIRICAL cis-eQTL interval of its target gene
#           (interval defined by that gene's actual eQTL variant positions in ChickenGTEx)
#  layer 3: eQTL tissue/effect summary per candidate gene
import pandas as pd, numpy as np, sys, re

sys.stdout.reconfigure(encoding='utf-8')
BASE = os.path.join(DATA, "02.GEA_1555_imputed")
ANN, QC = os.path.join(BASE, "03.candidate_annotation"), os.path.join(BASE, "01.vcf_qc")

cand = pd.read_csv(f'{ANN}/candidate_snps_annotated.tsv', sep='\t', dtype={'CHR': str})
ld = pd.read_csv(f'{QC}/cand_ld.ld', sep=r'\s+')
ld = ld[ld['SNP_A'] != ld['SNP_B']]
bim = pd.read_csv(f'{QC}/1555_imp_qc.bim', sep=r'\s+', header=None,
                  names=['CHR','SNP','CM','POS','A1','A2'], dtype={'CHR': str})
snp2al = {r.SNP: (r.A1, r.A2) for r in bim.itertuples()}
bim_keys = set(bim['CHR'] + ':' + bim['POS'].astype(str))

eq = pd.read_csv(f'{ANN}/eQTL_GRCg6a_mapped.tsv.gz', sep='\t',
                 dtype={'variantId': str, 'Start': int, 'End': int}).dropna(subset=['gene_id'])
eq['key'] = eq['variantId'] + ':' + eq['End'].astype(str)

# ---------- 0. platform overlap statistics ----------
uniq_eq = set(eq['key'])
print(f'eQTL unique variants: {len(uniq_eq)} | present in our 494K set: {len(uniq_eq & bim_keys)} '
      f'({len(uniq_eq & bim_keys)/len(uniq_eq)*100:.1f}%)')

# ---------- 1. LD-exact links (keep, they are gold-standard where they exist) ----------
agg = eq.groupby('key').agg(
    rsId=('rsId', 'first'), p_best=('pvalue', 'min'),
    n_tissue=('tissue', 'nunique'),
    target_genes=('gene_name', lambda s: ';'.join(sorted(set(s.dropna())))),
    sig_lmm=('significantInLmm', lambda s: (s.astype(str).str.lower() == 'yes').any()),
).reset_index()
eq_keys = set(agg['key'])
rows = []
for r in ld.itertuples():
    m = re.match(r'^(.+):(\d+)$', r.SNP_B)
    if not m: continue
    key = f'{m.group(1)}:{m.group(2)}'
    if key not in eq_keys: continue
    er = agg.set_index('key').loc[key]
    rows.append((r.SNP_A, r.SNP_B, r.R2, er['rsId'], er['p_best'], er['n_tissue'],
                 er['target_genes'], er['sig_lmm']))
hits = pd.DataFrame(rows, columns=['SNP', 'eqtl_snp', 'ld_r2', 'eqtl_rsId', 'eqtl_p',
                                   'n_tissue', 'eqtl_target_genes', 'sig_lmm'])
hits.to_csv(f'{ANN}/snp_eqtl_LD_links_exact.tsv', sep='\t', index=False)
print(f'\nLD-exact links: {len(hits)} pairs, {hits["SNP"].nunique()} candidate SNPs')
if len(hits): print(hits.sort_values('ld_r2', ascending=False).to_string(index=False))

# ---------- 2. gene-centric empirical cis-eQTL interval ----------
# for each gene: positions of its cis-eQTL variants -> interval [min, max] (cis only, within 1Mb of TSS)
gene_pos = eq[['variantId', 'End', 'gene_id', 'gene_name']].drop_duplicates()
gene_span = gene_pos.groupby(['variantId', 'gene_id', 'gene_name'])['End'].agg(['min', 'max']).reset_index()
gene_span.columns = ['chr', 'gene_id', 'gene_name', 'eqtl_lo', 'eqtl_hi']
print(f'\ngenes with mapped eQTL intervals: {len(gene_span)}')

cand2 = cand.copy()
cand2['pos_list'] = cand2.apply(lambda r: list(zip(str(r['gene_id']).split(';'),
                                                  str(r['gene_name']).split(';'))), axis=1)

def gene_interval_link(r):
    if r['gene_id'] == 'intergenic':
        return 'none', '', np.nan, np.nan
    ch = str(r['CHR'])
    out_tier, out_genes, lo_, hi_ = 'none', '', np.nan, np.nan
    gsub = gene_span[gene_span['chr'] == ch]
    for gid, gname in r['pos_list']:
        gg = gsub[gsub['gene_id'] == gid]
        if len(gg) == 0: continue
        lo, hi = gg.iloc[0]['eqtl_lo'], gg.iloc[0]['eqtl_hi']
        if lo - 2000 <= r['POS'] <= hi + 2000:   # candidate SNP inside gene's own eQTL interval
            out_tier = 'within_gene_eqtl_interval'
            out_genes = (out_genes + ';' if out_genes else '') + str(gname)
            lo_, hi_ = lo, hi
    return out_tier, out_genes, lo_, hi_

res2 = cand2.apply(gene_interval_link, axis=1, result_type='expand')
cand2[['eqtl_interval_link', 'eqtl_interval_genes', 'eqtl_interval_lo', 'eqtl_interval_hi']] = res2
print(cand2['eqtl_interval_link'].value_counts().to_string())

# ---------- 3. per-gene eQTL evidence summary (all layers combined) ----------
eq_gene = eq.groupby(['gene_id', 'gene_name']).agg(
    n_eqtl_var=('key', 'nunique'), n_tissue=('tissue', 'nunique'),
    p_min=('pvalue', 'min'),
    tissues=('tissue', lambda s: ','.join(sorted(set(s))[:6])),
    lmm_sig=('significantInLmm', lambda s: (s.astype(str).str.lower() == 'yes').any()),
).reset_index()

cand_genes = pd.read_csv(f'{ANN}/candidate_genes_priority_1_33.tsv', sep='\t')
cg = cand_genes.merge(eq_gene, on=['gene_id', 'gene_name'], how='left')
# gene-level tiers: A = LD-exact target of candidate SNP; B = has eQTL + candidate SNP within its eQTL interval; C = has eQTL; D = no eQTL
ld_targets = set()
for s in hits['eqtl_target_genes']:
    ld_targets.update(x for x in str(s).split(';') if x and x != 'nan')
tierB = set(cand2.loc[cand2['eqtl_interval_link'] != 'none', 'gene_name']) if 'gene_name' in cand2 else set()
def tier(r):
    if r['gene_name'] in ld_targets: return 'A_LD_exact'
    if r['gene_name'] in tierB and pd.notna(r['n_eqtl_var']): return 'B_within_interval'
    if pd.notna(r['n_eqtl_var']): return 'C_gene_has_eqtl'
    return 'D_none'
cg['evidence_tier'] = cg.apply(tier, axis=1)
cg = cg.sort_values(['evidence_tier', 'score'], ascending=[True, False])
cg.to_csv(f'{ANN}/candidate_genes_eQTL_tiers.tsv', sep='\t', index=False)
print('\ngene evidence tiers:')
print(cg['evidence_tier'].value_counts().to_string())
print('\n== tier A/B genes ==')
print(cg[cg['evidence_tier'].isin(['A_LD_exact', 'B_within_interval'])]
      .head(20)[['gene_name', 'evidence_tier', 'n_snps', 'n_eqtl_var', 'n_tissue', 'p_min', 'tissues', 'lmm_sig']]
      .to_string(index=False))

cand2.drop(columns=['pos_list']).to_csv(f'{ANN}/candidate_snps_LD_eQTL_v2.tsv', sep='\t', index=False)
print('\nsaved: snp_eqtl_LD_links_exact.tsv, candidate_genes_eQTL_tiers.tsv, candidate_snps_LD_eQTL_v2.tsv')
