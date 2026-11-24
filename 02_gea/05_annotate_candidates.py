import os
PROJ = os.environ.get("PROJ_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
DATA = os.environ.get("DATA_ROOT", PROJ)
DERIVED = os.environ.get("DERIVED_ROOT", os.path.join(PROJ, "derived"))
# annotate GEA candidates (GRCg6a), cross with ChickenGTEx eQTL + FST, compute lat/long clines
import pandas as pd, numpy as np, gzip, os, sys
from scipy.stats import spearmanr

sys.stdout.reconfigure(encoding='utf-8')
BASE = os.path.join(DATA, "02.GEA_1555_imputed")
GEA, ANN, FLL, QC = os.path.join(BASE, "02.gea"), os.path.join(BASE, "03.candidate_annotation"), os.path.join(BASE, "04.freq_latlong"), os.path.join(BASE, "01.vcf_qc")
WORK = os.path.join(DERIVED, "11.metapop")
os.makedirs(FLL, exist_ok=True)
FLANK = 5000

# ---------- inputs ----------
cand = pd.read_csv(f'{GEA}\\GEA_candidates_union.csv', dtype={'CHR': str})
res_all = pd.read_csv(f'{GEA}\\GEA_results_allSNPs.csv', dtype={'CHR': str})
genes = pd.read_csv(f'{ANN}\\genes_gtf_GRCg6a105.tsv', sep='\t', dtype={'chr': str})
eqtl = pd.read_csv(f'{ANN}\\eQTL_GRCg6a_mapped.tsv.gz', sep='\t', dtype={'variantId': str},
                   usecols=['variantId','Start','End','rsId','pvalue','effectSize','alleleFreq',
                            'tssDistance','tissue','significantInLmm','gene_id','gene_name'])
meta = pd.read_csv(f'{GEA}\\pop_metadata_55.csv')

print('union candidates:', len(cand))

# ---------- 1. gene annotation (±5 kb) ----------
gnames = {}
for _, g in genes.iterrows():
    gnames[g['gene_id']] = g['gene_name'] if isinstance(g['gene_name'], str) and g['gene_name'] else g['gene_id']
gidx = {c: d.sort_values('start').reset_index(drop=True) for c, d in genes.groupby('chr')}

def annotate(row):
    ch = gidx.get(row['CHR'])
    if ch is None: return None, None, 'NA'
    lo, hi = row['POS'] - FLANK, row['POS'] + FLANK
    ov = ch[(ch['end'] >= lo) & (ch['start'] <= hi)]
    if len(ov) == 0: return None, None, 'intergenic'
    ids = ov['gene_id'].tolist()
    inbody = ov[(ov['start'] <= row['POS']) & (ov['end'] >= row['POS'])]
    where = 'genic' if len(inbody) else 'flanking5kb'
    return ids, [gnames[i] for i in ids], where

ann_res = cand.apply(annotate, axis=1, result_type='expand')
cand[['gene_ids','gene_names','region_type']] = ann_res
cand['gene_id'] = cand['gene_ids'].apply(lambda x: ';'.join(x) if isinstance(x, list) else 'intergenic')
cand['gene_name'] = cand['gene_names'].apply(lambda x: ';'.join(x) if isinstance(x, list) else 'intergenic')

# ---------- 2. eQTL evidence ----------
# (a) local: candidate SNP ±5kb window overlaps an eQTL variant (exact hit flagged)
eq_sorted = {c: d.sort_values('End').reset_index(drop=True) for c, d in eqtl.groupby('variantId')}
v_rows = []
for _, r in cand.iterrows():
    d0 = eq_sorted.get(r['CHR'])
    if d0 is None:
        v_rows.append((False, '', np.nan, 0, '', False, 0)); continue
    arr = d0['End'].values
    j = np.searchsorted(arr, r['POS'])
    lo, hi = max(0, j - 40), min(len(arr), j + 40)
    hit = d0.iloc[lo:hi]
    hit = hit[(hit['End'] - r['POS']).abs() <= FLANK]
    exact = hit[hit['End'] == r['POS']]
    use = exact if len(exact) else hit
    if len(use):
        best = use.nsmallest(1, 'pvalue').iloc[0]
        tis = use.groupby('tissue')['pvalue'].min().sort_values().index.tolist()
        siglmm = use['significantInLmm'].astype(str).str.lower().eq('yes').any()
        v_rows.append((True, best['rsId'], best['pvalue'], len(tis), ','.join(tis[:5]), siglmm,
                       int(len(exact) > 0)))
    else:
        v_rows.append((False, '', np.nan, 0, '', False, 0))
cand[['eqtl_near', 'eqtl_rsId', 'eqtl_p', 'eqtl_n_tissue', 'eqtl_tissues', 'eqtl_sigLMM',
      'eqtl_exact']] = pd.DataFrame(v_rows, index=cand.index)

# (b) gene-level: annotated gene has any eQTL in ChickenGTEx
eq_genes = set(eqtl['gene_id'].dropna())
cand['gene_has_eqtl'] = cand['gene_id'].apply(
    lambda s: any(g in eq_genes for g in s.split(';')) if s != 'intergenic' else False)

print('local eQTL hits (±5kb):', cand['eqtl_near'].sum(),
      '| exact-variant hits:', cand['eqtl_exact'].sum(),
      '| gene-level eQTL:', cand['gene_has_eqtl'].sum())

# ---------- 3. FST (N vs S) ----------
fst = pd.read_csv(f'{QC}\\fst_NvsS.weir.fst', sep='\t', dtype={'CHROM': str})
fst.columns = ['CHR', 'POS', 'FST_NvS']
fst['POS'] = fst['POS'].astype(int)
cand = cand.merge(fst.drop_duplicates(['CHR','POS']), on=['CHR','POS'], how='left')

# ---------- 4. per-population frequencies + clines ----------
# A1 (= bim allele 1) frequency per population, from bed-derived matrix
af_all = pd.read_csv(f'{FLL}\\allele_freq_55pop_allQC.tsv.gz', sep='\t', dtype={'SNP': str})
csnps = cand['SNP'].tolist()
fmat = af_all[af_all['SNP'].isin(csnps)].set_index('SNP').drop(columns=[])
fmat = fmat.loc[[s for s in cand['SNP'] if s in fmat.index]]
fmat.to_csv(f'{FLL}\\freq_matrix_candidates.tsv', sep='\t')

# clines
env = pd.read_csv(f'{GEA}\\env_current_55pop.csv').set_index('Pop')
pops = [p for p in env.index if p in fmat.columns]
env = env.loc[pops]
clines = {}
for snp in fmat.index:
    af = fmat.loc[snp, pops].values
    d = {}
    for var, vals in [('lat', env['lat'].values), ('long', env['long'].values),
                      ('Bio1', env['Bio1'].values), ('Bio4', env['Bio4'].values),
                      ('Bio12', env['Bio12'].values)]:
        rho, p = spearmanr(af, vals)
        d[f'rho_{var}'] = rho; d[f'p_{var}'] = p
    clines[snp] = d
cl = pd.DataFrame(clines).T.reset_index().rename(columns={'index': 'SNP'})
cand = cand.merge(cl, on='SNP', how='left')

# ---------- 5. priority score ----------
def pct(s): return s.rank(pct=True)
cand['score_GEA'] = cand['n_methods'] / 3
cand['score_eqtl'] = cand['eqtl_near'].astype(int) * 0.6 + cand['gene_has_eqtl'].astype(int) * 0.4
cand['score_cline'] = cand['rho_lat'].abs().fillna(0).rank(pct=True)
cand['score_fst'] = pct(cand['FST_NvS'].fillna(0))
cand['priority'] = (0.35*cand['score_GEA'] + 0.25*cand['score_eqtl'] +
                    0.25*cand['score_cline'] + 0.15*cand['score_fst'])
cand = cand.sort_values('priority', ascending=False)
cand.to_csv(f'{ANN}\\candidate_snps_annotated.tsv', sep='\t', index=False)
print(cand[['SNP','gene_name','n_methods','eqtl_near','eqtl_tissues','FST_NvS','rho_lat','priority']]
      .head(15).to_string())

# ---------- 6. gene-level summary ----------
gsum = {}
for _, r in cand.iterrows():
    if r['gene_id'] == 'intergenic': continue
    for gid, gname in zip(str(r['gene_id']).split(';'), str(r['gene_name']).split(';')):
        d = gsum.setdefault(gid, dict(gene_name=gname, n_snps=0, n_gea2=0, eqtl_near=0,
                                      best_eqtl_tissue='', best_eqtl_p=1, rho_lat=np.nan,
                                      max_fst=0, best_env='', snps=[]))
        d['n_snps'] += 1
        d['n_gea2'] += int(r['n_methods'] >= 2)
        d['eqtl_near'] += int(r['eqtl_near'])
        d['max_fst'] = max(d['max_fst'], 0 if np.isnan(r['FST_NvS']) else r['FST_NvS'])
        if not np.isnan(r['rho_lat']): d['rho_lat'] = r['rho_lat']
        if r['eqtl_near'] and r['eqtl_p'] < d['best_eqtl_p']:
            d['best_eqtl_p'] = r['eqtl_p']; d['best_eqtl_tissue'] = r['eqtl_tissues']
        if r['cand_LFMM']: d['best_env'] = r['LFMM_best_env']
        d['snps'].append(r['SNP'])
gdf = pd.DataFrame([{**{'gene_id': k}, **v} for k, v in gsum.items()])
gdf['gene_has_eqtl_any'] = gdf['gene_id'].isin(eq_genes)
gdf['snps'] = gdf['snps'].apply(lambda x: ','.join(x))
gdf['score'] = (gdf['n_snps'].rank(pct=True)*0.3 + gdf['n_gea2'].rank(pct=True)*0.25 +
                gdf['eqtl_near'].rank(pct=True)*0.2 +
                gdf['gene_has_eqtl_any'].astype(int).rank(pct=True)*0.1 +
                gdf['max_fst'].rank(pct=True)*0.15)
gdf = gdf.sort_values('score', ascending=False)
gdf.to_csv(f'{ANN}\\candidate_genes_priority_1_33.tsv', sep='\t', index=False)
print('\ntotal candidate genes:', len(gdf))
print(gdf.head(20).to_string())
