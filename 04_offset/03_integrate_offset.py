import os
PROJ = os.environ.get("PROJ_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
DATA = os.environ.get("DATA_ROOT", PROJ)
DERIVED = os.environ.get("DERIVED_ROOT", os.path.join(PROJ, "derived"))
# integration: genomic offset x METAPOP2 diversity -> regional adaptability + summary figures
import pandas as pd, numpy as np, os, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from scipy.stats import spearmanr

sys.stdout.reconfigure(encoding='utf-8')
plt.rcParams.update({'font.size': 9, 'axes.titlesize': 10, 'figure.dpi': 150})
BASE = os.path.join(DATA, "02.GEA_1555_imputed")
GEA, ANN, FLL, OFF, REP = (os.path.join(BASE, "02.gea"), os.path.join(BASE, "03.candidate_annotation"),
                           os.path.join(BASE, "04.freq_latlong"), os.path.join(BASE, "05.future_offset"), os.path.join(BASE, "06.report"))
WORK = os.path.join(DERIVED, "11.metapop")
os.makedirs(OFF, exist_ok=True); os.makedirs(REP, exist_ok=True)

REGION = {'北京市':'华北','河北省':'华北','山西省':'华北','内蒙古自治区':'华北',
          '黑龙江省':'东北','吉林省':'东北','辽宁省':'东北',
          '陕西省':'西北','甘肃省':'西北','宁夏回族自治区':'西北','青海省':'西北','新疆维吾尔族自治区':'西北',
          '河南省':'华中','湖北省':'华中','湖南省':'华中','安徽省':'华中','江西省':'华中',
          '山东省':'华东','江苏省':'华东','上海市':'华东','浙江省':'华东','福建省':'华东',
          '广东省':'华南','广西壮族自治区':'华南','海南省':'华南',
          '云南省':'西南','贵州省':'西南','四川省':'西南','重庆市':'西南','西藏自治区':'青藏'}

meta = pd.read_csv(f'{GEA}\\pop_metadata_55.csv')
meta['region'] = meta['Subregion'].map(REGION).fillna('其他')
offs = pd.read_csv(f'{GEA}\\genomic_offset.tsv', sep='\t')
offs_w = offs.pivot_table(index='breed', columns='scenario', values='offset_cand')
offs_w['mean_offset'] = offs_w.mean(axis=1)
offs_w['offset_all'] = offs.pivot_table(index='breed', columns='scenario', values='offset_all').mean(axis=1)

m = meta.set_index('Pop').join(offs_w)

# METAPOP2 tables
mg = pd.read_csv(f'{WORK}\\metapop_within_gene.tsv', sep='\t').set_index('breed')
ma = pd.read_csv(f'{WORK}\\metapop_within_allelic.tsv', sep='\t').set_index('breed')
ms = pd.read_csv(f'{WORK}\\metapop_synthetic.tsv', sep='\t').set_index('breed')
pf = pd.read_csv(f'{WORK}\\metapop_pairwise_fst.tsv', sep='\t')
uniq = pd.concat([pf.groupby('breed1')['FST'].mean(), pf.groupby('breed2')['FST'].mean()]).groupby(level=0).mean()
m = m.join(mg).join(ma).join(ms)
m['unique_fst'] = uniq
# loss/gain columns from previous parse (input res_1555_FULL.md unchanged)
mv = pd.read_csv(f'{WORK}\\merged_vulnerability_diversity.tsv', sep='\t').set_index('breed')
losscols = [c for c in mv.columns if c.startswith('loss_')]
m = m.join(mv[losscols])

m.to_csv(f'{OFF}\\integration_breeds_full_1_33.tsv', sep='\t')
print('integration table:', m.shape)

# ---- correlations offset vs diversity ----
cor_rows = []
for col in ['F_i','f_ii','H_T' if 'H_T' in m.columns else 'd_ii','A_Si','K_i','syn_H','syn_K','unique_fst']:
    if col not in m.columns: continue
    rho, p = spearmanr(m['mean_offset'], m[col], nan_policy='omit')
    cor_rows.append((col, rho, p))
cor_df = pd.DataFrame(cor_rows, columns=['metric','spearman_rho','p']).round(4)
cor_df.to_csv(f'{OFF}\\offset_diversity_correlations_1_33.tsv', sep='\t', index=False)
print(cor_df.to_string(index=False))

# ---- region summary ----
reg = m.groupby('region').agg(n_breeds=('region','size'), mean_offset=('mean_offset','mean'),
                              mean_Fi=('F_i','mean'), mean_Ki=('K_i','mean'),
                              mean_synH=('syn_H','mean')).sort_values('mean_offset')
reg.to_csv(f'{OFF}\\region_summary_1_33.tsv', sep='\t')
print(reg.to_string())

# ---- quadrants (vulnerable & irreplaceable) ----
m['off_pct'] = m['mean_offset'].rank(pct=True)
m['ht_pct'] = m['loss_HT'].abs().rank(pct=True) if 'loss_HT' in m.columns else np.nan
m['quadrant'] = np.where((m['off_pct'] >= 0.5) & (m['ht_pct'] >= 0.5), 'vulnerable+irreplaceable',
                np.where((m['off_pct'] >= 0.5), 'vulnerable+redundant',
                np.where((m['ht_pct'] >= 0.5), 'stable+irreplaceable', 'stable+redundant')))
m.to_csv(f'{OFF}\\integration_breeds_full_1_33.tsv', sep='\t')
print(m['quadrant'].value_counts().to_string())

# ================= figures =================
N = meta[meta['ID1']=='Cluster_N']['Pop'].values
S = meta[meta['ID1']=='Cluster_S']['Pop'].values

# ---- Fig A: LFMM Manhattan ----
res_all = pd.read_csv(f'{GEA}\\GEA_results_allSNPs.csv', dtype={'CHR': str})
res_all['CHR'] = pd.Categorical(res_all['CHR'], categories=[str(i) for i in list(range(1,29))+[30,31,32,33]], ordered=True)
res_all = res_all.sort_values(['CHR','POS']).reset_index(drop=True)
res_all['idx'] = range(len(res_all))
res_all['cum'] = res_all.groupby('CHR')['idx'].transform('max')
# simpler cumulative offset
offsets = {}
run = 0
for c, g in res_all.groupby('CHR', observed=True):
    offsets[c] = run; run += g['idx'].max() + 1
res_all['x'] = res_all.apply(lambda r: r['idx'] + offsets[r['CHR']], axis=1)
fig, ax = plt.subplots(figsize=(9, 3.2))
for i, (c, g) in enumerate(res_all.groupby('CHR', observed=True)):
    ax.scatter(g['x'], -np.log10(g['LFMM_minp'].clip(lower=1e-300)), s=1.4,
               color='#3b6ea5' if i % 2 == 0 else '#a8c6e5')
sig = res_all[res_all['cand_LFMM']]
ax.scatter(sig['x'], -np.log10(sig['LFMM_minp']), s=6, color='#d1495b')
ax.axhline(5, color='grey', ls='--', lw=0.8)
ticks = [offsets[c] + (res_all[res_all['CHR']==c]['idx'].max()-res_all[res_all['CHR']==c]['idx'].min())/2 for c in offsets]
ax.set_xticks(ticks); ax.set_xticklabels(list(offsets.keys()), fontsize=7)
ax.set_ylabel('-log10(LFMM min-P)'); ax.set_xlabel('Chromosome (GRCg6a)')
ax.set_title('LFMM2 (K=2, calibrated) genotype-environment association, 54,874 LD-pruned SNPs')
plt.tight_layout(); plt.savefig(f'{OFF}\\figA_manhattan_lfmm.png'); plt.close()

# ---- Fig B: frequency heatmap top 50 ----
cand = pd.read_csv(f'{ANN}/candidate_snps_annotated.tsv', sep='	', dtype={'CHR': str})
fmat = pd.read_csv(f'{FLL}\\freq_matrix_candidates.tsv', sep='\t', dtype={'SNP': str}).set_index('SNP')
top = cand.head(50)
hm = fmat.loc[[s for s in top['SNP'] if s in fmat.index]]
pops_by_lat = meta.sort_values('lat')['Pop'].values
hm = hm[[p for p in pops_by_lat if p in hm.columns]]
fig, ax = plt.subplots(figsize=(9, 7.5))
im = ax.imshow(hm.values, aspect='auto', cmap='RdYlBu_r', vmin=0, vmax=1)
ax.set_yticks(range(len(hm))); ax.set_yticklabels(
    [f"{s} | {g[:22]}" for s, g in zip(hm.index, top.set_index('SNP').loc[hm.index]['gene_name'])], fontsize=5)
ax.set_xticks(range(len(hm.columns))); ax.set_xticklabels(hm.columns, fontsize=6, rotation=90)
for x, p in enumerate(hm.columns):
    ax.get_xticklabels()[x].set_color('#1f77b4' if p in N else '#d62728')
plt.colorbar(im, shrink=0.5, label='Allele frequency (A1)')
ax.set_title('Top-50 priority GEA candidate SNPs — 55 populations ordered by latitude\n(blue = Cluster_N, red = Cluster_S)')
plt.tight_layout(); plt.savefig(f'{OFF}\\figB_freq_heatmap.png'); plt.close()

# ---- Fig C: clines ----
top6 = cand[cand['rho_lat'].notna()].head(6)
env = pd.read_csv(f'{GEA}\\env_current_55pop.csv').set_index('Pop')
fig, axes = plt.subplots(2, 3, figsize=(10, 6))
for ax, (_, r) in zip(axes.ravel(), top6.iterrows()):
    snp = r['SNP']
    af = fmat.loc[snp, [p for p in env.index if p in fmat.columns]]
    cols = ['#1f77b4' if p in N else '#d62728' for p in af.index]
    ax.scatter(env.loc[af.index,'lat'], af.values, c=cols, s=14)
    b = np.polyfit(env.loc[af.index,'lat'], af.values, 1)
    xs = np.linspace(env['lat'].min(), env['lat'].max(), 50)
    ax.plot(xs, np.polyval(b, xs), color='grey', lw=1, ls='--')
    ax.set_title(f"{snp} | {str(r['gene_name'])[:18]}\nrho(lat)={r['rho_lat']:.2f}, P={r['p_lat']:.1e}", fontsize=8)
    ax.set_xlabel('Latitude'); ax.set_ylabel('A1 frequency')
plt.tight_layout(); plt.savefig(f'{OFF}\\figC_clines_top6.png'); plt.close()

# ---- Fig D: offset ----
fig, axes = plt.subplots(1, 3, figsize=(12, 3.6))
scen_cols = ['ssp370_2041','ssp370_2071','ssp585_2041','ssp585_2071']
reg_color = m['region'].astype('category')
cmap = dict(zip(reg_color.cat.categories, plt.cm.tab10.colors))
order = m.sort_values('mean_offset')
axes[0].barh(range(len(order)), order['mean_offset'],
             color=[cmap[r] for r in order['region']], tick_label=order.index)
axes[0].tick_params(axis='y', labelsize=4.5)
axes[0].set_title('Mean genomic offset (candidate loci)\n4 scenarios'); axes[0].set_xlabel('Offset')
box = [offs_w[c].dropna() for c in scen_cols]
axes[1].boxplot(box, labels=['370\n2041-70','370\n2071-90','585\n2041-70','585\n2071-90'])
axes[1].set_title('Offset by scenario'); axes[1].set_ylabel('Offset (candidate loci)')
sc = axes[2].scatter(m['long'], m['lat'], c=m['mean_offset'], cmap='YlOrRd', s=40, edgecolor='k', linewidth=0.3)
plt.colorbar(sc, ax=axes[2], label='Mean offset')
axes[2].set_xlabel('Longitude'); axes[2].set_ylabel('Latitude'); axes[2].set_title('Geographic pattern of offset')
plt.tight_layout(); plt.savefig(f'{OFF}\\figD_offset.png'); plt.close()

# ---- Fig E: integration quadrants ----
fig, axes = plt.subplots(1, 2, figsize=(10, 4))
qcolor = {'vulnerable+irreplaceable':'#d1495b','vulnerable+redundant':'#edae49',
          'stable+irreplaceable':'#66a182','stable+redundant':'#8d96a3'}
for q, g in m.groupby('quadrant'):
    axes[0].scatter(g['F_i'], g['mean_offset'], c=qcolor[q], s=30, label=q, edgecolor='k', linewidth=0.2)
    axes[1].scatter(g['loss_HT'].abs() if 'loss_HT' in m.columns else g['K_i'], g['mean_offset'],
                    c=qcolor[q], s=30, label=q, edgecolor='k', linewidth=0.2)
axes[0].set_xlabel('Inbreeding F_i (METAPOP2)'); axes[0].set_ylabel('Mean genomic offset')
axes[0].legend(fontsize=6); axes[0].set_title('Offset vs inbreeding')
axes[1].set_xlabel('|H_T loss after breed removal| (irreplaceability)'); axes[1].set_ylabel('Mean genomic offset')
axes[1].set_title('Offset vs diversity contribution')
for _, r in m.nlargest(8, 'mean_offset').iterrows():
    axes[0].annotate(r.name, (r['F_i'], r['mean_offset']), fontsize=5)
plt.tight_layout(); plt.savefig(f'{OFF}\\figE_integration_quadrants.png'); plt.close()

# ---- Fig F: region summary ----
fig, ax = plt.subplots(figsize=(7, 3.4))
reg2 = m.groupby('region').agg(off=('mean_offset','mean'), Fi=('F_i','mean'), n=('region','size'))
x = np.arange(len(reg2))
ax.bar(x-0.2, reg2['off']/reg2['off'].max(), width=0.4, label='Mean offset (norm.)', color='#d1495b')
ax.bar(x+0.2, reg2['Fi']/reg2['Fi'].max(), width=0.4, label='Mean F_i (norm.)', color='#3b6ea5')
ax.set_xticks(x); ax.set_xticklabels([f"{r}\n(n={int(reg2.loc[r,'n'])})" for r in reg2.index], fontsize=8)
ax.legend(); ax.set_title('Regional climate vulnerability vs inbreeding')
plt.tight_layout(); plt.savefig(f'{OFF}\\figF_region_summary.png'); plt.close()

# top priority genes figure
gdf = pd.read_csv(f'{ANN}\\candidate_genes_priority_1_33.tsv', sep='\t').head(20)
fig, ax = plt.subplots(figsize=(7, 4.5))
ax.barh(range(len(gdf))[::-1], gdf['score'], color='#3b6ea5',
        tick_label=[f"{g} ({s} SNP)" for g, s in zip(gdf['gene_name'], gdf['n_snps'])])
ax.tick_params(axis='y', labelsize=7)
ax.set_title('Top-20 priority candidate genes (GEA + eQTL + cline + FST)')
plt.tight_layout(); plt.savefig(f'{OFF}\\figG_priority_genes.png'); plt.close()

print('figures saved to', OFF)
