# -*- coding: utf-8 -*-
"""合并选择信号三法窗口结果, 并与 GEA 候选位点/基因做交集检验"""
import pandas as pd, numpy as np, os, sys
from scipy.stats import fisher_exact
sys.stdout.reconfigure(encoding='utf-8')

BASE = os.path.dirname(os.path.abspath(__file__))
GEO = os.path.join(os.path.dirname(BASE), '02.gea')

# ---------- 1. 窗口 FST ----------
fst = pd.read_csv(os.path.join(BASE, 'win50k_fst.windowed.weir.fst'), sep='\t')
fst = fst.rename(columns={'WEIGHTED_FST': 'FST'})[['CHROM', 'BIN_START', 'BIN_END', 'N_VARIANTS', 'FST']]
fst = fst[fst['N_VARIANTS'] >= 10]          # 至少 10 个 SNP 的窗口
fst['rank_FST'] = fst['FST'].rank(pct=True)

# ---------- 2. pi ratio ----------
piN = pd.read_csv(os.path.join(BASE, 'win50k_piN.windowed.pi'), sep='\t').rename(columns={'PI': 'piN'})
piS = pd.read_csv(os.path.join(BASE, 'win50k_piS.windowed.pi'), sep='\t').rename(columns={'PI': 'piS'})
pi = piN.merge(piS, on=['CHROM', 'BIN_START', 'BIN_END'])
pi = pi[(pi['piN'] > 0) & (pi['piS'] > 0)]
pi['log2pi'] = np.log2(pi['piN'] / pi['piS'])     # >0 = N 多样性更高
pi['rank_pi'] = pi['log2pi'].rank(pct=True)

# ---------- 3. XP-nSL (per-SNP -> 窗口均值; selscan --vcf N --vcf-ref S) ----------
XP_F = os.path.join(BASE, 'xpnsl_N.xpnsl.out')
if os.path.exists(XP_F):
    xp = pd.read_csv(XP_F, sep='\t', comment=None)
    xp = xp.iloc[1:] if str(xp.iloc[0, 0]) == 'id' else xp   # 去表头
    xp = xp.iloc[:, [0, 1, 7]]
    xp.columns = ['SNPID', 'POS', 'xpnsl']
    xp['CHROM'] = xp['SNPID'].astype(str).str.split(':').str[0]
    xp['POS'] = pd.to_numeric(xp['POS'], errors='coerce')
    xp['xpnsl'] = pd.to_numeric(xp['xpnsl'], errors='coerce')
    xp['CHROM'] = pd.to_numeric(xp['CHROM'], errors='coerce')
    xp = xp.dropna(subset=['CHROM', 'POS', 'xpnsl'])
    xp['CHROM'] = xp['CHROM'].astype(int)
    xp['WIN'] = (xp['POS'] // 10000) * 10000          # 10kb 网格
    xpw = xp.groupby(['CHROM', 'WIN'])['xpnsl'].agg(['mean', 'size']).reset_index()
    xpw.columns = ['CHROM', 'BIN_START', 'xpnsl_mean', 'n_snp']
    xpw = xpw[xpw['n_snp'] >= 3]
    xpw['rank_XP'] = xpw['xpnsl_mean'].abs().rank(pct=True)   # 双侧: N 特异(+) 与 S 特异(−) 均计
else:
    xpw = pd.DataFrame(columns=['CHROM', 'BIN_START', 'xpnsl_mean', 'n_snp', 'rank_XP'])
    print("!! xpnsl_N.xpnsl.out 不存在 —— 以 FST+pi 两法运行 (XP-nSL 计算中或未开始)")

# ---------- 4. 三法 top5% 并集 = sweep 区域 ----------
# 统一到 10kb 网格索引: bin = BIN_START // 10000 (vcftools 1 基 BIN_START 与自建 0 基均适用)
FST_Q, PI_Q, XP_Q = 0.95, 0.95, 0.95
top_fst = set(map(tuple, fst[fst['rank_FST'] >= FST_Q]
                  .assign(b=lambda d: d['BIN_START'] // 10000)[['CHROM', 'b']].values))
top_pi = set(map(tuple, pi[pi['rank_pi'] >= PI_Q]
                 .assign(b=lambda d: d['BIN_START'] // 10000)[['CHROM', 'b']].values))
top_xp = set(map(tuple, xpw[xpw['rank_XP'] >= XP_Q]
                 .assign(b=lambda d: d['BIN_START'] // 10000)[['CHROM', 'b']].values))
sweep = top_fst | top_pi | top_xp
print(f"窗口数: FST={len(fst)} pi={len(pi)} xpnsl={len(xpw)}")
print(f"top5%: FST={len(top_fst)} pi={len(top_pi)} xpnsl={len(top_xp)} -> 并集 {len(sweep)}")

def in_sweep(chrom, pos):
    """50kb 窗口/10kb 步长: 位点被起始格 idx-5..idx 的任一 top 窗口覆盖"""
    idx = int(pos) // 10000
    return any((chrom, i) in sweep for i in range(idx - 5, idx + 1))

# ---------- 5. GEA 候选交集 (vs 全基因组背景) ----------
gea = pd.read_csv(os.path.join(GEO, 'GEA_candidates_union.csv'))
gea[['CHR', 'POS']] = gea['SNP'].str.extract(r'^(\d+)[:_](\d+)$')   # IDs may use ':' or '_'
gea = gea[gea['CHR'].str.fullmatch(r'\d+')].copy()      # 选择信号为常染色体分析, Z 染色体候选不参与交集
gea[['CHR', 'POS']] = gea[['CHR', 'POS']].astype(int)
# 背景: 选择信号分析所用全部 SNP (MAF>=0.05 集, 从 sel_auto.vcf.gz 取坐标)
import gzip
bg = pd.read_csv(gzip.open(os.path.join(BASE, 'sel_auto.vcf.gz'), 'rt'), sep='\t',
                 comment='#', header=None, usecols=[0, 1],
                 names=['CHROM', 'POS'], dtype={'CHROM': int, 'POS': int})
bg['hit'] = [in_sweep(c, p) for c, p in zip(bg['CHROM'], bg['POS'])]
rate_bg = bg['hit'].mean()
gea['hit'] = [in_sweep(c, p) for c, p in zip(gea['CHR'], gea['POS'])]
k = int(gea['hit'].sum()); n = len(gea)
or_, p_f = fisher_exact([[k, n - k], [round(rate_bg * len(bg)), round((1 - rate_bg) * len(bg))]])
print(f"\nGEA 候选 SNP 落入 sweep 区: {k}/{n} ({k/n:.1%}); 背景率 {rate_bg:.1%}; "
      f"Fisher OR={or_:.2f} P={p_f:.2e}")

# 各方法单独富集
for name, tops in [('FST', top_fst), ('piRatio', top_pi), ('XP-nSL', top_xp)]:
    def f(c, p, tops=tops):
        idx = int(p) // 10000
        return any((c, i) in tops for i in range(idx - 5, idx + 1))
    g = gea.apply(lambda r: f(r['CHR'], r['POS']), axis=1).sum()
    b = bg.apply(lambda r: f(r['CHROM'], r['POS']), axis=1).mean()
    print(f"  {name}: GEA {g}/{n} vs 背景 {b:.1%}")

# ---------- 6. 基因层面: 候选基因 vs sweep ----------
genes = pd.read_csv(os.path.join(os.path.dirname(BASE), '03.candidate_annotation',
                                 'candidate_genes_priority_1_33.tsv'), sep='\t')
gtf = pd.read_csv(os.path.join(os.path.dirname(BASE), '03.candidate_annotation',
                               'genes_gtf_GRCg6a105.tsv'), sep='\t')
genes = genes.merge(gtf[['gene_id', 'chr', 'start', 'end']], on='gene_id', how='left')
genes = genes.dropna(subset=['start', 'end']).copy()
genes['chr'] = genes['chr'].astype(str)
genes_auto = genes[genes['chr'].str.fullmatch(r'\d+')]
hit = []
for _, g in genes_auto.iterrows():
    mid = (g['start'] + g['end']) / 2
    hit.append(in_sweep(int(g['chr']), int(mid)))
genes_auto['in_sweep'] = hit
print(f"\n候选基因位于 sweep 区: {genes_auto['in_sweep'].sum()}/{len(genes_auto)} (常染色体)")

# ---------- 7. 输出 ----------
fst.to_csv(os.path.join(BASE, 'win_fst_annotated.tsv'), sep='\t', index=False)
pi.to_csv(os.path.join(BASE, 'win_piratio_annotated.tsv'), sep='\t', index=False)
xpw.to_csv(os.path.join(BASE, 'win_xpnsl_annotated.tsv'), sep='\t', index=False)
genes_auto.to_csv(os.path.join(BASE, 'candidate_genes_sweep_overlap.tsv'), sep='\t', index=False)
gea.to_csv(os.path.join(BASE, 'gea_candidates_sweep_overlap.tsv'), sep='\t', index=False)

with open(os.path.join(BASE, 'selection_gea_overlap_summary.txt'), 'w', encoding='utf-8') as f:
    methods = "FST+piRatio" if len(xpw) == 0 else "FST+piRatio+XP-nSL"
    f.write(f"选择信号 ({methods}, 窗口50kb/步长10kb, MAF>=0.05, N vs S, autosome)\n")
    f.write(f"FST 窗口 {len(fst)} | pi 窗口 {len(pi)} | XP-nSL 窗口 {len(xpw)}\n")
    f.write(f"top5% 并集 sweep 区 {len(sweep)} 个窗口\n\n")
    f.write(f"GEA 常染色体候选 SNP 落入 sweep: {k}/{n} = {k/n:.1%} (背景 {rate_bg:.1%}), "
            f"Fisher OR={or_:.2f} P={p_f:.2e}\n")
    f.write(f"候选基因落入 sweep(常染色体): {int(genes_auto['in_sweep'].sum())}/{len(genes_auto)}\n")
print("\nDONE -> selection_gea_overlap_summary.txt")
