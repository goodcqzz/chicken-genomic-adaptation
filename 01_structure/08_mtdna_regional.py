import os
PROJ = os.environ.get("PROJ_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
DATA = os.environ.get("DATA_ROOT", PROJ)
DERIVED = os.environ.get("DERIVED_ROOT", os.path.join(PROJ, "derived"))
# -*- coding: utf-8 -*-
"""
mtDNA 单倍型数据与常染色体结果的整合分析
数据源:
  1) Miao et al. 2013 Heredity Table S1 (逐样本清单, n=4,938; 本文中国部分 2,426)
     - 来源: PMC3668654 补充材料 hdy201283x1.xls (开放获取, CC-BY)
  2) 补充验证集: Sha 2019 AJAS (西北6品种), Gao 2017 PLOS ONE (江西7品种),
     Ran 2023 Genes (四川山地梅花鸡) —— 已录入为字面量表
输出: 09.mtdna/results/ 下所有 tsv + 统计汇总 txt
"""
import pandas as pd, numpy as np, re, os
from scipy import stats

BASE = rDATA
OUT = os.path.join(BASE, "09.mtdna", "results")
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(42)

REG_ORDER = ['华北', '东北', '西北', '华中', '华东', '华南', '西南']

# ---------- 1. Miao S1 -> 七地区 ----------
dom = pd.read_pickle(os.path.join(BASE, "09.mtdna", "data", "china_dom.pkl"))

PROV2REG = {
    'yunnan': '西南', 'sichuan': '西南', 'guizhou': '西南', 'tibet': '西南', 'chongqing': '西南',
    'guangdong': '华南', 'guangxi': '华南', 'hainan': '华南', 'hong kong': '华南', 'hong-kong': '华南',
    'hunan': '华中', 'hubei': '华中', 'henan': '华中',
    'zhejiang': '华东', 'jiangxi': '华东', 'jiangsu': '华东', 'anhui': '华东', 'shanghai': '华东',
    'fujian': '华东', 'shandong': '华东',
    'beijing': '华北', 'tianjin': '华北', 'hebei': '华北', 'shanxi': '华北',
    'inner mongolia': '华北', 'neimenggu': '华北',
    'shaanxi': '西北', 'gansu': '西北', 'qinghai': '西北', 'ningxia': '西北', 'xinjiang': '西北',
    'liaoning': '东北', 'jilin': '东北', 'heilongjiang': '东北',
}
# 个别无省份标注品种按原产地归区
BREED2REG = {'shek-ki': '华南'}  # 石岐鸡, 广东中山

def assign_region(row):
    m = re.match(r'China:\s*([^;(]+)', str(row['loc']))
    if m:
        prov = m.group(1).strip().lower()
        for p, reg in PROV2REG.items():
            if p in prov:
                return reg
    b = str(row['Breeds/Common Name']).strip().lower()
    if b in BREED2REG:
        return BREED2REG[b]
    return None

dom['region7'] = dom.apply(assign_region, axis=1)
unassigned = dom[dom['region7'].isna()]
print("未归区行:", len(unassigned), "| Location:", unassigned['loc'].unique()[:8])
dom = dom[dom['region7'].notna()].copy()

# 单倍型类目归并
def hg_cat(h):
    h = str(h)
    if h.startswith('A'): return 'A'
    if h.startswith('B'): return 'B'
    if h.startswith('C'): return 'C'
    if h.startswith('E'): return 'E'
    if h.startswith('F'): return 'F'
    if h.startswith('G'): return 'G'
    return 'other'

dom['hg'] = dom['Haplogroup'].map(hg_cat)
dom = dom[dom['hg'] != 'other']  # 主分析只用六大单倍型类群(其余 n<30 且多为不可归类)

ct = pd.crosstab(dom['region7'], dom['hg'], values=dom['w'], aggfunc='sum').fillna(0).astype(int)
ct = ct.reindex(REG_ORDER)[[c for c in ['A', 'B', 'C', 'E', 'F', 'G'] if c in ct.columns]]
ct['n'] = ct.sum(axis=1)
ct.to_csv(os.path.join(OUT, 'mtdna_region_haplogroup_counts.tsv'), sep='\t')
print("\n=== 七地区 × 单倍型类群 计数 (Miao 2013 S1, 地方鸡+商用, 不含野鸟/台湾) ===")
print(ct.to_string())

freq = ct[[c for c in ct.columns if c != 'n']].div(ct['n'], axis=0)
freq.to_csv(os.path.join(OUT, 'mtdna_region_haplogroup_freq.tsv'), sep='\t')
print("\n=== 频率 ===")
print((freq * 100).round(1).to_string())

# ---------- 2. 区域谱差异检验 ----------
chi2, p_chi2, dof, exp = stats.chi2_contingency(ct[[c for c in ct.columns if c != 'n']])
resid = (ct[[c for c in ct.columns if c != 'n']] - exp) / np.sqrt(exp)
resid.round(2).to_csv(os.path.join(OUT, 'mtdna_region_haplogroup_stdresid.tsv'), sep='\t')
print(f"\nχ² 谱同质性: χ²={chi2:.1f} df={dof} P={p_chi2:.2e}")
print("标准化残差:"); print(resid.round(2).to_string())

# ---------- 3. 区域多样性 ----------
div_rows = []
for reg in REG_ORDER:
    sub = dom[dom['region7'] == reg]
    p = sub.groupby('hg')['w'].sum() / sub['w'].sum()
    haps = sub.dropna(subset=['Haplotype'])
    hap_counts = haps.groupby(haps['Haplotype'].astype(str))['w'].sum()
    n_hap = len(hap_counts)
    # 单倍型水平基因多样性 Hd (Nei): S/(S-1) * (1 - Σ(x/S)²)
    S = hap_counts.sum()
    Hd = (S / max(S - 1, 1)) * (1 - ((hap_counts / S) ** 2).sum()) if S > 1 else np.nan
    div_rows.append(dict(region=reg, n=int(sub['w'].sum()), n_haplogroups=int((p > 0).sum()),
                         private_SW_lineages=float(p.get('F', 0) + p.get('G', 0)),
                         haplogroup_diversity_H=float(1 - (p ** 2).sum()),
                         n_haplotypes=n_hap, haplotype_diversity_Hd=float(Hd)))
div = pd.DataFrame(div_rows).set_index('region')
div.round(4).to_csv(os.path.join(OUT, 'mtdna_region_diversity.tsv'), sep='\t')
print("\n=== 区域多样性 ===")
print(div.round(3).to_string())

# ---------- 4. mtDNA 区域间 FST + 与常染 FST 的 Mantel ----------
def hstack_fst(p1, p2):
    """单倍型频率向量 (区域1, 区域2) 的 FST"""
    pbar = (p1 + p2) / 2
    Ht = 1 - (pbar ** 2).sum()
    Hs = ((1 - (p1 ** 2).sum()) + (1 - (p2 ** 2).sum())) / 2
    return (Ht - Hs) / Ht if Ht > 0 else 0.0

hg_cols = [c for c in ct.columns if c != 'n']
M = pd.DataFrame(np.nan, index=REG_ORDER, columns=REG_ORDER)
for i, r1 in enumerate(REG_ORDER):
    for r2 in REG_ORDER[i + 1:]:
        v = hstack_fst(freq.loc[r1].values, freq.loc[r2].values)
        M.loc[r1, r2] = M.loc[r2, r1] = v
M.to_csv(os.path.join(OUT, 'mtdna_region_pairwise_FST.tsv'), sep='\t')
print("\n=== mtDNA 区域间 FST (单倍型类群频率) ===")
print(M.round(4).to_string())

auto = pd.read_csv(os.path.join(BASE, "02.GEA_1555_imputed", "05.future_offset", "region_region_FST.tsv"),
                   sep='\t', index_col=0)
auto = auto.reindex(index=REG_ORDER, columns=REG_ORDER)

def upper(m):
    return m.values[np.triu_indices_from(m, k=1)]

mv, av = upper(M.astype(float)), upper(auto.astype(float))
rs, ps = stats.spearmanr(mv, av)
rp, pp = stats.pearsonr(mv, av)
# Mantel 置换 (行列同步置换)
n = len(REG_ORDER)
perm = 9999
obs = rp

def pearson_mat(a, b):
    a = a - a.mean(); b = b - b.mean()
    return (a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum())

def upper(m):
    v = m.values if hasattr(m, 'values') else m
    return v[np.triu_indices_from(v, k=1)]

cnt = 0
for _ in range(perm):
    idx = rng.permutation(n)
    r = pearson_mat(upper(M.astype(float).iloc[idx, idx].values), av)
    if abs(r) >= abs(obs): cnt += 1
print(f"\nmtDNA FST vs 常染色体 FST (七地区 21 对): Pearson r={rp:.3f} P={pp:.3f}; "
      f"Spearman ρ={rs:.3f} P={ps:.3f}; Mantel 置换 P={cnt / (perm + 1):.4f}")

# 区内同质性: 北方三区 vs 南方四区 的 mtDNA 平均成对 FST
N_regs = ['华北', '东北', '西北']
S_regs = ['华中', '华东', '华南', '西南']
Mf = M.astype(float)
def mean_block(regs):
    vals = [Mf.loc[a, b] for i, a in enumerate(regs) for b in regs[i + 1:]]
    return float(np.mean(vals)), len(vals)
mN, kN = mean_block(N_regs)
mS, kS = mean_block(S_regs)
# 置换检验: 从全部 21 对中随机抽 kN 对作为对照分布
all_pairs = [(a, b) for i, a in enumerate(REG_ORDER) for b in REG_ORDER[i + 1:]]
vals_all = np.array([Mf.loc[a, b] for a, b in all_pairs])
perm2 = 9999
cnt2 = 0
for _ in range(perm2):
    sel = rng.choice(len(vals_all), size=kN, replace=False)
    if vals_all[sel].mean() <= mN:
        cnt2 += 1
print(f"区内 mtDNA 平均成对 FST: 北方三区 {mN:.4f} (k={kN}) vs 南方四区 {mS:.4f} (k={kS}); "
      f"北方低于随机对照的单侧置换 P={cnt2 / (perm2 + 1):.4f}")

# ---------- 5. 与 Ans1 / 纬度的相关 (区域级) ----------
inf = pd.read_pickle(os.path.join(BASE, "09.mtdna", "data", "our_breeds.pkl"))
q = pd.read_csv(os.path.join(DATA, "00.raw_data", "Pop.mean.2.Q.txt"),
                sep='\t').rename(columns={'ID': 'Pop'})
inf = inf.drop(columns=[c for c in inf.columns if c.startswith('Ans')], errors='ignore')
inf = inf.merge(q[['Pop', 'Ans1', 'Ans2']], on='Pop', how='left')
assert inf['Ans1'].notna().all(), "Ans1 merge 失败"
inf.to_pickle(os.path.join(BASE, "09.mtdna", "data", "our_breeds.pkl"))
reg_meta = inf.groupby('region').agg(lat=('lat', 'mean'), Ans1=('Ans1', 'mean')).reindex(REG_ORDER)
reg_tab = pd.concat([freq, div[['n_haplogroups', 'haplogroup_diversity_H', 'n_haplotypes',
                                'haplotype_diversity_Hd']], reg_meta], axis=1)
reg_tab.round(4).to_csv(os.path.join(OUT, 'mtdna_region_master_table.tsv'), sep='\t')
print("\n=== 区域主表 (mtDNA 谱 + 多样性 + 纬度 + Ans1) ===")
print(reg_tab.round(3).to_string())

stat_rows = []
for col in ['A', 'B', 'C', 'E', 'F', 'G', 'n_haplogroups', 'haplogroup_diversity_H',
            'n_haplotypes', 'haplotype_diversity_Hd']:
    if col in reg_tab:
        r1, p1_ = stats.spearmanr(reg_tab[col], reg_tab['lat'])
        r2, p2_ = stats.spearmanr(reg_tab[col], reg_tab['Ans1'])
        stat_rows.append(dict(variable=col, rho_vs_lat=r1, P_lat=p1_, rho_vs_Ans1=r2, P_Ans1=p2_))
st = pd.DataFrame(stat_rows)
st.round(4).to_csv(os.path.join(OUT, 'mtdna_region_correlations.tsv'), sep='\t')
print("\n=== 区域级 Spearman (n=7) ===")
print(st.round(3).to_string())

# ---------- 6. 品种级直接对照 (mtDNA 谱 vs 我们的核基因组) ----------
BREED_MAP = {  # Miao/论文名 -> 我们的 Pop
    'Gushi': 'HGS', 'Qingyuan blotted chicken': 'QYP', 'Lindian': 'LND',
    'Wuding': 'WUD', 'Yanjin': 'YJB', 'Chahua': 'CHH', 'Tengchongxue': 'TCS',
    'Shek-Ki': 'ZSL',  # 石岐鸡 ↔ 中山沙栏鸡 (同源产地, 谨慎)
}
rows = []
for mb, pop in BREED_MAP.items():
    sub = dom[dom['Breeds/Common Name'] == mb]
    if len(sub) == 0:
        continue
    p = sub.groupby('hg')['w'].sum() / sub['w'].sum()
    our = inf[inf['Pop'] == pop]
    if our.empty:
        continue
    rows.append(dict(mtdna_breed=mb, Pop=pop, our_breed=our['Fullname'].iloc[0],
                     region=our['region'].iloc[0], cluster=our['ID1'].iloc[0],
                     n_mt=int(sub['w'].sum()), A=p.get('A', 0), B=p.get('B', 0), C=p.get('C', 0),
                     E=p.get('E', 0), F=p.get('F', 0), G=p.get('G', 0),
                     Ans1=our['Ans1'].iloc[0], lat=our['lat'].iloc[0]))
# 补充 Sha 2019 北京油鸡 (BJY) 与 Gao 2017 江西 4 品种 (AYW/BEY/CRP/DXL)
extra = [
    dict(mtdna_breed='Beijing You (Sha 2019)', Pop='BJY', region='华北', cluster='Cluster_N',
         n_mt=41, A=2 / 41, B=0, C=0, E=39 / 41, F=0, G=0),
    dict(mtdna_breed='Anyi Gray (Gao 2017)', Pop='AYW', region='华中', cluster='Cluster_N',
         n_mt=30, A=3 / 30, B=12 / 30, C=15 / 30, E=0, F=0, G=0),
    dict(mtdna_breed='Baier Yellow (Gao 2017)', Pop='BEY', region='华中', cluster='Cluster_N',
         n_mt=30, A=8 / 30, B=21 / 30, C=1 / 30, E=0, F=0, G=0),
    dict(mtdna_breed='Chongren Partridge (Gao 2017)', Pop='CRP', region='华中', cluster='Cluster_S',
         n_mt=30, A=2 / 30, B=23 / 30, C=1 / 30, E=4 / 30, F=0, G=0),
    dict(mtdna_breed='Dongxiang Blue-shell (Gao 2017)', Pop='DXL', region='华中', cluster='Cluster_S',
         n_mt=30, A=13 / 30, B=4 / 30, C=2 / 30, E=11 / 30, F=0, G=0),
]
for e in extra:
    our = inf[inf['Pop'] == e['Pop']]
    if not our.empty:
        e.update(our_breed=our['Fullname'].iloc[0], Ans1=our['Ans1'].iloc[0], lat=our['lat'].iloc[0])
    rows.append(e)
bl = pd.DataFrame(rows).set_index('Pop').sort_values(['cluster', 'Ans1'])
bl.round(4).to_csv(os.path.join(OUT, 'mtdna_breed_level_overlap.tsv'), sep='\t')
print("\n=== 品种级 mtDNA × 核基因组对照表 ===")
print(bl.round(3).to_string())

# 品种级相关: SW 残存 lineage (F+G) / 单倍型多样度 vs Ans1、纬度
bl['FG'] = bl['F'] + bl['G']
for col in ['FG', 'A', 'B', 'E']:
    r, p_ = stats.spearmanr(bl[col], bl['Ans1'])
    r2, p2_ = stats.spearmanr(bl[col], bl['lat'])
    print(f"品种级 {col} vs Ans1: ρ={r:.3f} P={p_:.3f} | vs lat: ρ={r2:.3f} P={p2_:.3f} (n={len(bl)})")

# ---------- 7. 汇总写入 ----------
with open(os.path.join(OUT, 'mtdna_stats_summary.txt'), 'w', encoding='utf-8') as f:
    f.write("mtDNA 区域整合分析汇总 (Miao et al. 2013 Heredity Table S1, 中国地方鸡 2,426)\n")
    f.write("=" * 70 + "\n\n")
    f.write(f"七地区单倍型谱 χ² 同质性检验: χ²={chi2:.1f}, df={dof}, P={p_chi2:.3e}\n")
    f.write(f"mtDNA FST vs 常染色体区域 FST (21 对): Pearson r={rp:.3f} (P={pp:.3f}), "
            f"Spearman ρ={rs:.3f} (P={ps:.3f}), Mantel 9999 置换 P={cnt / (perm + 1):.4f}\n")
    f.write(f"区内 mtDNA 平均成对 FST: 北方三区 {mN:.4f} vs 南方四区 {mS:.4f}; "
            f"北方低于随机对照 P={cnt2 / (perm2 + 1):.4f}\n\n")
    f.write("区域级 Spearman 相关 (n=7):\n")
    f.write(st.round(4).to_string() + "\n\n")
    f.write("品种级对照 (n=%d):\n" % len(bl))
    for col in ['FG', 'A', 'B', 'E']:
        r, p_ = stats.spearmanr(bl[col], bl['Ans1'])
        r2, p2_ = stats.spearmanr(bl[col], bl['lat'])
        f.write(f"  {col} vs Ans1: ρ={r:.3f} P={p_:.3f} | vs lat: ρ={r2:.3f} P={p2_:.3f}\n")
print("\n全部结果已写入 09.mtdna/results/")
