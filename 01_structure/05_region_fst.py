import os
PROJ = os.environ.get("PROJ_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
DATA = os.environ.get("DATA_ROOT", PROJ)
DERIVED = os.environ.get("DERIVED_ROOT", os.path.join(PROJ, "derived"))
"""Region-level WC FST with the region treated as one pooled population.

This is the definition behind plink2's *.wc.fst.matrix.tsv (each region pooled
into a single gene pool). Computed here from the same 36,527 chip SNPs so the
two region-level definitions can be compared on identical data.
"""
import numpy as np
import pandas as pd

BASE = os.path.join(DATA, "02.GEA_1555_imputed")
WORK = os.path.join(BASE, "12.wc84_chip_fst")
BED = os.path.join(BASE, "11.structure_support", "chip1555")
OFF = os.path.join(BASE, "05.future_offset")
RAW = os.path.join(DATA, "00.raw_data")

fam = pd.read_csv(BED + '.fam', sep=r'\s+', header=None)
bim = pd.read_csv(BED + '.bim', sep=r'\s+', header=None)
n_ind, n_snp = len(fam), len(bim)
bps = (n_ind + 3) // 4
raw = np.fromfile(BED + '.bed', dtype=np.uint8, offset=3)
bits = np.unpackbits(raw.reshape(n_snp, bps), axis=1).reshape(n_snp, bps, 4, 2)
codes = (bits[:, :, :, 0] * 2 + bits[:, :, :, 1])[:, :, ::-1]
codes = codes.reshape(n_snp, bps * 4)[:, :n_ind]
auto = bim[0].astype(str).isin([str(i) for i in list(range(1, 29)) + [30, 31, 32, 33]]).values
codes = codes[auto]

breed = np.array([i.split('_')[0] for i in fam[1].astype(str)])
integ = pd.read_csv(OFF + r'\integration_breeds_full_1_33.tsv', sep='\t')
abbr = pd.read_csv(OFF + r'\pop_region_abbr.csv')
b2r = dict(zip(integ.Pop, integ.region))
b2a = dict(zip(abbr.Pop, abbr.region_abbr))
region = np.array([b2a[b] for b in breed])
regs = ['CC', 'EC', 'NC', 'NE', 'NW', 'SC', 'SW']

st = {}
for r in regs:
    ix = np.where(region == r)[0]
    sub = codes[:, ix]
    n = (sub != 1).sum(1)
    het = (sub == 2).sum(1)
    a2 = (sub == 3).sum(1) * 2 + het
    st[r] = dict(n=n.astype(float),
                 p=np.where(n > 0, a2 / (2 * np.maximum(n, 1)), np.nan),
                 h=np.where(n > 0, het / np.maximum(n, 1), np.nan))
print('individuals per region:', {r: int((region == r).sum()) for r in regs})


def wc84(i, j):
    p1, p2 = st[i]['p'], st[j]['p']
    h1, h2 = st[i]['h'], st[j]['h']
    n1, n2 = st[i]['n'], st[j]['n']
    ok = (n1 > 1) & (n2 > 1) & np.isfinite(p1) & np.isfinite(p2)
    n1, n2, p1, p2, h1, h2 = n1[ok], n2[ok], p1[ok], p2[ok], h1[ok], h2[ok]
    r = 2.0
    nbar = (n1 + n2) / r
    pbar = (n1 * p1 + n2 * p2) / (n1 + n2)
    hbar = (n1 * h1 + n2 * h2) / (n1 + n2)
    s2 = (n1 * (p1 - pbar) ** 2 + n2 * (p2 - pbar) ** 2) / ((r - 1) * nbar)
    nc = (r * nbar - (n1 ** 2 + n2 ** 2) / (r * nbar)) / (r - 1)
    a = (nbar / nc) * (s2 - (pbar * (1 - pbar) - (r - 1) / r * s2 - hbar / 4) / (nbar - 1))
    b = (nbar / (nbar - 1)) * (pbar * (1 - pbar) - (r - 1) / r * s2
                               - (2 * nbar - 1) / (4 * nbar) * hbar)
    c = hbar / 2
    return np.nansum(a) / np.nansum(a + b + c)


M = pd.DataFrame(0.0, index=regs, columns=regs)
for i in range(len(regs)):
    for j in range(i + 1, len(regs)):
        v = wc84(regs[i], regs[j])
        M.iloc[i, j] = v
        M.iloc[j, i] = v
M.to_csv(WORK + r'\region_pooled_wc84.tsv', sep='\t')
print('\npooled-region WC FST (this run):')
print(M.round(4).to_string())

pl = pd.read_csv(RAW + r'\1555_55.stand.geno0.1maf0.01.autosome.wc.fst.matrix.tsv',
                 sep='\t', index_col=0)
iu = np.triu_indices(len(regs), 1)
rg = np.array(regs)
a = np.array([M.loc[x, y] for x, y in zip(rg[iu[0]], rg[iu[1]])])
b = np.array([pl.loc[x, y] for x, y in zip(rg[iu[0]], rg[iu[1]])])
print('\nvs plink2 pooled matrix: max |diff| = %.2e | corr = %.6f'
      % (np.abs(a - b).max(), np.corrcoef(a, b)[0, 1]))
