import os
PROJ = os.environ.get("PROJ_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
DATA = os.environ.get("DATA_ROOT", PROJ)
DERIVED = os.environ.get("DERIVED_ROOT", os.path.join(PROJ, "derived"))
"""F_CT for the N/S split, three ways, with 9,999 permutations.

(1) Nei hierarchical gene-diversity decomposition on breed allele frequencies
    (the estimator used by run_amova_dapc.R), on the same 36,527 autosomal
    chip SNPs that the WC84 F_ST matrix uses.
(2) The same decomposition with the group labels permuted 9,999 times.
(3) A distance-based (PERMANOVA) partition of the WC84 F_ST matrix itself,
    i.e. what can be recovered from the pairwise F_ST values alone.
"""
import numpy as np
import pandas as pd

BASE = os.path.join(DATA, "02.GEA_1555_imputed")
WORK = os.path.join(BASE, "12.wc84_chip_fst")
BED = os.path.join(BASE, "11.structure_support", "chip1555")
OFF = os.path.join(BASE, "05.future_offset")
NP = 9999
rng = np.random.default_rng(20261024)

# ---------- genotypes -> per-breed allele counts ----------
fam = pd.read_csv(BED + '.fam', sep=r'\s+', header=None)
bim = pd.read_csv(BED + '.bim', sep=r'\s+', header=None)
n_ind, n_snp = len(fam), len(bim)
bps = (n_ind + 3) // 4
raw = np.fromfile(BED + '.bed', dtype=np.uint8, offset=3)
bits = np.unpackbits(raw.reshape(n_snp, bps), axis=1).reshape(n_snp, bps, 4, 2)
codes = (bits[:, :, :, 0] * 2 + bits[:, :, :, 1])[:, :, ::-1]
codes = codes.reshape(n_snp, bps * 4)[:, :n_ind]

iid = fam[1].astype(str)
breed = np.array([i.split('_')[0] for i in iid])
breeds = sorted(set(breed))
auto = bim[0].astype(str).isin([str(i) for i in list(range(1, 29)) + [30, 31, 32, 33]]).values

codes = codes[auto]
cnt = np.zeros((codes.shape[0], len(breeds)))
den = np.zeros_like(cnt)
for k, b in enumerate(breeds):
    sub = codes[:, breed == b]
    a2 = (sub == 3).sum(1) * 2 + (sub == 2).sum(1)
    nn = (sub != 1).sum(1)
    cnt[:, k] = a2
    den[:, k] = 2 * nn
print('SNPs %d | breeds %d | gene copies/SNP median %d'
      % (codes.shape[0], len(breeds), int(np.median(den.sum(1)))))

# ---------- hierarchical Nei decomposition (run_amova_dapc.R) ----------
integ = pd.read_csv(OFF + r'\integration_breeds_full_1_33.tsv', sep='\t')
clu = dict(zip(integ.Pop, integ.ID1.str.replace('^Cluster_', '', regex=True)))
isN = np.array([clu[b] == 'N' for b in breeds])
print('N breeds %d | S breeds %d' % (isN.sum(), (~isN).sum()))

pT = cnt.sum(1) / den.sum(1)
hT = 2 * pT * (1 - pT)
w = den / den.sum(1, keepdims=True)
pB = cnt / den
hB = (w * 2 * pB * (1 - pB)).sum(1)


def hG_of(mask_n):
    n1 = den[:, mask_n].sum(1); c1 = cnt[:, mask_n].sum(1)
    n2 = den[:, ~mask_n].sum(1); c2 = cnt[:, ~mask_n].sum(1)
    p1 = c1 / n1; p2 = c2 / n2
    return (n1 * 2 * p1 * (1 - p1) + n2 * 2 * p2 * (1 - p2)) / (n1 + n2)


ok = (hT > 0) & np.isfinite(hT)
sT, sB = hT[ok].sum(), hB[ok].sum()


def stats_of(mask_n):
    sG = hG_of(mask_n)[ok].sum()
    return 1 - sG / sT, 1 - sB / sG, 1 - sB / sT, sG


f_ct, f_sc, f_st, sG = stats_of(isN)
print('\n=== Nei hierarchical decomposition (36,527 SNPs) ===')
print('F_CT = %.4f  (among N/S,  %.2f%% of H_T)' % (f_ct, 100 * (sT - sG) / sT))
print('F_SC = %.4f  (breeds within groups, %.2f%%)' % (f_sc, 100 * (sG - sB) / sT))
print('F_ST = %.4f  (within breeds, %.2f%%)' % (f_st, 100 * sB / sT))

perm = np.empty(NP)
for i in range(NP):
    perm[i] = stats_of(rng.permutation(isN))[0]
p_val = (1 + (perm >= f_ct).sum()) / (1 + NP)
print('\npermutations: %d | null F_CT [%.4f, %.4f], mean %.4f'
      % (NP, perm.min(), perm.max(), perm.mean()))
print('observed F_CT = %.4f | P = %.4f (one-sided)' % (f_ct, p_val))

# ---------- distance-based partition of the FST matrix ----------
wc = pd.read_csv(WORK + r'\wc84_pairwise_55.tsv', sep='\t')
M = pd.DataFrame(0.0, index=breeds, columns=breeds)
for _, r in wc.iterrows():
    M.loc[r.breed1, r.breed2] = r.FST_wc84
    M.loc[r.breed2, r.breed1] = r.FST_wc84
D2 = M.values ** 2
iu = np.triu_indices(len(breeds), 1)


def permanova(mask_n):
    # Anderson (2001), eq. 3-4: SS_T = sum(d2)/N, SS_W = sum_g sum_g(d2)/n_g,
    # where N / n_g are numbers of BREEDS (samples), not of pairs.
    ss_tot = D2[iu].sum() / len(breeds)
    ss_within = 0.0
    for g in (mask_n, ~mask_n):
        sub = D2[np.ix_(g, g)]
        iu2 = np.triu_indices(int(g.sum()), 1)
        ss_within += sub[iu2].sum() / int(g.sum())
    ss_among = ss_tot - ss_within
    a = 2
    F = (ss_among / (a - 1)) / (ss_within / (len(breeds) - a))
    return F, ss_among / ss_tot


F_obs, R2 = permanova(isN)
permF = np.empty(NP)
for i in range(NP):
    permF[i] = permanova(rng.permutation(isN))[0]
pF = (1 + (permF >= F_obs).sum()) / (1 + NP)
print('\n=== distance-based partition of the WC84 F_ST matrix ===')
print('pseudo-F = %.3f | R2 (share of among-breed F_ST variance between N/S) = %.4f'
      % (F_obs, R2))
print('permutations: %d | null F [%.2f, %.2f] | P = %.4f' % (NP, permF.min(), permF.max(), pF))

out = pd.DataFrame({
    'analysis': ['Nei F_CT (allele freqs)', 'Nei F_SC', 'Nei F_ST',
                 'Nei F_CT perm P', 'FST-matrix pseudo-F', 'FST-matrix R2',
                 'FST-matrix perm P', 'permutations'],
    'value': [f_ct, f_sc, f_st, p_val, F_obs, R2, pF, NP]})
out.to_csv(WORK + r'\fct_ns_perm9999.tsv', sep='\t', index=False)
print('\nwritten fct_ns_perm9999.tsv')
