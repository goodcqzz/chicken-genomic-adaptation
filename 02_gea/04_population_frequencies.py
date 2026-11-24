import os
PROJ = os.environ.get("PROJ_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
DATA = os.environ.get("DATA_ROOT", PROJ)
DERIVED = os.environ.get("DERIVED_ROOT", os.path.join(PROJ, "derived"))
# per-population allele-1 (A1) frequencies directly from plink bed (empirically calibrated coding)
import numpy as np, pandas as pd

QC = os.path.join(DATA, "02.GEA_1555_imputed", "01.vcf_qc")
FLL = os.path.join(DATA, "02.GEA_1555_imputed", "04.freq_latlong")

bim = pd.read_csv(f'{QC}\\1555_imp_qc.bim', sep=r'\s+', header=None,
                  names=['CHR','SNP','CM','POS','A1','A2'], dtype={'CHR': str})
fam = pd.read_csv(f'{QC}\\1555_imp_qc.fam', sep=r'\s+', header=None,
                  names=['FID','IID','PAT','MAT','SEX','PHENO'])
n_snp, n_ind = len(bim), len(fam)
print('SNPs:', n_snp, 'individuals:', n_ind)

with open(f'{QC}\\1555_imp_qc.bed', 'rb') as f:
    magic = f.read(3)
    assert magic[:2] == b'\x6c\x1b', 'bad bed magic'
    row_bytes = (n_ind + 3) // 4
    buf = np.frombuffer(f.read(), dtype=np.uint8).reshape(n_snp, row_bytes)

# calibrate 2-bit code meaning against freqx global counts (first 5 SNPs)
fx = pd.read_csv(f'{QC}\\freqx_by_pop.frqx', sep='\t', nrows=5, dtype={'CHR': str})
targets = ['C(HOM A1)','C(HET)','C(HOM A2)','C(MISSING)']
bits0 = np.unpackbits(buf[:5], axis=1, bitorder='little')
codes0 = (bits0[:, 0::2]*1 + bits0[:, 1::2]*2)[:, :n_ind]
code_of = None
for i in range(5):
    tg = [int(fx.iloc[i][t]) for t in targets]
    cnt = np.bincount(codes0[i], minlength=4)
    m = {}
    for code in range(4):
        for name, val in zip(['homA1','het','homA2','miss'], tg):
            if cnt[code] == val: m[code] = name
    assert len(set(m.values())) == 4, f'ambiguous coding at SNP {i}: {cnt} vs {tg}'
    if code_of is None: code_of = m
    else: assert code_of == m, 'inconsistent coding'
print('code map:', code_of)

dose_lut = np.array([{'homA1': 2.0, 'het': 1.0, 'homA2': 0.0, 'miss': np.nan}[code_of[c]] for c in range(4)], dtype=np.float32)
miss_code = [c for c, v in code_of.items() if v == 'miss'][0]

breeds = fam['IID'].str.split('_').str[0].values
uniq = np.sort(np.unique(breeds))
n_pop = len(uniq)
pop_idx = np.searchsorted(uniq, breeds)

sum_dose = np.zeros((n_snp, n_pop), dtype=np.float64)
n_called = np.zeros((n_snp, n_pop), dtype=np.float32)
CHUNK = 40000
for s in range(0, n_snp, CHUNK):
    e = min(s + CHUNK, n_snp)
    bits = np.unpackbits(buf[s:e], axis=1, bitorder='little')
    codes = (bits[:, 0::2]*1 + bits[:, 1::2]*2)[:, :n_ind].astype(np.uint8)
    dose = dose_lut[codes]                      # chunk x n_ind
    ok = (codes != miss_code).astype(np.float32)
    for j in range(n_pop):
        pj = (pop_idx == j)
        sum_dose[s:e, j] = np.nansum(dose[:, pj], axis=1)
        n_called[s:e, j] = ok[:, pj].sum(axis=1)
af = sum_dose / np.maximum(2*n_called, 1)
af_df = pd.DataFrame(af, columns=uniq)
af_df.insert(0, 'SNP', bim['SNP'].values)
af_df.to_csv(f'{FLL}\\allele_freq_55pop_allQC.tsv.gz', sep='\t', index=False, compression='gzip')
print('saved per-pop A1 freq matrix:', af_df.shape)
print(af_df.iloc[:3, :6].to_string())
