# -*- coding: utf-8 -*-
"""KEGG over-representation for the GEA candidate genes.

Mapping is by identifier: Ensembl GRCg6a gene -> NCBI GeneID, from the Ensembl release 105
entrez table. No gene symbol is involved, so nothing can be resolved to the wrong paralogue.

Background: genes within 5 kb of the LD-pruned SNPs actually examined.
Correction: Benjamini-Hochberg across the pathways tested.

Output: enrichment_KEGG_strict.tsv
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import enrich_common as ec

genes = ec.load_genes()
cand_ids, bg_ids = ec.load_sets()
ens2eg = ec.load_ens2entrez()
pw2eg, pw_name = ec.load_kegg_pathways()

q_eg = {ens2eg[g] for g in cand_ids if g in ens2eg}
b_eg = {ens2eg[g] for g in bg_ids if g in ens2eg}
print(f"\n[KEGG] candidates {len(cand_ids)} -> with GeneID {len(q_eg)}")
print(f"[KEGG] background {len(bg_ids)} -> with GeneID {len(b_eg)}")

eg2pw = {}
for pw, egs in pw2eg.items():
    for e in egs:
        if e in b_eg or e in q_eg:
            eg2pw.setdefault(e, set()).add(pw)
pw2gene = {}
for e, pws in eg2pw.items():
    for pw in pws:
        pw2gene.setdefault(pw, set()).add(e)

df = ec.enrich(q_eg, b_eg, pw2gene)
print(f"[KEGG] pathways tested {len(df)} | FDR < 0.05 {int((df.fdr < 0.05).sum())}")

eg2sym = {}
for gid, sym in zip(genes.gene_id, genes.sym):
    if gid in ens2eg and sym and not sym.startswith("ENSGALG"):
        eg2sym.setdefault(ens2eg[gid], sym)
df["term_name"] = df.term.map(pw_name)
df["gene_symbols"] = df.genes.apply(
    lambda s: ";".join(sorted(eg2sym.get(int(x), "GeneID:" + x) for x in s.split(";"))))
df.to_csv(os.path.join(ec.ANN, "enrichment_KEGG_strict.tsv"), sep="\t", index=False)

print("\npathways:")
for _, r in df.head(8).iterrows():
    print(f"  {r.term} {str(r.term_name)[:40]:<42} n={r.n_query} p={r.p:.2e} FDR={r.fdr:.4f}")
    print(f"        {r.gene_symbols}")
