# -*- coding: utf-8 -*-
"""GO over-representation for the GEA candidate genes.

Mapping is by gene symbol, because the chicken GO Annotation File is issued per UniProt
accession and the accession set of the release 105 annotation has drifted too far from the
current file to be usable (only a minority of the candidates still match by accession,
whereas most are recovered by symbol).

A gene enters the test only when its symbol is unique in the gene annotation and present in
the GAF. Background: genes within 5 kb of the LD-pruned SNPs examined. Correction:
Benjamini-Hochberg within each GO aspect separately, the convention used by enrichGO.

Output: enrichment_GO_strict.tsv
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import enrich_common as ec

genes = ec.load_genes()
cand_ids, bg_ids = ec.load_sets()
gaf = ec.load_gaf()

# unique symbols only
per_sym = genes.groupby("sym").gene_id.nunique()
uniq = genes[genes.sym.isin(per_sym[per_sym == 1].index) & (genes.sym != "")]
gid2sym = dict(zip(uniq.gene_id, uniq.sym))

q_syms = {gid2sym[g] for g in cand_ids if g in gid2sym}
b_syms = {gid2sym[g] for g in bg_ids if g in gid2sym}
q_ann, b_ann = q_syms & set(gaf), b_syms & set(gaf)
print(f"\n[GO] candidates {len(cand_ids)} -> named {len(q_syms)} -> annotated {len(q_ann)}")
print(f"[GO] background {len(bg_ids)} -> named {len(b_syms)} -> annotated {len(b_ann)}")

name, ns = {}, {}
cur = None
with open(os.path.join(ec.WORK, "go-basic.obo"), encoding="utf-8") as f:
    for line in f:
        line = line.rstrip("\n")
        if line == "[Term]":
            cur = {}
        elif cur is not None and line.startswith("id: GO:"):
            cur["id"] = line[4:].strip()
        elif cur is not None and line.startswith("name: "):
            cur["name"] = line[6:]
        elif cur is not None and line.startswith("namespace: "):
            cur["ns"] = line[11:]
        elif cur is not None and line.startswith("is_obsolete: true"):
            cur["obs"] = True
        elif line == "" and cur:
            if cur.get("id") and not cur.get("obs"):
                name[cur["id"]] = cur.get("name", "")
                ns[cur["id"]] = {"biological_process": "BP", "cellular_component": "CC",
                                 "molecular_function": "MF"}.get(cur.get("ns", ""), "")
            cur = None

parts = []
for lab in ("BP", "CC", "MF"):
    term2gene = {}
    for s, ts in gaf.items():
        for t in ts:
            if ns.get(t) == lab:
                term2gene.setdefault(t, set()).add(s)
    d = ec.enrich(q_ann, b_ann, term2gene)
    if len(d):
        d["aspect"] = lab
        parts.append(d)
        print(f"[GO] {lab}: tested {len(d)} | FDR < 0.05 {int((d.fdr < 0.05).sum())}")

df = pd.concat(parts, ignore_index=True).sort_values("p").reset_index(drop=True)
df["term_name"] = df.term.map(name)
print(f"[GO] total tested {len(df)} | FDR < 0.05 {int((df.fdr < 0.05).sum())}")
df.to_csv(os.path.join(ec.ANN, "enrichment_GO_strict.tsv"), sep="\t", index=False)

print("\ntop terms:")
for _, r in df.head(10).iterrows():
    print(f"  {r.term} {str(r.term_name)[:44]:<46} n={r.n_query} p={r.p:.2e} FDR={r.fdr:.4f}")
