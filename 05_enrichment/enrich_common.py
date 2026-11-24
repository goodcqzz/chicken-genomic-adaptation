import os
PROJ = os.environ.get("PROJ_ROOT", os.path.abspath(os.path.join(os.path.dirname(__file__), "..")))
DATA = os.environ.get("DATA_ROOT", PROJ)
DERIVED = os.environ.get("DERIVED_ROOT", os.path.join(PROJ, "derived"))
# -*- coding: utf-8 -*-
"""Shared mapping layer for the GO and KEGG enrichment.

Two identifiers, chosen per annotation source because only one route reaches each:

  KEGG   Ensembl gene -> NCBI GeneID, from the Ensembl GRCg6a release 105 entrez table.
         Identifier based, no symbol involved, unambiguous by construction.
  GO     gene symbol, because the chicken GO Annotation File is keyed by UniProt accession
         and the accession set in Ensembl 105 has drifted too far from the current file
         (only a minority of the candidates still match, whereas most are recovered by symbol).

The two routes are deliberately different.

No scipy / statsmodels dependency: the hypergeometric tail and Benjamini-Hochberg correction
are implemented here so the result cannot drift with a package version.
"""
import gzip
import math
import os

import numpy as np
import pandas as pd

BASE = os.path.join(DATA, "02.GEA_1555_imputed")
ANN = os.path.join(BASE, "03.candidate_annotation")
GEA = os.path.join(BASE, "02.gea")
WORK = os.path.join(DERIVED, "07.candidate")
FLANK = 5000
MIN_GENES = 3


def load_genes():
    """GRCg6a gene table with the symbol used for the GO side only."""
    g = pd.read_csv(os.path.join(ANN, "genes_gtf_GRCg6a105.tsv"), sep="\t", dtype={"chr": str})
    g["sym"] = g.gene_name.fillna("").astype(str).str.split(";").str[0].str.strip()
    return g


def load_sets():
    """Candidate genes and the detectable background (genes within 5 kb of a tested SNP)."""
    cand = pd.read_csv(os.path.join(ANN, "candidate_genes_priority_1_33.tsv"), sep="\t")
    cand_ids = set(cand.gene_id)

    snp = pd.read_csv(os.path.join(GEA, "snp_info_ldprune.tsv"), sep="\t", dtype={"CHR": str})
    genes = pd.read_csv(os.path.join(ANN, "genes_gtf_GRCg6a105.tsv"), sep="\t", dtype={"chr": str})
    gidx = {c: d.sort_values("start") for c, d in genes.groupby("chr")}
    bg = set()
    for c, d in snp.groupby("CHR"):
        g = gidx.get(c)
        if g is None:
            continue
        starts = g["start"].values - FLANK
        for pos in d.POS.values:
            j = np.searchsorted(starts, pos)
            win = g.iloc[max(0, j - 60):j + 60]
            bg.update(win.loc[(win["end"] + FLANK >= pos) & (win["start"] - FLANK <= pos), "gene_id"])
    bg |= cand_ids
    return cand_ids, bg


def load_ens2entrez():
    """Ensembl GRCg6a gene -> NCBI GeneID, from the release 105 entrez table."""
    out = {}
    path = os.path.join(WORK, "Gallus_gallus.GRCg6a.105.entrez.tsv.gz")
    with gzip.open(path, "rt", encoding="utf-8") as f:
        next(f)
        for line in f:
            fl = line.rstrip("\n").split("\t")
            if len(fl) < 5 or fl[4] != "EntrezGene":
                continue
            out.setdefault(fl[0], set()).add(int(fl[3]))
    multi = sum(1 for v in out.values() if len(v) > 1)
    one = {k: next(iter(v)) for k, v in out.items() if len(v) == 1}
    print(f"[entrez] genes {len(out)} | with >1 GeneID dropped {multi} | kept {len(one)}")
    return one


def load_gaf():
    """Chicken GO annotation, symbol keyed (see module docstring for why)."""
    gaf = {}
    with gzip.open(os.path.join(WORK, "goa_chicken_fresh.gaf.gz"), "rt") as f:
        for line in f:
            if line.startswith("!"):
                continue
            fl = line.rstrip("\n").split("\t")
            if len(fl) < 9 or fl[3] == "NOT":
                continue
            gaf.setdefault(fl[2], set()).add(fl[4])
    return gaf


def load_kegg_pathways():
    """pathway -> set(entrez) and pathway title, from the KEGG REST snapshots."""
    link = pd.read_csv(os.path.join(WORK, "kegg_gga_link_fresh.tsv"), sep="\t", header=None,
                       names=["gga", "path"])
    link["entrez"] = link.gga.str.replace("gga:", "", regex=False).astype(int)
    link["path"] = link.path.str.replace("path:gga", "gga", regex=False)
    names = {}
    for line in open(os.path.join(WORK, "kegg_gga_pathways_fresh.tsv"), encoding="utf-8"):
        p, n = line.rstrip("\n").split("\t")
        names[p.replace("path:gga", "gga")] = n.replace(" - Gallus gallus (chicken)", "")
    return link.groupby("path").entrez.apply(set).to_dict(), names


def hypergeom_sf(q, N, K, n):
    """P(X >= q) for X ~ Hypergeom(N background, K hits in background, n drawn)."""
    if q <= 0:
        return 1.0
    hi = min(K, n)
    if q > hi:
        return 0.0
    lc = math.lgamma
    denom = lc(N + 1) - lc(n + 1) - lc(N - n + 1)
    tot = 0.0
    for k in range(q, hi + 1):
        a, b, c = K - k, n - k, N - K - n + k
        if a < 0 or b < 0 or c < 0:
            continue
        tot += math.exp(lc(K + 1) - lc(k + 1) - lc(a + 1)
                        + lc(N - K + 1) - lc(b + 1) - lc(c + 1) - denom)
    return min(1.0, tot)


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / np.arange(1, n + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)


def enrich(query, background, term2gene, min_genes=MIN_GENES):
    q = query & background
    N, K = len(background), len(q)
    rows = []
    for t, gs in term2gene.items():
        inq = gs & q
        if len(inq) < min_genes:
            continue
        n = len(gs & background)
        rows.append((t, len(inq), n, K, N, hypergeom_sf(len(inq), N, n, K),
                     ";".join(sorted(str(x) for x in inq))))
    if not rows:
        return pd.DataFrame()
    df = pd.DataFrame(rows, columns=["term", "n_query", "n_term_in_bg", "n_query_in_ann",
                                     "n_bg_in_ann", "p", "genes"])
    df["fdr"] = bh(df.p.values)
    return df.sort_values("p").reset_index(drop=True)
