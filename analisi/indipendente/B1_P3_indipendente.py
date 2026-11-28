"""Independent reimplementation of METODI.md section 4 (reference identity + per-cell flag).

Written only from docs/METODI.md sections 1-4 and the input files.
Run: .venv-an/bin/python -I indipendente/B1_P3_indipendente.py  (cwd cartella di lavoro dell'analisi)
"""
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

BUILD = Path("dati/GSE253723/build")
OUT = Path("indipendente/B1_P3_flags.csv")
MARKERS = {"CD4T": ["CD4"], "CD8T": ["CD8A", "CD8B"]}
REF_COMP = "Blood"
MIN_CELLS = 3
MARGIN = 0.20
TOL = 1e-9  # "almeno 0,20" compared with float tolerance
KEY = ["patient", "compartment", "library", "barcode"]
POS_MODE = sys.argv[1] if len(sys.argv) > 1 else "any"  # "any" (primary) or "all" (sensitivity)


def load_contigs():
    man = pd.read_csv(BUILD / "manifest.csv")
    parts = []
    for r in man.itertuples(index=False):
        c = pd.read_csv(BUILD / r.path, dtype={"barcode": str, "cdr3_nt": str})
        c["patient"], c["compartment"], c["library"] = r.patient, r.compartment, r.library
        parts.append(c)
    c = pd.concat(parts, ignore_index=True)
    c = c[c["chain"].isin(["TRA", "TRB"])].copy()
    # contig choice per (cell, chain): max umis, then max reads, then smallest CDR3 (alphabetical)
    c = c.sort_values(KEY + ["chain", "umis", "reads", "cdr3_nt"],
                      ascending=[True] * 5 + [False, False, True], kind="mergesort")
    best = c.drop_duplicates(KEY + ["chain"], keep="first")
    trb = best[best["chain"] == "TRB"][KEY + ["cdr3_nt"]]
    return trb


def main():
    a = ad.read_h5ad(BUILD / "B1.h5ad")
    obs = a.obs[["patient", "compartment", "label", "barcode", "library"]].astype(str).copy()
    obs["obs_name"] = a.obs_names.astype(str)

    # positivity per label on raw counts (count > 0)
    X = a.X.tocsc() if hasattr(a.X, "tocsc") else np.asarray(a.X)
    var = pd.Index(a.var_names.astype(str))
    for lab, genes in MARKERS.items():
        cols = [var.get_loc(g) for g in genes]
        pos = []
        for j in cols:
            v = X[:, j]
            v = np.asarray(v.todense()).ravel() if hasattr(v, "todense") else np.asarray(v).ravel()
            pos.append(v > 0)
        pos = np.vstack(pos)
        obs["pos_" + lab] = pos.any(axis=0) if POS_MODE == "any" else pos.all(axis=0)

    trb = load_contigs()
    obs = obs.merge(trb, on=KEY, how="left")
    assert len(obs) == a.n_obs
    obs["clone"] = np.where(obs["cdr3_nt"].notna(), obs["patient"] + "|" + obs["cdr3_nt"].fillna(""), None)

    # reference identity: reference compartment only, >= MIN_CELLS cells of the clone
    ref = obs[(obs["compartment"] == REF_COMP) & obs["clone"].notna()]
    labs = list(MARKERS)
    g = ref.groupby("clone")
    fr = g[["pos_" + l for l in labs]].mean()
    fr.columns = labs
    n = g.size()
    fr = fr[n >= MIN_CELLS]
    ident = {}
    for clone, row in fr.iterrows():
        vals = row.sort_values(ascending=False, kind="mergesort")
        top, second = vals.iloc[0], (vals.iloc[1] if len(vals) > 1 else 0.0)
        if top - second >= MARGIN - TOL:
            ident[clone] = vals.index[0]
    obs["ref_identity"] = obs["clone"].map(ident)

    judged = (obs["compartment"] != REF_COMP) & obs["ref_identity"].notna() & obs["label"].isin(labs)
    obs["flag"] = pd.Series([None] * len(obs), dtype=object)
    obs.loc[judged, "flag"] = (obs.loc[judged, "label"] != obs.loc[judged, "ref_identity"]).values

    out = obs[["obs_name", "ref_identity", "flag"]]
    if POS_MODE == "any":
        out.to_csv(OUT, index=False)

    print(f"positivity mode: {POS_MODE}")
    print(f"clones evaluable in {REF_COMP} (>= {MIN_CELLS} cells): {len(fr)}")
    print(f"clones with reference identity: {len(ident)}  "
          f"({pd.Series(ident).value_counts().to_dict()})")
    print(f"cells with TRB clone: {obs['clone'].notna().sum()}")
    print(f"judged cells: {int(judged.sum())}")
    j = obs[judged]
    tab = j.groupby("compartment")["flag"].agg(judged="size", flagged=lambda s: int(s.astype(bool).sum()))
    print(tab.to_string())
    print("by ref_identity x label (judged):")
    print(pd.crosstab(j["ref_identity"], j["label"]).to_string())


if __name__ == "__main__":
    main()
