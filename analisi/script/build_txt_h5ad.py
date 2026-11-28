"""Converte una matrice di conteggi GEO in testo (geni sulle righe, cellule sulle colonne) in un
h5ad sparso (cellule × geni, int32), unendo l'annotazione per cellula degli autori e la tabella dei
campioni (paziente). Lettura a blocchi di righe: nessuna matrice densa completa in memoria.

Uso:
  python build_txt_h5ad.py GSE131907 <matrice.txt.gz> <annotazione.txt.gz> <campioni.csv> <out.h5ad>
  python build_txt_h5ad.py GSE132465 ...
"""
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


def read_matrix(path):
    """Legge riga per riga (gene per gene) con np.fromstring: ogni riga diventa una riga sparsa."""
    import gzip
    genes, rows, cols, vals = [], [], [], []
    t0 = time.time()
    with gzip.open(path, "rt") as f:
        cells = np.asarray(f.readline().rstrip("\n").split("\t")[1:])
        for i, line in enumerate(f):
            g, rest = line.split("\t", 1)
            v = np.fromstring(rest, dtype=np.int32, sep="\t")
            if v.size != cells.size:
                raise SystemExit(f"riga {i}: {v.size} valori, attesi {cells.size}")
            nz = np.flatnonzero(v)
            genes.append(g)
            rows.append(np.full(nz.size, i, dtype=np.int32))
            cols.append(nz.astype(np.int32))
            vals.append(v[nz])
            if i % 2000 == 0:
                print(f"  righe {i:,}  {time.time() - t0:.0f} s", flush=True)
    m = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                      shape=(len(genes), cells.size), dtype=np.int32)
    return cells, np.asarray(genes), m.T.tocsr()


def main():
    gse, mpath, apath, spath, out = sys.argv[1:6]
    cells, genes, X = read_matrix(mpath)
    print(f"matrice {X.shape}, nnz {X.nnz:,}")
    ann = pd.read_csv(apath, sep="\t", index_col=0)
    samples = pd.read_csv(spath)
    obs = pd.DataFrame(index=pd.Index(cells, name="cell"))
    obs = obs.join(ann, how="left")
    if gse == "GSE131907":
        s = samples.set_index("title")
        obs["patient"] = obs["Sample"].map(s["patient id"])
        obs["tissue"] = obs["Sample_Origin"]
        obs["stage"] = obs["Sample"].map(s["tumor stage"]).astype(str)
    elif gse == "GSE132465":
        obs["patient"] = obs["Patient"]
        obs["tissue"] = obs["Class"]
    else:
        raise SystemExit("GSE non gestito")
    miss = obs["patient"].isna().sum()
    print(f"cellule senza paziente: {miss}")
    for c in obs.columns:
        if obs[c].dtype == object:
            obs[c] = obs[c].astype("category")
    a = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=pd.Index(genes, name="gene")))
    a.var_names_make_unique()
    a.uns["origine"] = f"{gse}: {mpath}; annotazione {apath}; campioni {spath}"
    a.write_h5ad(out, compression="gzip")
    print(f"scritto {out}: {a.n_obs} cellule, {a.n_vars} geni, {a.obs['patient'].nunique()} pazienti")


if __name__ == "__main__":
    main()
