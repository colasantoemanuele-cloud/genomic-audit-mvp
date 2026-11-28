"""Fase A, Modulo A: lo strumento contro due baseline scritte a mano con scikit-learn/scanpy.

- tool: core.leakage_audit.run_leakage_audit con benchmark=False (come `audit-sc leakage --rapido`).
- M1 «sklearn fedele»: la stessa pipeline scritta da capo con sklearn (log-CPM, 2000 HVG e scaler
  stimati nel fold, LogisticRegression C=1 bilanciata) con StratifiedGroupKFold / StratifiedKFold,
  e la macro-F1 di sklearn con le etichette di default (classi di y_true ∪ y_pred), cioè senza la
  regola dello strumento sulle classi assenti dal fold.
- M2 «pratica comune» (scanpy): normalizzazione, log1p, 2000 HVG, scale e PCA a 50 calcolati UNA volta
  su tutte le cellule, poi LogisticRegression su PCA con GroupKFold(5) e KFold(5, shuffle).

Uso: python A_moduloA_confronto.py <h5ad> <target> <patient> <nome> <out.json>
Seme 0 ovunque; training limitato a 20.000 cellule per fold (stessa regola dello strumento) in M1;
M2 senza limite se le cellule sono <= 70.000, altrimenti stesso limite.
"""
import json
import sys
import time

import anndata as ad
import numpy as np
import scanpy as sc
import scipy.sparse as sp
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score
from sklearn.model_selection import GroupKFold, KFold, StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import FunctionTransformer, StandardScaler

from core.leakage_audit import cap_training, run_leakage_audit

sys.path.insert(0, str(__import__('pathlib').Path(__file__).parent))
from codice import codice  # noqa: E402

h5ad, target, patient, name, out = sys.argv[1:6]
SEED = 0
a = ad.read_h5ad(h5ad)
a = a[a.obs[target].notna() & a.obs[patient].notna()].copy()
y = a.obs[target].astype(str).values
g = a.obs[patient].astype(str).values
X = sp.csr_matrix(a.X)
res = {"dataset": name, "h5ad": h5ad, "target": target, "patient": patient, "n_cells": int(len(y)),
       "n_patients": int(len(set(g))), "n_classes": int(len(set(y))), "seed": SEED}

# ---- strumento
t0 = time.time()
r = run_leakage_audit(a, target_col=target, patient_col=patient, seed=SEED, benchmark=False)
res["tool"] = {"grouped": r.grouped.fold_scores, "random": r.random.fold_scores,
               "grouped_mean": r.grouped.mean, "random_mean": r.random.mean, "gap": r.gap,
               "folds_absent": r.grouped.n_folds_with_absent_classes, "seconds": time.time() - t0}
print(name, "tool", res["tool"]["grouped_mean"], res["tool"]["random_mean"], res["tool"]["gap"], flush=True)


# ---- M1: sklearn fedele
def logcpm(M):
    M = sp.csr_matrix(M, dtype=np.float64)
    s = np.asarray(M.sum(1)).ravel()
    s[s == 0] = 1
    M = sp.csr_matrix(sp.diags(1e4 / s) @ M)
    M.data = np.log1p(M.data)
    return M


class HVG:
    def fit(self, M, y=None):
        mean = np.asarray(M.mean(0)).ravel()
        var = np.asarray(M.multiply(M).mean(0)).ravel() - mean ** 2
        self.idx = np.sort(np.argsort(-var, kind="stable")[:2000])
        return self

    def transform(self, M):
        return M[:, self.idx]

    def get_params(self, deep=True):
        return {}

    def set_params(self, **k):
        return self


def m1_run(splits):
    strict, sk = [], []
    for i, (tr, te) in enumerate(splits):
        tr = cap_training(tr, g, 20_000, SEED + i)
        pipe = Pipeline([("lc", FunctionTransformer(logcpm, accept_sparse=True)), ("hvg", HVG()),
                         ("sc", StandardScaler(with_mean=False)),
                         ("lr", LogisticRegression(C=1.0, class_weight="balanced", max_iter=1000,
                                                   random_state=SEED))])
        pipe.fit(X[tr], y[tr])
        p = pipe.predict(X[te])
        strict.append(float(f1_score(y[te], p, average="macro", labels=np.unique(y[te]), zero_division=0)))
        sk.append(float(f1_score(y[te], p, average="macro", zero_division=0)))  # default sklearn
    return strict, sk


t0 = time.time()
ng = min(5, res["n_patients"])
sg = list(StratifiedGroupKFold(n_splits=ng, shuffle=True, random_state=SEED).split(X, y, g))
nmin = int(np.min(np.unique(y, return_counts=True)[1]))
rk = list(StratifiedKFold(n_splits=min(5, nmin), shuffle=True, random_state=SEED).split(X, y))
gs, gsk = m1_run(sg)
rs, rsk = m1_run(rk)
res["M1"] = {"grouped_presenti": gs, "grouped_sklearn_default": gsk, "random_presenti": rs,
             "random_sklearn_default": rsk,
             "grouped_mean_presenti": float(np.mean(gs)), "grouped_mean_sklearn_default": float(np.mean(gsk)),
             "random_mean_presenti": float(np.mean(rs)), "random_mean_sklearn_default": float(np.mean(rsk)),
             "gap_presenti": float(np.mean(rs) - np.mean(gs)), "gap_sklearn_default": float(np.mean(rsk) - np.mean(gsk)),
             "max_abs_diff_vs_tool_grouped": float(np.max(np.abs(np.array(gs) - np.array(res["tool"]["grouped"])))),
             "max_abs_diff_vs_tool_random": float(np.max(np.abs(np.array(rs) - np.array(res["tool"]["random"])))),
             "seconds": time.time() - t0}
print(name, "M1", res["M1"]["grouped_mean_presenti"], res["M1"]["grouped_mean_sklearn_default"],
      res["M1"]["gap_presenti"], flush=True)

# ---- M2: pratica comune con scanpy (preprocessing su tutte le cellule)
t0 = time.time()
b = ad.AnnData(X=X.astype(np.float32).copy(), obs=a.obs[[target, patient]].copy())
sc.pp.normalize_total(b, target_sum=1e4)
sc.pp.log1p(b)
sc.pp.highly_variable_genes(b, n_top_genes=2000, flavor="seurat")
b = b[:, b.var.highly_variable].copy()
sc.pp.scale(b, max_value=10)
sc.tl.pca(b, n_comps=50, random_state=SEED)
Z = b.obsm["X_pca"]


def m2_run(splits):
    out = []
    for i, (tr, te) in enumerate(splits):
        if len(y) > 70_000:
            tr = cap_training(tr, g, 20_000, SEED + i)
        lr = LogisticRegression(C=1.0, class_weight="balanced", max_iter=2000, random_state=SEED)
        lr.fit(Z[tr], y[tr])
        out.append(float(f1_score(y[te], lr.predict(Z[te]), average="macro", zero_division=0)))
    return out


m2g = m2_run(list(GroupKFold(n_splits=ng).split(Z, y, g)))
m2r = m2_run(list(KFold(n_splits=5, shuffle=True, random_state=SEED).split(Z)))
res["M2"] = {"grouped": m2g, "random": m2r, "grouped_mean": float(np.mean(m2g)),
             "random_mean": float(np.mean(m2r)), "gap": float(np.mean(m2r) - np.mean(m2g)),
             "seconds": time.time() - t0}
print(name, "M2", res["M2"]["grouped_mean"], res["M2"]["random_mean"], res["M2"]["gap"], flush=True)
import os  # noqa: E402
from threadpoolctl import threadpool_info  # noqa: E402

res["codice"] = codice()
res["thread_blas_ambiente"] = [(d["internal_api"], d["num_threads"]) for d in threadpool_info()]
res["OPENBLAS_NUM_THREADS"] = os.environ.get("OPENBLAS_NUM_THREADS")
json.dump(res, open(out, "w"), indent=1)
