"""L1: convergenza di lbfgs nel Modulo A (criteri/L1_convergenza_lbfgs.md).
Uso: python L1_lbfgs.py <h5ad> <target> <patient> <nome> <n_jobs>  → risultati/L1/<nome>.json"""
import json
import sys
import time
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp
from joblib import Parallel, delayed
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score
from sklearn.model_selection import StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import FunctionTransformer, StandardScaler

from core.leakage_audit import (N_HVG_DEFAULT, _pipeline, cap_training, fold_macro_f1)

h5ad, target, patient, name, nj = sys.argv[1:6]
SEED = 0
a = ad.read_h5ad(h5ad)
a = a[a.obs[target].notna() & a.obs[patient].notna()].copy()
y = a.obs[target].astype(str).values
g = a.obs[patient].astype(str).values
X = sp.csr_matrix(a.X)
classes = np.array(sorted(np.unique(y)))
ng = min(5, len(set(g)))
nmin = int(np.min(np.unique(y, return_counts=True)[1]))
splits = {"per_paziente": list(StratifiedGroupKFold(n_splits=ng, shuffle=True, random_state=SEED).split(X, y, g)),
          "casuale": list(StratifiedKFold(n_splits=min(5, nmin), shuffle=True, random_state=SEED).split(X, y))}


def logcpm(M):  # M1, come in A_moduloA_confronto.py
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


def lr(mi):
    return LogisticRegression(C=1.0, class_weight="balanced", max_iter=mi, random_state=SEED)


def job(kind, scheme, i, mi):
    tr, te = splits[scheme][i]
    tr = cap_training(tr, g, 20_000, SEED + i)
    if kind == "tool":
        pipe = _pipeline(lr(mi), False, N_HVG_DEFAULT, 50, SEED)
    else:
        pipe = Pipeline([("lc", FunctionTransformer(logcpm, accept_sparse=True)), ("hvg", HVG()),
                         ("sc", StandardScaler(with_mean=False)), ("clf", lr(mi))])
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        pipe.fit(X[tr], y[tr])
    p = pipe.predict(X[te])
    f_tool, _ = fold_macro_f1(y[te], p, classes)
    n_it = int(np.max(pipe.named_steps["clf"].n_iter_))
    return {"kind": kind, "scheme": scheme, "fold": i, "max_iter": mi, "n_iter": n_it, "converged": n_it < mi,
            "f1": float(f_tool), "f1_check": float(f1_score(y[te], p, average="macro", labels=np.unique(y[te]),
                                                              zero_division=0)),
            "seconds": time.time() - t0}


jobs = [(k, s, i, mi) for s in splits for i in range(len(splits[s]))
        for k, mi in (("tool", 1000), ("tool", 10000), ("M1", 10000))]
t0 = time.time()
rows = Parallel(n_jobs=int(nj), verbose=5)(delayed(job)(*j) for j in jobs)
# determinismo: lo strumento con 1000 iterazioni nello stesso processo (serie) per il fold 0 di ogni schema
serial = [job("tool", s, 0, 1000) for s in splits]
out = {"dataset": name, "h5ad": h5ad, "n_cells": int(len(y)), "n_classes": int(len(classes)), "seed": SEED,
       "righe": rows, "serie_fold0": serial, "secondi": time.time() - t0}
Path("risultati/L1").mkdir(parents=True, exist_ok=True)
Path(f"risultati/L1/{name}.json").write_text(json.dumps(out, indent=1))
print(name, "secondi", out["secondi"])
