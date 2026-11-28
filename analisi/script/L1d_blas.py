"""L1d: il limite a 1 thread solo per BLAS (user_api="blas", lasciando OpenMP libero) riproduce il
risultato a 1 thread? Fold 0 per paziente di GSE144735, tol 1e-4 (default dello strumento)."""
import os as _os
_REPO = _os.environ.get("GA_REPO", str(__import__("pathlib").Path(__file__).resolve().parents[2]))
_EXT = _os.environ.get("GA_EXT", str(__import__("pathlib").Path(_REPO).parent / "dati_esterni"))
_PDAC = _os.environ.get("GA_PDAC", str(__import__("pathlib").Path(_REPO).parent / "pdac-ml"))
import json
import time

import anndata as ad
import numpy as np
import scipy.sparse as sp
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import StratifiedGroupKFold
from threadpoolctl import threadpool_info, threadpool_limits

from core.leakage_audit import N_HVG_DEFAULT, _pipeline, cap_training, fold_macro_f1

a = ad.read_h5ad(f"{_EXT}/GSE144735/prova/studio.h5ad")
y = a.obs["Cell_subtype"].astype(str).values
g = a.obs["Patient"].astype(str).values
X = sp.csr_matrix(a.X)
classes = np.array(sorted(np.unique(y)))
tr, te = list(StratifiedGroupKFold(n_splits=5, shuffle=True, random_state=0).split(X, y, g))[0]
tr = cap_training(tr, g, 20_000, 0)
t0 = time.time()
with threadpool_limits(limits=1, user_api="blas"):
    info = [(d["internal_api"], d["num_threads"]) for d in threadpool_info()]
    pipe = _pipeline(LogisticRegression(C=1.0, class_weight="balanced", max_iter=1000, random_state=0),
                     False, N_HVG_DEFAULT, 50, 0)
    pipe.fit(X[tr], y[tr])
    f, _ = fold_macro_f1(y[te], pipe.predict(X[te]), classes)
clf = pipe.named_steps["clf"]
print(json.dumps({"limite": "blas=1", "pool": info, "f1": float(f), "n_iter": int(clf.n_iter_.max()),
                  "coef_sum": float(np.abs(clf.coef_).sum()), "secondi": time.time() - t0}))
