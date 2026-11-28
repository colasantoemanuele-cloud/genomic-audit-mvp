"""C1: studio di calibrazione su dati sintetici (criteri/C1_calibrazione.md).

Uso: python C1_calibrazione.py A|B|C [n_jobs]   → risultati/C1/<modulo>.csv (una riga per replica)
     python C1_calibrazione.py grafici          → risultati/C1/*.png e sintesi.json
     python C1_calibrazione.py C1b_deriva n_jobs            → risultati/C1/C1b_deriva.csv
     python C1_calibrazione.py C1b_conferma n_jobs M seme0  → risultati/C1/C1b_conferma_M_seme0.csv
"""
import json
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from joblib import Parallel, delayed

OUT = Path("risultati/C1")
PATIENTS = [3, 5, 8, 12, 20]
CELLS = [50, 200]


def run_a(n, cells, eff, seed):
    from core.leakage_audit import run_leakage_audit
    from core.synthetic import make_leakage_dataset
    a = make_leakage_dataset(n_patients=n, cells_per_patient=cells, fingerprint_strength=eff, seed=seed)
    # con pochi pazienti può capitare una sola classe: replica non valutabile
    if a.obs["label"].nunique() < 2 or (a.obs.groupby("label", observed=True)["patient_id"].nunique() < 2).any():
        return {"mod": "A", "n": n, "cells": cells, "eff": eff, "seed": seed, "ok": False}
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = run_leakage_audit(a, "label", "patient_id", seed=0, benchmark=False, n_jobs=1)
    return {"mod": "A", "n": n, "cells": cells, "eff": eff, "seed": seed, "ok": True, "gap": r.gap,
            "flag": bool(r.gap > 0.05), "grouped": r.grouped.mean, "random": r.random.mean}


def run_b(n, cells, eff, seed):
    from core.synthetic import make_tcr_validation_dataset
    from core.tcr_validation import run_tcr_validation
    rng = (3, 10) if cells == 50 else (3, 30)
    a, contigs = make_tcr_validation_dataset(n_patients=n, cells_per_clone_range=rng, injected_excess=eff,
                                             seed=seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = run_tcr_validation(a, contigs, patient_col="patient_id", compartment_col="tissue",
                               celltype_col="celltype", barcode_col="barcode",
                               marker_map={"CD4T": ["CD4"], "CD8T": ["CD8A", "CD8B"]}, reference_compartment="PBMC")
    d = r.discordance
    e = d.equal_weights
    cl = r.conventions["clone"].by_compartment.get("Tumor")
    return {"mod": "B", "n": n, "cells": cells, "eff": eff, "seed": seed, "ok": bool(d.sufficient),
            "excess": d.mean_excess, "flag": bool(d.sufficient and d.ci_low > 0),
            "flag_equal": bool(e is not None and e.sufficient and e.ci_low > 0),
            "clone_rate": cl.mean if cl else np.nan}


def run_c(n, cells, mode, eff, seed, closure):
    from core.leakage_audit import N_HVG_DEFAULT
    from core.pathway_audit import (_gate, _logo_scores, _lr_pipe, _nl_pipe)
    from core.synthetic import make_interaction_dataset
    import scipy.sparse as sp
    from sklearn.model_selection import LeaveOneGroupOut
    if n < 8:
        return {"mod": "C", "n": n, "cells": cells, "mode": mode, "eff": eff, "seed": seed, "ok": False}
    a = make_interaction_dataset(n_patients=n, cells_per_patient=cells, n_genes=200, effect=eff, mode=mode, seed=seed)
    X = sp.csr_matrix(a.X)
    y = a.obs["label"].astype(str).values
    g = a.obs["patient_id"].astype(str).values
    classes = np.array(sorted(set(y)))
    folds = list(LeaveOneGroupOut().split(X, y, g))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lr, ab, nc = _logo_scores(lambda: _lr_pipe(0, N_HVG_DEFAULT), X, y, g, folds, classes, 20_000, 0, None, "")
        nl, _, _ = _logo_scores(lambda: _nl_pipe(0, N_HVG_DEFAULT, 1), X, y, g, folds, classes, 20_000, 0, None, "")
        gate = _gate(lr, nl, [str(i) for i in range(n)], 0.03, ab, nc)
        out = {"mod": "C", "n": n, "cells": cells, "mode": mode, "eff": eff, "seed": seed, "ok": True,
               "delta": gate.delta, "flag": gate.is_open, "lr": float(np.mean(lr)), "nl": float(np.mean(nl))}
        if closure and gate.is_open:
            gi = {gname: i for i, gname in enumerate(a.var_names)}
            pairs = ((gi["GENE_A"], gi["GENE_B"]),)
            li, _, _ = _logo_scores(lambda: _lr_pipe(0, N_HVG_DEFAULT, pairs), X, y, g, folds, classes, 20_000, 0,
                                    None, "")
            out["closure_true_pair"] = float((np.mean(li) - np.mean(lr)) / (np.mean(nl) - np.mean(lr)))
    return out


def grid(mod):
    jobs = []
    if mod == "A":
        for n in PATIENTS:
            for c in CELLS:
                for e in (0.0, 1.0, 2.5):
                    jobs += [delayed(run_a)(n, c, e, s) for s in range(20)]
    elif mod == "B":
        for n in PATIENTS:
            for c in CELLS:
                for e in (0.0, 0.10, 0.35):
                    jobs += [delayed(run_b)(n, c, e, s) for s in range(50)]
    else:
        for n in PATIENTS:
            for c in CELLS:
                for mode, e in (("xor", 0.0), ("xor", 1.0), ("xor", 2.0), ("additive", 1.0), ("additive", 2.0)):
                    jobs += [delayed(run_c)(n, c, mode, e, s, mode == "xor" and s < 3) for s in range(10)]
    return jobs


def grafici():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    summ = {}
    fig, axes = plt.subplots(1, 3, figsize=(15, 4.2))
    for ax, mod, effcol in zip(axes, "ABC", ("eff", "eff", "eff")):
        f = OUT / f"{mod}.csv"
        if not f.exists():
            continue
        d = pd.read_csv(f)
        d = d[d.ok]
        keys = ["n", "cells", effcol] + (["mode"] if mod == "C" else [])
        t = d.groupby(keys)["flag"].agg(["mean", "size"]).reset_index()
        summ[mod] = t.to_dict("records")
        for (c, *rest), sub in t.groupby(["cells"] + ([effcol, "mode"] if mod == "C" else [effcol])):
            lab = f"{c} cell./paz., effetto {rest[0]}" + (f" {rest[1]}" if mod == "C" else "")
            ax.plot(sub["n"], sub["mean"], marker="o", ls="-" if c == 200 else "--", label=lab)
        ax.axhline(0.05 if mod != "C" else 0.10, color="grey", lw=0.8, ls=":")
        ax.set_title({"A": "Modulo A: divario > 0,05", "B": "Modulo B: eccesso > 0 (IC)",
                      "C": "Modulo C: porta aperta"}[mod])
        ax.set_xlabel("pazienti")
        ax.set_ylabel("frequenza di segnalazione")
        ax.set_ylim(-0.02, 1.02)
        ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(OUT / "calibrazione.png", dpi=150)
    (OUT / "sintesi.json").write_text(json.dumps(summ, indent=1, default=float))


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    mod = sys.argv[1]
    if mod == "grafici":
        grafici()
        sys.exit()
    if mod in ("C1b_deriva", "C1b_conferma"):
        # criteri/C1b_minimo_cellule_moduloC.md
        nj = int(sys.argv[2])
        if mod == "C1b_deriva":
            jobs = [delayed(run_c)(n, c, "xor", 0.0, s, False) for n in (8, 12, 20) for c in (100, 150)
                    for s in range(10)]
            name = "C1b_deriva"
        else:
            m, base = int(sys.argv[3]), int(sys.argv[4])
            jobs = [delayed(run_c)(n, m, "xor", 0.0, s, False) for n in (8, 12, 20) for s in range(base, base + 50)]
            jobs += [delayed(run_c)(n, m, "xor", 2.0, s, False) for n in (8, 12, 20) for s in range(base, base + 10)]
            name = f"C1b_conferma_{m}_{base}"
        t0 = time.time()
        pd.DataFrame(Parallel(n_jobs=nj, verbose=5)(jobs)).to_csv(OUT / f"{name}.csv", index=False)
        print(name, "secondi", time.time() - t0)
        sys.exit()
    nj = int(sys.argv[2]) if len(sys.argv) > 2 else 10
    t0 = time.time()
    res = Parallel(n_jobs=nj, verbose=5)(grid(mod))
    pd.DataFrame(res).to_csv(OUT / f"{mod}.csv", index=False)
    print(mod, "secondi", time.time() - t0)
