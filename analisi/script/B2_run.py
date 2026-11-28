"""B2: esecuzione del Modulo C secondo criteri/B2_moduloC_GSE131907.md (parametri = default del codice).

Uso:
  python B2_run.py controllo_GSE278694      # controllo positivo CD4/CD8/NK (forza la spiegazione)
  python B2_run.py controllo_GSE131907      # controllo positivo aggiuntivo (non previsto dai criteri)
  python B2_run.py caso_GSE131907           # tumore (tLung) contro normale (nLung), per tipo cellulare
Output in risultati/B2/<nome>/: result.pkl, sintesi.json, tabelle CSV, log su stdout.
Seme 0. Comando, versioni e tempi nel sintesi.json.
"""
import os as _os
_REPO = _os.environ.get("GA_REPO", str(__import__("pathlib").Path(__file__).resolve().parents[2]))
_EXT = _os.environ.get("GA_EXT", str(__import__("pathlib").Path(_REPO).parent / "dati_esterni"))
_PDAC = _os.environ.get("GA_PDAC", str(__import__("pathlib").Path(_REPO).parent / "pdac-ml"))
import json
import pickle
import platform
import resource
import sys
import time
from importlib.metadata import version
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from core.pathway_audit import run_pathway_audit

OUT = Path("risultati/B2")
MAP_131907 = {"Naive CD4+ T": "CD4", "CD4+ Th": "CD4", "Treg": "CD4", "Exhausted Tfh": "CD4",
              "Naive CD8+ T": "CD8", "Cytotoxic CD8+ T": "CD8", "Exhausted CD8+ T": "CD8", "CD8 low T": "CD8",
              "NK": "NK"}


def progress(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def save(name, r, extra):
    d = OUT / name
    d.mkdir(parents=True, exist_ok=True)
    pickle.dump(r, open(d / "result.pkl", "wb"))
    s = {"comando": " ".join(sys.argv), "seed": 0, "versioni": {p: version(p) for p in
         ["genomic-audit", "lightgbm", "shap", "scikit-learn", "numpy", "anndata"]},
         "python": platform.python_version(), "executed": r.executed, "reason": r.reason,
         "n_cells": r.n_cells, "n_patients": r.n_patients, "classes": r.classes,
         "elapsed_s": r.elapsed_seconds, "peak_rss_mb": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024,
         "narrative": r.narrative, **extra}
    if r.gate is not None:
        g = r.gate
        s["gate"] = {"delta": g.delta, "open": g.is_open, "lr_mean": float(np.mean(g.lr_scores)),
                     "nl_mean": float(np.mean(g.nl_scores)), "n_better": g.n_better, "n_worse": g.n_worse,
                     "n_ties": g.n_ties, "patients": g.patients, "lr": g.lr_scores, "nl": g.nl_scores,
                     "absent_folds": g.n_absent_folds, "not_converged": g.n_not_converged}
    if r.explain is not None:
        e = r.explain
        e.importance.to_csv(d / "importanza.csv")
        e.stable_genes.to_csv(d / "geni_stabili.csv", index=False)
        e.enrichment.to_csv(d / "arricchimento.csv", index=False)
        e.enrichment_pairs.to_csv(d / "arricchimento_coppie.csv", index=False)
        s["forced"] = e.forced
        s["n_stable"] = len(e.stable_genes)
        s["closure"] = {k: v for k, v in e.closure.items() if k != "lr_inter_scores"}
        s["seconds_importance"] = e.seconds_importance
        if e.interactions is not None:
            e.interactions.pairs.to_csv(d / "coppie.csv", index=False)
            s["interactions"] = {"seconds": e.interactions.seconds, "peak_rss_mb": e.interactions.peak_rss_mb,
                                 "n_cells": e.interactions.n_cells, "n_genes": len(e.interactions.genes),
                                 "train_f1": e.interactions.model_macro_f1_train,
                                 "pairs": e.interactions.pairs.to_dict("records")}
        sig = e.enrichment[e.enrichment.q < 0.05]
        s["n_sets_fdr05"] = int(len(sig))
        s["top_sets"] = sig.head(25)[["collection", "gene_set", "k", "K", "q"]].to_dict("records")
    (d / "sintesi.json").write_text(json.dumps(s, indent=1, ensure_ascii=False, default=float))
    return s


def control_gse278694():
    a = ad.read_h5ad(f"{_PDAC}/data/interim/sc_raw.h5ad")
    a = a[a.obs["all_celltype"].isin(["CD4T", "CD8T", "NK"])].copy()
    a.obs["classe"] = a.obs["all_celltype"].astype(str)
    r = run_pathway_audit(a, "classe", "patients", force_explain=True, seed=0, progress=progress)
    s = save("controllo_GSE278694", r, {"dataset": "GSE278694 (sc_raw.h5ad di pdac-ml), CD4T/CD8T/NK degli autori"})
    check(s, r)


def control_gse131907():
    a = ad.read_h5ad("dati/GSE131907/GSE131907.h5ad")
    a.obs["classe"] = a.obs["Cell_subtype"].astype(str).map(MAP_131907)
    a = a[a.obs["classe"].notna()].copy()
    t = pd.crosstab(a.obs["patient"], a.obs["classe"])
    keep = t.index[(t >= 20).all(axis=1)]
    a = a[a.obs["patient"].isin(keep)].copy()
    r = run_pathway_audit(a, "classe", "patient", force_explain=True, seed=0, progress=progress)
    s = save("controllo_GSE131907", r, {"dataset": "GSE131907, mappa b2/MAPPA_CD4_CD8_NK_GSE131907.md",
                                        "pazienti_con_20_per_classe": len(keep)})
    check(s, r)


KW = ("CYTOTOX", "KILLING", "NATURAL_KILLER", "GRANZYME", "PERFORIN")
GENES = {"GZMA", "GZMB", "GZMH", "GZMK", "PRF1", "NKG7", "GNLY", "CD8A", "CD8B", "CD4", "KLRD1", "KLRF1"}


def check(s, r):
    e = r.explain
    sig = e.enrichment[e.enrichment.q < 0.05]
    a = sig[sig.gene_set.str.upper().str.contains("|".join(KW))]
    b = GENES & set(e.stable_genes.gene)
    res = {"criterio_a_set_citotossici_fdr05": a[["collection", "gene_set", "q"]].to_dict("records"),
           "criterio_a": bool(len(a)), "criterio_b_geni": sorted(b), "criterio_b": len(b) >= 2,
           "successo": bool(len(a)) and len(b) >= 2}
    p = OUT / s.get("dataset", "x").split()[0]
    print(json.dumps(res, indent=1), flush=True)
    for d in OUT.iterdir():
        if (d / "sintesi.json").exists() and json.loads((d / "sintesi.json").read_text()).get("dataset") == s["dataset"]:
            (d / "criteri_controllo.json").write_text(json.dumps(res, indent=1))
    del p


def case_gse131907():
    a = ad.read_h5ad("dati/GSE131907/GSE131907.h5ad")
    a = a[a.obs["tissue"].isin(["tLung", "nLung"])].copy()
    rows = []
    for ct in sorted(a.obs["Cell_type"].astype(str).unique()):
        b = a[a.obs["Cell_type"].astype(str) == ct]
        t = pd.crosstab(b.obs["patient"], b.obs["tissue"])
        for c in ("tLung", "nLung"):
            if c not in t:
                t[c] = 0
        n_pat = int((t.max(axis=1) >= 20).sum())
        both_ok = int((t["tLung"] > 0).sum()) >= 3 and int((t["nLung"] > 0).sum()) >= 3
        elig = n_pat >= 8 and both_ok
        rows.append({"cell_type": ct, "n_cells": int(b.n_obs), "patients_ge20": n_pat,
                     "patients_tLung": int((t["tLung"] > 0).sum()), "patients_nLung": int((t["nLung"] > 0).sum()),
                     "eleggibile": elig})
        print(rows[-1], flush=True)
        if not elig:
            continue
        b = b.copy()
        keep = t.index[t.max(axis=1) >= 20]
        b = b[b.obs["patient"].isin(keep)].copy()
        b.obs["tessuto"] = b.obs["tissue"].astype(str)
        r = run_pathway_audit(b, "tessuto", "patient", seed=0, progress=progress)
        s = save(f"caso_GSE131907/{ct.replace(' ', '_')}", r, {"dataset": f"GSE131907 tLung vs nLung, {ct}"})
        rows[-1].update({k: s.get(k) for k in ("gate", "n_stable", "n_sets_fdr05", "closure")})
        (OUT / "caso_GSE131907").mkdir(parents=True, exist_ok=True)
        (OUT / "caso_GSE131907" / "tabella.json").write_text(json.dumps(rows, indent=1, default=float))
    (OUT / "caso_GSE131907").mkdir(parents=True, exist_ok=True)
    (OUT / "caso_GSE131907" / "tabella.json").write_text(json.dumps(rows, indent=1, default=float))


def case_gse131907_forced():
    """POST HOC (criteri/B2b_spiegazione_forzata_GSE131907.md): spiegazione forzata sui 3 tipi più numerosi."""
    a = ad.read_h5ad("dati/GSE131907/GSE131907.h5ad")
    a = a[a.obs["tissue"].isin(["tLung", "nLung"])].copy()
    for ct in ("T lymphocytes", "Myeloid cells", "Epithelial cells"):
        b = a[a.obs["Cell_type"].astype(str) == ct]
        t = pd.crosstab(b.obs["patient"], b.obs["tissue"])
        b = b[b.obs["patient"].isin(t.index[t.max(axis=1) >= 20])].copy()
        b.obs["tessuto"] = b.obs["tissue"].astype(str)
        print(ct, b.n_obs, b.obs["patient"].nunique(), flush=True)
        r = run_pathway_audit(b, "tessuto", "patient", seed=0, force_explain=True, progress=progress)
        save(f"caso_GSE131907_forzata/{ct.replace(' ', '_')}", r,
             {"dataset": f"GSE131907 tLung vs nLung, {ct} — POST HOC, spiegazione forzata"})


if __name__ == "__main__":
    {"controllo_GSE278694": control_gse278694, "controllo_GSE131907": control_gse131907,
     "caso_GSE131907": case_gse131907, "caso_GSE131907_forzata": case_gse131907_forced}[sys.argv[1]]()
