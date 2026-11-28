"""C2: audit del disegno e Modulo A (rapido) su dataset pubblici (criteri/C2_dataset_pubblici.md).

Uso: python C2_run.py cxg <dataset_id>     → risultati/C2/<dataset_id>.json
     python C2_run.py locale <GSE>           → risultati/C2/<GSE>.json
     python C2_run.py tabella                → risultati/C2/tabella.csv, sintesi.json
Seme 0. Tempo e picco di memoria del processo nel JSON.
"""
import os as _os
_REPO = _os.environ.get("GA_REPO", str(__import__("pathlib").Path(__file__).resolve().parents[2]))
_EXT = _os.environ.get("GA_EXT", str(__import__("pathlib").Path(_REPO).parent / "dati_esterni"))
_PDAC = _os.environ.get("GA_PDAC", str(__import__("pathlib").Path(_REPO).parent / "pdac-ml"))
import json
import resource
import sys
import time
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

from core.design_audit import run_design_audit
from core.leakage_audit import run_leakage_audit

OUT = Path("risultati/C2")
H5 = Path("c2/h5ad")
REPO = Path(_REPO)
NEO = ("carcinoma", "cancer", "melanoma", "adenocarcinoma", "glioblastoma", "glioma", "neoplasm", "tumor", "lymphoma",
       "leukemia", "myeloma", "sarcoma", "blastoma", "mesothelioma")


from codice import FROZEN, codice  # noqa: E402,F401


def rss_mb():
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024


def counts_matrix(a):
    """Conteggi grezzi interi: X se intero, altrimenti raw.X (schema CELLxGENE)."""
    for name, M in (("X", a.X), ("raw.X", a.raw.X if a.raw is not None else None)):
        if M is None:
            continue
        M = sp.csr_matrix(M)
        d = M.data[:2_000_000]
        if d.size and np.allclose(d, np.round(d)) and (d >= 0).all():
            return M, name
    return None, None


def design(obs, patient, tissue, technical, outcomes, comparisons):
    cols = list(dict.fromkeys([patient] + ([tissue] if tissue else []) + list(technical.values()) + outcomes))
    sheet = obs[cols].astype(str).drop_duplicates().reset_index(drop=True)
    r = run_design_audit(sheet, patient_col=patient, tissue_col=tissue, technical_cols=technical,
                         outcome_cols=outcomes, comparisons=comparisons)
    comps = [{"confronto": f"{c.factor}: {c.level_a} vs {c.level_b}", "classe": c.classification,
              "unita": c.n_units, "disegno": c.design} for c in r.comparisons]
    facts = [f.kind for f in r.findings]
    return {"righe": len(sheet), "confronti": comps, "fatti": facts,
            "n_non_stimabili": sum(c["classe"] == "non stimabile" for c in comps), "n_confronti": len(comps)}


def module_a(a_counts, obs, target, patient):
    o = obs[[target, patient]].astype(str)
    keep = (o[target] != "nan") & (o[patient] != "nan")
    o = o[keep]
    pats = o.groupby(target)[patient].nunique()
    sizes = o[target].value_counts()
    ok = [c for c in pats.index if pats[c] >= 2 and sizes[c] >= 20]
    m = keep.values.copy()
    m[keep.values] = o[target].isin(ok).values
    b = ad.AnnData(X=a_counts[m], obs=obs.loc[m, [target, patient]].astype(str).copy())
    if b.obs[patient].nunique() < 5 or b.obs[target].nunique() < 2:
        return {"eseguito": False, "motivo": "meno di 5 donatori o di 2 classi dopo il filtro"}
    t0 = time.time()
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = run_leakage_audit(b, target, patient, seed=0, benchmark=False)
    return {"eseguito": True, "cellule": int(b.n_obs), "pazienti": int(b.obs[patient].nunique()),
            "classi": int(b.obs[target].nunique()), "grouped": r.grouped.mean, "random": r.random.mean,
            "gap": r.gap, "fold_classi_assenti": r.grouped.n_folds_with_absent_classes, "secondi": time.time() - t0}


MM = {"CD4T": ["CD4"], "CD8T": ["CD8A", "CD8B"]}


def module_b(c):
    """Modulo B con il codice congelato (opzioni di default, mappa CD4/CD8). Unità clone e cloni in errore
    per compartimento giudicato, tassi per cellula e per clone con IC, eccesso di discordanza."""
    from core.io import read_vdj_manifest
    from core.tcr_validation import parse_vdj_contigs, run_tcr_validation
    t0 = time.time()
    a = ad.read_h5ad(c["b_h5ad"])
    kw = dict(patient_col=c["b_patient"], compartment_col=c["b_comp"], celltype_col=c["b_label"],
              marker_map=MM, reference_compartment=c["b_ref"])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if "b_clone" in c:
            r = run_tcr_validation(a, None, barcode_col=None, clone_col=c["b_clone"], **kw)
        else:
            contigs = parse_vdj_contigs(read_vdj_manifest(Path(c["b_manifest"])))
            r = run_tcr_validation(a, contigs, barcode_col=c["b_barcode"], library_col=c.get("b_library"), **kw)
    u = r.clone_units
    per = {}
    for comp, sub in (u.groupby("compartment") if u is not None and len(u) else []):
        per[str(comp)] = {"unita": int(len(sub)), "in_errore": int((sub["error"] == 1).sum()),
                          "pareggi": int(sub["tie"].sum())}
    rates = {conv: {k: {"tasso": v.mean, "ic": [v.ci_low, v.ci_high], "pazienti": v.n_groups, "unita": v.n_obs}
                    for k, v in cr.by_compartment.items()} for conv, cr in r.conventions.items()}
    d = r.discordance
    e = d.equal_weights
    return {"riferimento": c["b_ref"], "clone": "obs:" + c["b_clone"] if "b_clone" in c else "VDJ (TRB nt)",
            "unita_clone": int(sum(v["unita"] for v in per.values())),
            "unita_in_errore": int(sum(v["in_errore"] for v in per.values())), "per_compartimento": per,
            "tassi": rates, "eccesso": {"stima": d.mean_excess, "ic": [d.ci_low, d.ci_high], "coppie": d.n_pairs,
                                        "pazienti": d.n_patients, "sufficiente": d.sufficient},
            "eccesso_pesi_uguali": ({"stima": e.mean, "ic": [e.ci_low, e.ci_high]} if e is not None else None),
            "secondi": time.time() - t0}


def auto_comparisons(obs, tissue_col, assay_col, susp_col, disease_col):
    comps = []
    dis = obs[disease_col].astype(str).value_counts()
    neo = [d for d in dis.index if any(k in d.lower() for k in NEO)]
    if "normal" in dis.index and neo:
        comps.append((disease_col, neo[0], "normal"))
    for col in (assay_col, tissue_col):
        vc = obs[col].astype(str).value_counts()
        if len(vc) >= 2:
            comps.append((col, vc.index[0], vc.index[1]))
    vs = set(obs[susp_col].astype(str))
    if {"cell", "nucleus"} <= vs:
        comps.append((susp_col, "cell", "nucleus"))
    return comps


def run_cxg(did):
    t0 = time.time()
    sel = pd.read_csv("c2/selezionati.csv").set_index("dataset_id").loc[did]
    out = {"dataset": did, "titolo": sel["title"], "collezione": sel["collection"], "doi": sel["doi"], "fonte": "CELLxGENE"}
    a = ad.read_h5ad(H5 / f"{did}.h5ad")
    out["cellule_file"] = int(a.n_obs)
    M, where = counts_matrix(a)
    if M is None:
        out["escluso"] = "conteggi non interi in X e in raw.X"
        return out
    out["conteggi_in"] = where
    obs = a.obs.copy()
    obs = obs[obs["donor_id"].astype(str) != "na"]
    lib = next((c for c in ("sample", "sample_id", "sample_uuid", "library_id") if c in obs.columns), None)
    technical = {"chemistry": "assay", "protocol": "suspension_type"}
    if lib:
        technical["library"] = lib
    comps = auto_comparisons(obs, "tissue", "assay", "suspension_type", "disease")
    try:
        out["disegno"] = design(obs, "donor_id", "tissue", technical, ["disease"], comps)
    except ValueError as e:
        out["disegno"] = {"errore": str(e)}
    mask = a.obs["donor_id"].astype(str) != "na"
    out["moduloA"] = module_a(M[mask.values], obs, "cell_type", "donor_id")
    if did in CXG_TCR:
        out["moduloB"] = module_b(CXG_TCR[did])
    out["secondi"] = time.time() - t0
    out["picco_rss_mb"] = rss_mb()
    return out


EXT = Path(_EXT)
PDAC = Path(_PDAC)
LOCAL = {
    "GSE131907": dict(h5ad="dati/GSE131907/GSE131907.h5ad", target="Cell_subtype", patient="patient",
                      sheet=REPO / "validation_esterna/results/GSE131907_samples.csv", d_patient="patient id",
                      d_tissue="tissue origin abbrevation", d_tech={"library": "gsm", "batch": "platform"},
                      d_out=["tumor stage"], d_comp=[("tissue origin abbrevation", "tLung", "nLung"),
                                                      ("tissue origin abbrevation", "mLN", "nLN"),
                                                      ("tissue origin abbrevation", "tLung", "mBrain"),
                                                      ("tumor stage", "I", "IV")]),
    "GSE132465": dict(h5ad="dati/GSE132465/GSE132465.h5ad", target="Cell_subtype", patient="patient",
                      sheet=REPO / "validation_esterna/results/GSE132465_samples.csv", d_patient="patient_id",
                      d_tissue="tissue type", d_tech={"library": "gsm", "batch": "platform"},
                      d_out=["tumor stage", "region"], d_comp=[("tissue type", "Colorectal cancer", "Normal mucosa"),
                                                               ("tumor stage", "2", "3")]),
    "GSE125449": dict(h5ad=str(REPO / "validation_esterna/data/GSE125449.h5ad"), target="Type", patient="patient",
                      sheet=REPO / "validation_esterna/results/GSE125449_samples.csv", d_patient="patient_from_title",
                      d_tissue=None, d_tech={"library": "gsm", "batch": "platform"}, d_out=["cancer type"],
                      d_comp=[("cancer type", "Hepatocellular carcinoma", "Intrahepatic cholangiocarcinoma"),
                              ("platform", "GPL18573", "GPL20301")]),
    "GSE144735": dict(h5ad=str(EXT / "GSE144735/prova/studio.h5ad"), target="Cell_subtype", patient="Patient",
                      d_patient="Patient", d_tissue="Class", d_tech={"library": "Sample"}, d_out=[],
                      d_comp=[("Class", "Tumor", "Normal"), ("Class", "Tumor", "Border")]),
    "GSE278694": dict(h5ad=str(PDAC / "data/interim/sc_raw.h5ad"), target="all_celltype",
                      patient="patients", sheet=REPO / "validation/results/gse278694_real_sheet.csv",
                      d_patient="patients", d_tissue="tissue", d_tech={"library": "library", "protocol": "protocol"},
                      d_out=[], d_comp=[("tissue", "Tumor", "Adjacent_normal"), ("protocol", "scRNA", "snRNA")],
                      b_h5ad=str(PDAC / "data/interim/sc_raw.h5ad"),
                      b_manifest=str(REPO / "validation/results/vdj_manifest_gse278694.csv"), b_patient="patients",
                      b_comp="tissue", b_label="all_celltype", b_barcode="barcode", b_ref="PBMC"),
    "GSE200996": dict(h5ad=str(EXT / "GSE200996/build/GSE200996_principale.h5ad"),
                      target="label", patient="patient", d_patient="patient",
                      d_tissue="compartment", d_tech={"library": "sample"}, d_out=[],
                      d_comp=[("compartment", "Tumor", "PBMC")],
                      b_h5ad=str(EXT / "GSE200996/build/GSE200996_principale.h5ad"),
                      b_manifest=str(EXT / "GSE200996/build/manifest_principale.csv"), b_patient="patient",
                      b_comp="compartment", b_label="label", b_barcode="barcode", b_ref="PBMC"),
    # dataset con TCR aggiunti (criteri/C2b_dataset_TCR_GEO.md); Modulo A sulle etichette fini degli autori
    "GSE253723": dict(h5ad="dati/GSE253723/build/B1.h5ad", target="label_fine", patient="patient",
                      d_patient="patient", d_tissue="compartment", d_tech={"library": "library"}, d_out=[],
                      d_comp=[("compartment", "Colon", "Blood")],
                      b_h5ad="dati/GSE253723/build/B1.h5ad", b_manifest="dati/GSE253723/build/manifest.csv",
                      b_patient="patient", b_comp="compartment", b_label="label", b_barcode="barcode",
                      b_library="library", b_ref="Blood"),
    "GSE139555": dict(h5ad="dati/GSE139555/build/GSE139555.h5ad", target="ident", patient="patient",
                      d_patient="patient", d_tissue="compartment", d_tech={"library": "library"}, d_out=[],
                      d_comp=[("compartment", "Tumor", "NAT"), ("compartment", "Tumor", "Blood")],
                      b_h5ad="dati/GSE139555/build/GSE139555.h5ad", b_manifest="dati/GSE139555/build/manifest.csv",
                      b_patient="patient", b_comp="compartment", b_label="label", b_barcode="barcode",
                      b_library="library", b_ref="NAT"),
    "GSE176021": dict(h5ad="dati/GSE176021/build/GSE176021.h5ad", target="celltype_autori", patient="patient",
                      d_patient="patient", d_tissue="compartment", d_tech={"library": "library"}, d_out=[],
                      d_comp=[("compartment", "tumor", "normal")],
                      b_h5ad="dati/GSE176021/build/GSE176021.h5ad", b_manifest="dati/GSE176021/build/manifest.csv",
                      b_patient="patient", b_comp="compartment", b_label="label", b_barcode="barcode",
                      b_library="library", b_ref="normal"),
}
CXG_TCR = {"ca140407-efd4-48e3-a040-524b8a7752cc": dict(
    b_h5ad="dati/ca140407/build/ca140407.h5ad", b_clone="clone", b_patient="patient", b_comp="compartment",
    b_label="label", b_ref="blood")}


def run_local(gse):
    t0 = time.time()
    c = LOCAL[gse]
    out = {"dataset": gse, "fonte": "GEO (locale)"}
    if "sheet" in c:
        obs_d = pd.read_csv(c["sheet"], dtype=str)
    else:
        src = c.get("obs_h5ad", c.get("h5ad"))
        obs_d = ad.read_h5ad(src, backed="r").obs.copy()
    out["disegno"] = design(obs_d, c["d_patient"], c["d_tissue"], c["d_tech"], c["d_out"], c["d_comp"])
    a = ad.read_h5ad(c["h5ad"])
    M = sp.csr_matrix(a.layers[c["layer"]] if "layer" in c else a.X)
    out["moduloA"] = module_a(M, a.obs, c["target"], c["patient"])
    del a, M
    if "b_h5ad" in c:
        out["moduloB"] = module_b(c)
    out["secondi"] = time.time() - t0
    out["picco_rss_mb"] = rss_mb()
    return out


def tabella():
    rows = []
    for f in sorted(OUT.glob("*.json")):
        if f.name in ("sintesi.json",):
            continue
        j = json.loads(f.read_text())
        d, a, b = j.get("disegno", {}), j.get("moduloA", {}), j.get("moduloB")
        rows.append({"dataset": j["dataset"], "fonte": j["fonte"], "titolo": j.get("titolo", ""),
                     "escluso": j.get("escluso", ""), "confronti": d.get("n_confronti"),
                     "non_stimabili": d.get("n_non_stimabili"), "fatti_strutturali": len(d.get("fatti", [])),
                     "A_pazienti": a.get("pazienti"), "A_classi": a.get("classi"), "A_per_paziente": a.get("grouped"),
                     "A_casuale": a.get("random"), "A_divario": a.get("gap"),
                     "B_unita": b["unita_clone"] if b else None, "B_cloni_incoerenti": b["unita_in_errore"] if b else None,
                     "B_riferimento": b.get("riferimento") if b else None,
                     "secondi": j.get("secondi"), "picco_rss_mb": j.get("picco_rss_mb"),
                     "hash_congelato": (j.get("codice") or {}).get("hash_congelato_A_B_disegno"),
                     "versione": (j.get("codice") or {}).get("genomic_audit"),
                     "codice_invariato": j.get("codice_invariato_durante_l_esecuzione")})
    t = pd.DataFrame(rows)
    t.to_csv(OUT / "tabella.csv", index=False)
    ok = t[t.escluso.fillna("") == ""]
    s = {"dataset": len(t), "analizzati": len(ok), "divario_mediano": float(ok.A_divario.median()),
         "divario_q1_q3": [float(ok.A_divario.quantile(.25)), float(ok.A_divario.quantile(.75))],
         "dataset_divario_oltre_005": int((ok.A_divario > 0.05).sum()), "dataset_con_A": int(ok.A_divario.notna().sum()),
         "confronti_totali": int(ok.confronti.sum()), "confronti_non_stimabili": int(ok.non_stimabili.sum()),
         "dataset_con_almeno_un_non_stimabile": int((ok.non_stimabili > 0).sum())}
    (OUT / "sintesi.json").write_text(json.dumps(s, indent=1))
    print(t.to_string())
    print(s)


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    kind = sys.argv[1]
    if kind == "tabella":
        tabella()
        sys.exit()
    key = sys.argv[2]
    cod = codice()
    res = run_cxg(key) if kind == "cxg" else run_local(key)
    fine = codice()
    res["codice"] = cod
    res["codice_invariato_durante_l_esecuzione"] = fine["hash_congelato_A_B_disegno"] == cod["hash_congelato_A_B_disegno"]
    (OUT / f"{key}.json").write_text(json.dumps(res, indent=1, ensure_ascii=False, default=str))
    print(json.dumps({k: v for k, v in res.items() if k != "disegno"}, indent=1, default=str))
