"""Fase A, Modulo B: lo strumento contro scirpy + un controllo semplice per clone.

Per un dataset (h5ad con conteggi grezzi + manifest VDJ):
1. strumento: run_tcr_validation (default, mappa {CD4T:[CD4], CD8T:[CD8A,CD8B]}, riferimento PBMC);
   unità per clone ricostruite con le funzioni di core (stessa catena di chiamate dello strumento).
2. scirpy (read_10x_vdj, ir_dist identity su nt, define_clonotypes) con due definizioni:
   «scirpy_default» (receptor_arms='all', dual_ir='any') e «scirpy_trb» (receptor_arms='VDJ',
   dual_ir='primary_only', la più vicina allo strumento).
3. controllo semplice per clone sui cloni scirpy_default: identità del clone = CD8 se la frazione di
   cellule con CD8A o CD8B > 0 supera quella con CD4 > 0, CD4 se è minore, nessuna se pari; calcolata
   su TUTTE le cellule del clone (tutti i compartimenti) con almeno 3 cellule; un'unità
   clone-compartimento (non PBMC, almeno 3 cellule) è segnalata se l'etichetta di maggioranza
   (pareggi esclusi) è diversa dall'identità. Variante «semplice_solo_sangue»: identità dal solo
   PBMC, stessa soglia, senza margine.
Confronto: numero di cloni, ARI fra le definizioni di clone, unità segnalate, accordo a livello di
cellula giudicata (percentuale e kappa di Cohen) fra strumento e controlli.

Uso: python A_moduloB_scirpy.py <h5ad> <manifest> <patient_col> <compartment_col> <label_col>
         <barcode_col> <nome> <out.json>
"""
import json
import sys
import tempfile
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scirpy as ir
from sklearn.metrics import adjusted_rand_score, cohen_kappa_score

from core.io import read_vdj_manifest
from core.tcr_validation import (
    _KEY,
    build_clonotypes,
    clone_level_units,
    compute_marker_positivity,
    match_barcodes,
    parse_vdj_contigs,
    run_tcr_validation,
)

h5ad, manifest, pcol, ccol, lcol, bcol, name, out = sys.argv[1:9]
MM = {"CD4T": ["CD4"], "CD8T": ["CD8A", "CD8B"]}
REF = "PBMC"
res = {"dataset": name, "scirpy": ir.__version__}

a = ad.read_h5ad(h5ad)
if name == "GSE278694":  # solo le etichette di linea T e NK, come nella tesi la mappa ha CD4T/CD8T
    pass
files = read_vdj_manifest(Path(manifest))
contigs = parse_vdj_contigs(files)

# ---- 1. strumento
t0 = time.time()
r = run_tcr_validation(a, contigs, patient_col=pcol, compartment_col=ccol, celltype_col=lcol,
                       barcode_col=bcol, marker_map=MM, reference_compartment=REF)
res["tool_seconds"] = time.time() - t0
res["tool_rates"] = {conv: {k: [v.mean, v.ci_low, v.ci_high, v.n_groups, v.n_obs]
                            for k, v in cr.by_compartment.items()} for conv, cr in r.conventions.items()}
res["tool_n_clones_total"] = r.n_clones_total
res["tool_n_cells_with_tcr"] = r.n_cells_with_tcr

obs = pd.DataFrame({"patient": a.obs[pcol].astype(str).values, "compartment": a.obs[ccol].astype(str).values,
                    "celltype": a.obs[lcol].astype(str).values, "barcode": a.obs[bcol].astype(str).values,
                    "library": ""})
obs["_row"] = np.arange(len(obs))
pos = compute_marker_positivity(a, MM).reset_index(drop=True)
obs = pd.concat([obs, pos], axis=1)
clones = build_clonotypes(contigs)
obs_m, clones_m, _ = match_barcodes(obs, clones)
cells = obs_m.merge(clones_m, on=_KEY, how="inner")
units = clone_level_units(cells, list(MM), REF)
res["tool_units"] = {"n": int(len(units)), "n_error": int((units["error"] == 1).sum()),
                     "n_tie": int(units["tie"].sum())}
# flag dell'unità per cellula giudicata (strumento)
u = units.rename(columns={"clone": "clone_id"})
tool_cells = cells.merge(u, on=["patient", "clone_id", "compartment"], how="inner")
tool_cells = tool_cells[tool_cells["celltype"].isin(list(MM)) | True]
tool_flag = tool_cells.set_index("_row")["error"]

# ---- 2. scirpy
t0 = time.time()
frames = []
for f in files:
    path, pat, comp = f[0], str(f[1]), str(f[2])
    df = pd.read_csv(path)
    df["barcode"] = pat + "|" + comp + "|" + df["barcode"].astype(str).str.replace(r"-\d+$", "", regex=True)
    df["contig_id"] = pat + "|" + comp + "|" + df["contig_id"].astype(str)
    frames.append(df)
with tempfile.TemporaryDirectory() as td:
    p = Path(td) / "all_filtered_contig_annotations.csv"
    pd.concat(frames).to_csv(p, index=False)
    tcr = ir.io.read_10x_vdj(p, filtered=True)
ir.pp.index_chains(tcr)
ir.tl.chain_qc(tcr)
res["scirpy_chain_pairing"] = tcr.obs["chain_pairing"].value_counts().to_dict()
ir.pp.ir_dist(tcr, metric="identity", sequence="nt")
ir.tl.define_clonotypes(tcr, receptor_arms="all", dual_ir="any", key_added="clone_scirpy_default")
ir.tl.define_clonotypes(tcr, receptor_arms="VDJ", dual_ir="primary_only", key_added="clone_scirpy_trb")
res["scirpy_seconds"] = time.time() - t0
key = pd.Series(tcr.obs_names, index=tcr.obs_names).str.split("|", expand=True)
sobs = pd.DataFrame({"patient": key[0].values, "compartment": key[1].values, "bc": key[2].values,
                     "s_default": tcr.obs["clone_scirpy_default"].astype(str).values,
                     "s_trb": tcr.obs["clone_scirpy_trb"].astype(str).values})
obs["bc"] = obs["barcode"].str.replace(r"-\d+$", "", regex=True)
sc_cells = obs.merge(sobs, on=["patient", "compartment", "bc"], how="inner")
sc_cells = sc_cells[sc_cells["s_default"] != "nan"]
res["scirpy_cells_matched"] = int(len(sc_cells))
# clone per paziente (scirpy li definisce sull'insieme: un clone condiviso fra pazienti va separato)
sc_cells["clone_default"] = sc_cells["patient"] + ":" + sc_cells["s_default"]
sc_cells["clone_trb"] = sc_cells["patient"] + ":" + sc_cells["s_trb"]
both = cells[["_row", "patient", "clone_id"]].merge(sc_cells[["_row", "clone_default", "clone_trb"]], on="_row")
tool_clone = both["patient"] + ":" + both["clone_id"]
res["clones"] = {"tool_trb_nt": int(tool_clone.nunique()), "scirpy_default": int(both["clone_default"].nunique()),
                 "scirpy_trb": int(both["clone_trb"].nunique()), "cells_in_both": int(len(both)),
                 "ARI_tool_vs_scirpy_default": float(adjusted_rand_score(tool_clone, both["clone_default"])),
                 "ARI_tool_vs_scirpy_trb": float(adjusted_rand_score(tool_clone, both["clone_trb"]))}

# ---- 3. controllo semplice per clone
pos8 = sc_cells["pos_CD8T"].astype(bool)
pos4 = sc_cells["pos_CD4T"].astype(bool)
sc_cells = sc_cells.assign(p8=pos8, p4=pos4)


def simple_units(df, clone_col, ref_only):
    src = df[df["compartment"] == REF] if ref_only else df
    ident = {}
    for c, g in src.groupby(clone_col):
        if len(g) < 3:
            continue
        f8, f4 = g["p8"].mean(), g["p4"].mean()
        if f8 > f4:
            ident[c] = "CD8T"
        elif f4 > f8:
            ident[c] = "CD4T"
    j = df[(df["compartment"] != REF) & df[clone_col].isin(ident)]
    rows, flag = [], {}
    for (c, comp), g in j.groupby([clone_col, "compartment"]):
        if len(g) < 3:
            continue
        vc = g["celltype"].value_counts()
        if len(vc) > 1 and vc.iloc[0] == vc.iloc[1]:
            e = np.nan
        else:
            e = float(vc.index[0] != ident[c])
        rows.append((c, comp, e))
        for rr in g["_row"]:
            flag[rr] = e
    return pd.DataFrame(rows, columns=["clone", "compartment", "error"]), pd.Series(flag)


out_cmp = {}
for nm, (cc, ro) in {"semplice_tutti": ("clone_default", False), "semplice_solo_sangue": ("clone_default", True),
                     "semplice_trb_tutti": ("clone_trb", False)}.items():
    su, sf = simple_units(sc_cells, cc, ro)
    common = tool_flag.dropna().index.intersection(sf.dropna().index)
    t, s = tool_flag.loc[common].astype(int), sf.loc[common].astype(int)
    out_cmp[nm] = {"units": int(len(su)), "units_error": int((su["error"] == 1).sum()),
                   "units_tie": int(su["error"].isna().sum()),
                   "rate_error_units": float(np.nanmean(su["error"])) if len(su) else None,
                   "cells_judged_simple": int(sf.notna().sum()), "cells_judged_tool": int(tool_flag.notna().sum()),
                   "cells_judged_both": int(len(common)),
                   "agreement": float((t == s).mean()) if len(common) else None,
                   "kappa": float(cohen_kappa_score(t, s)) if len(common) and t.nunique() + s.nunique() > 2 else None,
                   "flag_tool_only": int(((t == 1) & (s == 0)).sum()), "flag_simple_only": int(((t == 0) & (s == 1)).sum()),
                   "flag_both": int(((t == 1) & (s == 1)).sum())}
res["confronto_unita"] = out_cmp
print(json.dumps(res, indent=1, default=str))
json.dump(res, open(out, "w"), indent=1, default=str)
