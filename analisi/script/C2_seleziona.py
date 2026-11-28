"""C2: applica i criteri I1-I7 al catalogo CELLxGENE e sceglie 20 collezioni con seme 0
(stesso codice eseguito il 2026-11-16; criteri/C2_dataset_pubblici.md). Scrive c2/catalogo_valutato.csv,
c2/eleggibili_per_collezione.csv, c2/selezionati.csv, c2/esclusi_tumorali.csv, c2/urls.txt."""
import json

import numpy as np
import pandas as pd

d = json.load(open("c2/cxg_datasets.json"))
KW = ("carcinoma", "cancer", "melanoma", "adenocarcinoma", "glioblastoma", "glioma", "neoplasm", "tumor", "lymphoma",
      "leukemia", "myeloma", "sarcoma", "blastoma", "mesothelioma")
rows = []
for x in d:
    org = [o["label"] for o in x.get("organism") or []]
    dis = [o["label"] for o in x.get("disease") or []]
    assays = [o["label"] for o in x.get("assay") or []]
    h5 = [a for a in x.get("assets") or [] if a.get("filetype") == "H5AD"]
    r = {"collection_id": x["collection_id"], "dataset_id": x["dataset_id"], "title": x["title"],
         "collection": x.get("collection_name"), "cells": int(x["cell_count"] or 0),
         "primary": int(x.get("primary_cell_count") or 0), "donors": len(x.get("donor_id") or []),
         "disease": "; ".join(dis), "assay": "; ".join(assays), "size": h5[0]["filesize"] if h5 else None,
         "url": h5[0]["url"] if h5 else None, "spatial": bool(x.get("spatial")), "doi": x.get("collection_doi")}
    reasons = []
    if org != ["Homo sapiens"]:
        reasons.append("I1 organismo")
    if r["spatial"] or any("Visium" in a or "Slide" in a for a in assays):
        reasons.append("I1 spaziale")
    if not any(any(k in s.lower() for k in KW) for s in dis):
        reasons.append("I2 nessuna neoplasia")
    if r["donors"] < 5:
        reasons.append("I3 <5 donatori")
    if not assays or not all(a.startswith("10x") for a in assays):
        reasons.append("I4 saggio non 10x")
    if not (10000 <= r["cells"] <= 300000) or r["size"] is None or r["size"] > 4e9:
        reasons.append("I5 dimensione")
    if r["cells"] and r["primary"] / r["cells"] < 0.9:
        reasons.append("I6 non primari")
    r["motivi"] = "; ".join(reasons)
    rows.append(r)
df = pd.DataFrame(rows)
df.to_csv("c2/catalogo_valutato.csv", index=False)
el = df[df.motivi == ""]
best = el.sort_values(["donors", "cells"], ascending=False).drop_duplicates("collection_id")
best = best.sort_values("collection_id").reset_index(drop=True)
idx = np.sort(np.random.default_rng(0).choice(len(best), size=min(20, len(best)), replace=False))
best["scelto"] = best.index.isin(idx)
best.to_csv("c2/eleggibili_per_collezione.csv", index=False)
sel = best.iloc[idx]
sel.to_csv("c2/selezionati.csv", index=False)
df[~df.motivi.str.contains("I1|I2") & (df.motivi != "")][["collection", "title", "donors", "cells", "assay", "motivi"]] \
    .to_csv("c2/esclusi_tumorali.csv", index=False)
open("c2/urls.txt", "w").write("\n".join(f"{r.url} {r.dataset_id}" for r in sel.itertuples()))
print(len(el), "eleggibili;", len(best), "collezioni;", len(sel), "scelti")
