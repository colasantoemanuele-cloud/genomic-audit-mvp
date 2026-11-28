"""B1: conversione di GSE253723 negli input del Modulo B + verifica dell'eleggibilità (E1-E4).

Regole dichiarate (criteri/B1_GSE253723_riferimento_proteico.md, b1/MAPPA_ETICHETTE.md):
- matrice: layer 'counts' degli h5ad finali degli autori (GSE253721 sangue RNA+ADT, GSE253720
  biopsia RNA); solo le feature con assay == 'RNA' nell'h5ad per il modulo; ADT CD4 ('CD4.1') e
  CD8 ('CD8') del sangue salvati a parte (non dati al modulo).
- paziente: 'CoLabs_patient' degli autori (demultiplazione per SNP); compartimenti: Blood, Colon.
- etichetta: mappa della colonna '220414 JH FINE' → CD4T/CD8T; le altre cellule sono tolte.
- barcode: obs_names degli autori 'BARCODE-1_k' → barcode 'BARCODE-1'; libreria = pool
  (XAUT2-POOL-SCG9 ↔ file TCR XAUT2-POOL-SCT9: stesso numero di pool).
- TCR: all_contig_annotations di ogni pool filtrati a is_cell, high_confidence, productive
  (equivalente a filtered_contig_annotations, come dichiarato nei criteri); poi divisi per paziente
  con l'assegnazione barcode → paziente degli autori (barcode non assegnati: scartati, contati).
Output: dati/GSE253723/build/{B1.h5ad, adt_blood.csv, manifest.csv, vdj/*.csv}, risultati/B1/eleggibilita.json
"""
import json
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

D = Path("dati/GSE253723")
OUT = D / "build"
RES = Path("risultati/B1")
MAP = {"Blood": {"CD4T central memory": "CD4T", "CD4T effector": "CD4T", "CD4T naive": "CD4T", "CD4T reg": "CD4T",
                 "CD8T GZMB": "CD8T", "CD8T GZMK": "CD8T", "CD8T naive": "CD8T"},
       "Colon": {"CD4T NOS": "CD4T", "CD4T RM": "CD4T", "CD4T fh-like": "CD4T", "CD4T memory": "CD4T",
                 "CD4T naive": "CD4T", "CD4T reg": "CD4T", "CD8T GZMB": "CD8T", "CD8T GZMK": "CD8T",
                 "CD8T NOS": "CD8T", "CD8T RM": "CD8T", "CD8T naive": "CD8T"}}
FILES = {"Blood": D / "GSE253721_Blood_RNAADT_Final.h5ad", "Colon": D / "GSE253720_Biopsy_RNA_Final.h5ad"}


def pool_num(lib: str) -> str:
    return re.search(r"SC[GT](\d+)$", lib).group(1)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "vdj").mkdir(exist_ok=True)
    RES.mkdir(parents=True, exist_ok=True)
    info, parts, adt_rows = {}, [], []
    genes_common = None
    for comp, path in FILES.items():
        a = ad.read_h5ad(path)
        X = a.layers["counts"]
        X = sp.csr_matrix(X)
        integer = bool(np.allclose(X.data[:2_000_000], np.round(X.data[:2_000_000])))
        rna = (a.var["assay"] == "RNA").values
        lab = a.obs["220414 JH FINE"].astype(str).map(MAP[comp])
        keep = lab.notna().values
        info[comp] = {"cellule_totali": int(a.n_obs), "cellule_T_mappate": int(keep.sum()),
                      "conteggi_interi": integer, "escluse_per_etichetta":
                          a.obs.loc[~keep, "220414 JH FINE"].astype(str).value_counts().to_dict()}
        obs = pd.DataFrame({
            "patient": a.obs["CoLabs_patient"].astype(str).values,
            "compartment": comp,
            "label": lab.values,
            "barcode": [n.rsplit("_", 1)[0] for n in a.obs_names],
            "library": ["POOL" + pool_num(x) for x in a.obs["LIBRARY"].astype(str)],
            "label_fine": a.obs["220414 JH FINE"].astype(str).values,
            "disease": a.obs["disease"].astype(str).values,
        }, index=[f"{comp}_{n}" for n in a.obs_names])
        if comp == "Blood":
            vn = list(a.var_names)
            for ab in ("CD4.1", "CD8"):
                assert a.var.loc[ab, "assay"] == "ADT", ab
            adt = pd.DataFrame({"cell": obs.index, "ADT_CD4": X[:, vn.index("CD4.1")].toarray().ravel(),
                                "ADT_CD8": X[:, vn.index("CD8")].toarray().ravel(), "library": obs["library"].values,
                                "patient": obs["patient"].values, "barcode": obs["barcode"].values})
            adt_rows.append(adt)
        sub = ad.AnnData(X=X[:, rna][keep], obs=obs[keep], var=pd.DataFrame(index=a.var_names[rna]))
        parts.append(sub)
        genes_common = set(sub.var_names) if genes_common is None else genes_common & set(sub.var_names)
        # assegnazione barcode -> paziente per dividere i file TCR dei pool (tutte le cellule degli autori)
        info[comp]["assegnazione"] = obs[["patient", "barcode", "library"]]
    genes = sorted(genes_common)
    for g in ("CD4", "CD8A", "CD8B"):
        assert g in genes, g
    full = ad.concat([p[:, genes] for p in parts], join="inner")
    full.X = sp.csr_matrix(full.X).astype(np.int32)
    pd.concat(adt_rows).to_csv(OUT / "adt_blood.csv", index=False)

    # TCR per pool -> per paziente
    rows, tcr_info = [], {}
    for comp, tag in (("Blood", "SCT"), ("Colon", "SCT")):
        assign = info[comp].pop("assegnazione")
        for f in sorted((D / "estratti").glob(f"*{tag}*_all_contig_annotations.csv.gz")):
            pool = "POOL" + re.search(r"SCT(\d+)_", f.name).group(1)
            asg = assign[assign["library"] == pool]
            if asg.empty:
                continue
            c = pd.read_csv(f)
            n0 = len(c)
            for col in ("is_cell", "high_confidence", "productive"):
                c = c[c[col].astype(str).str.lower().isin(["true", "1"])]
            m = c.merge(asg.drop_duplicates("barcode"), on="barcode", how="left")
            tcr_info[f.name] = {"contig_totali": n0, "contig_filtrati": len(c),
                                "contig_senza_paziente": int(m["patient"].isna().sum())}
            for pat, g in m.dropna(subset=["patient"]).groupby("patient"):
                p = OUT / "vdj" / f"{pat}_{comp}_{pool}_filtered_contig_annotations.csv"
                g.drop(columns=["patient", "library"]).to_csv(p, index=False)
                rows.append({"path": f"vdj/{p.name}", "patient": pat, "compartment": comp, "library": pool})
    man = pd.DataFrame(rows)
    man.to_csv(OUT / "manifest.csv", index=False)

    # eleggibilità
    obs = full.obs
    tcr_cells = set()
    for r in man.itertuples():
        c = pd.read_csv(OUT / r.path)
        for b in c.loc[c["chain"] == "TRB", "barcode"].unique():
            tcr_cells.add((r.patient, r.compartment, r.library, b))
    key = list(zip(obs.patient, obs.compartment, obs.library, obs.barcode))
    obs["has_trb"] = [k in tcr_cells for k in key]
    full.obs["has_trb"] = obs["has_trb"].values
    match = obs.groupby("compartment")["has_trb"].mean().to_dict()
    per_pat = obs[obs.has_trb].groupby(["patient", "compartment"]).size().unstack(fill_value=0)
    both = per_pat[(per_pat.get("Blood", 0) > 0) & (per_pat.get("Colon", 0) > 0)].index.tolist()
    elig = {
        "E1_pazienti_con_T_e_TCR_in_entrambi": len(both), "E1_pazienti": both, "E1": len(both) >= 5,
        "E2_ADT": ["CD4.1", "CD8"], "E2": True,
        "E3_conteggi_interi": {k: v["conteggi_interi"] for k, v in info.items()},
        "E3": all(v["conteggi_interi"] for v in info.values()),
        "E4_frazione_T_con_TRB": match, "E4": all(v >= 0.5 for v in match.values()),
        "E4_per_libreria": {f"{k[0]}|{k[1]}": round(float(v), 3) for k, v in obs.groupby(["compartment", "library"])["has_trb"].mean().items()},
        "cellule_per_paziente_compartimento": per_pat.to_dict(),
        "info": info, "tcr": tcr_info, "n_cellule_h5ad": int(full.n_obs), "n_geni": int(full.n_vars),
    }
    full.write_h5ad(OUT / "B1.h5ad", compression="gzip")
    (RES / "eleggibilita.json").write_text(json.dumps(elig, indent=1, ensure_ascii=False, default=str))
    print(json.dumps({k: v for k, v in elig.items() if k.startswith("E")}, indent=1, default=str))


if __name__ == "__main__":
    main()
