"""D0: infercnvpy per paziente sul sottocampione (criteri/D0_fattibilita_CNV.md). Ambiente pdac (infercnvpy 0.6.1)."""
import os as _os
_REPO = _os.environ.get("GA_REPO", str(__import__("pathlib").Path(__file__).resolve().parents[2]))
_EXT = _os.environ.get("GA_EXT", str(__import__("pathlib").Path(_REPO).parent / "dati_esterni"))
_PDAC = _os.environ.get("GA_PDAC", str(__import__("pathlib").Path(_REPO).parent / "pdac-ml"))
import json
import os
import time

os.environ.setdefault("OMP_NUM_THREADS", "1")
import anndata as ad
import infercnvpy as cnv
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import roc_auc_score

POS = f"{_PDAC}/data/interim/gene_positions_ensembl116.csv"
CHR = [str(i) for i in range(1, 23)]


def gene_table():
    g = pd.read_csv(POS).dropna()
    g = g[g.chromosome_name.astype(str).isin(CHR)]
    g = g.drop_duplicates("hgnc_symbol").set_index("hgnc_symbol")
    return pd.DataFrame({"chromosome": "chr" + g.chromosome_name.astype(str), "start": g.start_position.astype(int),
                         "end": g.end_position.astype(int)}, index=g.index)


def run_patient(a, genes):
    a = a[:, a.var_names.isin(genes.index)].copy()
    a.var = genes.loc[a.var_names]
    sc.pp.normalize_total(a, target_sum=1e4)
    sc.pp.log1p(a)
    cnv.tl.infercnv(a, reference_key="classe", reference_cat="riferimento", window_size=100, step=10,
                    dynamic_threshold=1.5, n_jobs=1, calculate_gene_values=False)
    X = a.obsm["X_cnv"]
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    return pd.Series(np.abs(X).mean(axis=1), index=a.obs_names)


def main():
    t0 = time.time()
    a = ad.read_h5ad("dati/D/D0_sub.h5ad")
    genes = gene_table()
    scores = []
    for p in sorted(a.obs.patient.unique()):
        s = run_patient(a[a.obs.patient == p], genes)
        scores.append(s)
        print(p, "fatto", round(time.time() - t0), "s", flush=True)
    a.obs["cnv_score"] = pd.concat(scores).reindex(a.obs_names).values
    o = a.obs
    o.to_csv("risultati/D/D0_punteggi.csv")
    mn = o[o.classe.isin(["maligna", "non_maligna"])]
    auc = roc_auc_score(mn.classe == "maligna", mn.cnv_score)
    rn = o[o.classe.isin(["riferimento", "non_maligna"])]
    auc_ref = roc_auc_score(rn.classe == "non_maligna", rn.cnv_score)
    med_nm = float(o.loc[o.classe == "non_maligna", "cnv_score"].median())
    per_p = o[o.classe == "maligna"].groupby("patient", observed=True).cnv_score.median().dropna()
    res = {"auc_maligne_vs_non_maligne": auc, "auc_non_maligne_vs_riferimento": auc_ref,
           "mediana_non_maligne": med_nm, "mediana_maligne_per_paziente": per_p.to_dict(),
           "pazienti_maligne_sopra": int((per_p > med_nm).sum()), "pazienti_maligne": int(len(per_p)),
           "mediane_per_classe": o.groupby("classe").cnv_score.median().to_dict(),
           "successo": bool(auc >= 0.80 and (per_p > med_nm).all()), "secondi": time.time() - t0,
           "infercnvpy": cnv.__version__, "celle": int(a.n_obs)}
    json.dump(res, open("risultati/D/D0.json", "w"), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
