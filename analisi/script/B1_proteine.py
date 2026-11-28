"""B1: confronto delle cellule segnalate dal Modulo B con le proteine CD4 e CD8 (CITE-seq).

NON importa nulla da core/: legge i file prodotti dalla CLI (flag per cellula), l'h5ad di input, i
file VDJ del manifest e gli ADT del sangue. Regole dai criteri congelati
(criteri/B1_GSE253723_riferimento_proteico.md):
- chiamata proteica per pool e anticorpo: CLR fra le cellule del pool (log1p(x) − media di log1p),
  GaussianMixture a 2 componenti (seme 0), positiva se la probabilità a posteriori della componente
  con media più alta > 0,5; identità della cellula CD4+CD8− → CD4T, CD8+CD4− → CD8T, altrimenti ambigua;
- identità proteica del clone nel sangue: almeno 3 cellule del clone con chiamata proteica, frazioni
  di positive a CD4 e a CD8, margine ≥ 0,20;
- clone = CDR3 nucleotidica TRB; contig scelto per cellula: più UMI, poi più reads, poi CDR3 minore
  in ordine alfabetico (METODI §4, «Scelta del contig»).
Esiti P1, P1b, P2 e descrittivi in risultati/B1/proteine.json.
"""
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact
from sklearn.mixture import GaussianMixture

B = Path("dati/GSE253723/build")
R = Path("risultati/B1")


def protein_calls(adt: pd.DataFrame) -> pd.DataFrame:
    out = []
    for lib, g in adt.groupby("library"):
        g = g.copy()
        for ab in ("ADT_CD4", "ADT_CD8"):
            v = np.log1p(g[ab].values.astype(float))
            clr = (v - v.mean()).reshape(-1, 1)
            gm = GaussianMixture(n_components=2, random_state=0).fit(clr)
            hi = int(np.argmax(gm.means_.ravel()))
            g[ab + "_pos"] = gm.predict_proba(clr)[:, hi] > 0.5
            g[ab + "_soglia_clr"] = float(np.min(clr[g[ab + "_pos"].values])) if g[ab + "_pos"].any() else np.nan
        out.append(g)
    a = pd.concat(out)
    a["prot_identity"] = np.select([a.ADT_CD4_pos & ~a.ADT_CD8_pos, a.ADT_CD8_pos & ~a.ADT_CD4_pos],
                                   ["CD4T", "CD8T"], default="ambigua")
    return a


def clones() -> pd.DataFrame:
    man = pd.read_csv(B / "manifest.csv")
    rows = []
    for r in man.itertuples():
        c = pd.read_csv(B / r.path)
        c = c[(c["chain"] == "TRB") & c["cdr3_nt"].notna() & (c["cdr3_nt"].astype(str) != "None")]
        c = c.sort_values(["umis", "reads", "cdr3_nt"], ascending=[False, False, True], kind="mergesort")
        c = c.drop_duplicates("barcode")
        rows.append(pd.DataFrame({"patient": r.patient, "compartment": r.compartment, "library": r.library,
                                  "barcode": c["barcode"].values, "clone": c["cdr3_nt"].values}))
    return pd.concat(rows, ignore_index=True)


def clone_identity(df, pos_cols, labels, min_cells=3, margin=0.20):
    res = {}
    for key, g in df.groupby(["patient", "clone"]):
        if len(g) < min_cells:
            continue
        fr = sorted(((g[c].mean(), lab) for c, lab in zip(pos_cols, labels)), reverse=True)
        if fr[0][0] - fr[1][0] >= margin - 1e-9:
            res[key] = fr[0][1]
    return res


def main():
    a = ad.read_h5ad(B / "B1.h5ad", backed="r")
    obs = a.obs[["patient", "compartment", "label", "barcode", "library"]].astype(str).copy()
    obs["cell"] = a.obs_names
    cl = clones()
    obs = obs.merge(cl, on=["patient", "compartment", "library", "barcode"], how="left")
    adt = protein_calls(pd.read_csv(B / "adt_blood.csv"))
    thr = adt.groupby("library")[["ADT_CD4_soglia_clr", "ADT_CD8_soglia_clr"]].first().round(3).to_dict()
    blood = obs[obs.compartment == "Blood"].merge(
        adt[["cell", "ADT_CD4_pos", "ADT_CD8_pos", "prot_identity"]], on="cell", how="left")
    assert blood["prot_identity"].notna().all()
    out = {"soglie_clr_per_pool": thr,
           "sangue_T_identita_proteica": blood["prot_identity"].value_counts().to_dict(),
           "sangue_accordo_etichetta_proteina_per_cellula": float(
               (blood.loc[blood.prot_identity != "ambigua", "label"] ==
                blood.loc[blood.prot_identity != "ambigua", "prot_identity"]).mean())}
    bt = blood[blood["clone"].notna()]
    prot_id = clone_identity(bt, ["ADT_CD4_pos", "ADT_CD8_pos"], ["CD4T", "CD8T"])
    out["cloni_con_identita_proteica"] = len(prot_id)

    # ---- P1: riferimento = sangue, giudicato = colon
    f1 = pd.read_csv(R / "P1" / "B1_audit_flags.csv")
    f1.columns = ["cell"] + list(f1.columns[1:])
    p1 = obs.merge(f1, on="cell")
    col = p1[(p1.compartment == "Colon") & p1["audit_label_vs_reference"].notna()].copy()
    col["flag"] = col["audit_label_vs_reference"].astype(str).str.lower() == "true"
    col["prot_clone"] = [prot_id.get((p, c)) for p, c in zip(col.patient, col.clone)]
    fl = col[col.flag]
    fl_ev = fl[fl.prot_clone.notna()]
    conf = (fl_ev.prot_clone == fl_ev.audit_reference_label)
    nf = col[~col.flag & col.prot_clone.notna()]
    out["P1"] = {"cellule_colon_giudicate": int(len(col)), "segnalate": int(len(fl)),
                 "segnalate_con_identita_proteica_del_clone": int(len(fl_ev)),
                 "segnalate_confermate_dalla_proteina": int(conf.sum()),
                 "frazione_confermata": float(conf.mean()) if len(fl_ev) else None,
                 "cloni_segnalati_valutabili": int(fl_ev.groupby(["patient", "clone"]).ngroups),
                 "cloni_segnalati_confermati": int(fl_ev[conf].groupby(["patient", "clone"]).ngroups),
                 "pazienti_segnalate_valutabili": int(fl_ev.patient.nunique()),
                 "non_segnalate_con_identita_proteica": int(len(nf)),
                 "non_segnalate_etichetta_uguale_proteina_del_clone": float((nf.label == nf.prot_clone).mean()) if len(nf) else None,
                 "esito": None}
    if len(fl_ev) < 20:
        out["P1"]["esito"] = "non valutabile (meno di 20 cellule segnalate con identità proteica del clone)"
    else:
        out["P1"]["esito"] = "superato" if conf.mean() >= 0.80 else "non superato"
    out["P1"]["dettaglio_segnalate"] = (fl_ev.groupby(["patient", "label", "audit_reference_label", "prot_clone"])
                                        .size().reset_index(name="n").to_dict("records"))

    # ---- P1b: accordo identità RNA (modulo) / proteina sui cloni
    ref_rna = (p1[(p1.compartment == "Blood") & p1.audit_reference_label.notna() & p1.clone.notna()]
               .drop_duplicates(["patient", "clone"]).set_index(["patient", "clone"])["audit_reference_label"])
    common = [k for k in ref_rna.index if k in prot_id]
    agree = [ref_rna[k] == prot_id[k] for k in common]
    out["P1b"] = {"cloni_con_identita_RNA": int(len(ref_rna)), "cloni_con_entrambe": len(common),
                  "accordo": float(np.mean(agree)) if common else None,
                  "tabella": pd.crosstab(pd.Series([ref_rna[k] for k in common], name="RNA"),
                                         pd.Series([prot_id[k] for k in common], name="proteina")).to_dict()
                  if common else {},
                  "esito": ("non valutabile (meno di 30 cloni)" if len(common) < 30 else
                            ("superato" if np.mean(agree) >= 0.90 else "non superato"))}

    # ---- P2: riferimento = colon, giudicato = sangue (proteina sulla cellula giudicata)
    f2 = pd.read_csv(R / "P2" / "B1_audit_flags.csv")
    f2.columns = ["cell"] + list(f2.columns[1:])
    p2 = blood.merge(f2, on="cell")
    j = p2[p2["audit_label_vs_reference"].notna()].copy()
    j["flag"] = j["audit_label_vs_reference"].astype(str).str.lower() == "true"
    ev = j[j.prot_identity != "ambigua"]
    fl2, nf2 = ev[ev.flag], ev[~ev.flag]
    c_fl = int((fl2.prot_identity != fl2.label).sum())
    c_nf = int((nf2.prot_identity != nf2.label).sum())
    out["P2"] = {"cellule_sangue_giudicate": int(len(j)), "segnalate": int(j.flag.sum()),
                 "segnalate_proteina_non_ambigua": int(len(fl2)),
                 "segnalate_proteina_contraddice_etichetta": c_fl,
                 "non_segnalate_proteina_non_ambigua": int(len(nf2)),
                 "non_segnalate_proteina_contraddice_etichetta": c_nf,
                 "segnalate_ambigue": int((j.flag & (j.prot_identity == "ambigua")).sum())}
    if len(fl2) < 20:
        out["P2"]["esito"] = "non valutabile (meno di 20 cellule segnalate con proteina non ambigua)"
    else:
        fr = c_fl / len(fl2)
        p = fisher_exact([[c_fl, len(fl2) - c_fl], [c_nf, len(nf2) - c_nf]], alternative="greater")[1]
        out["P2"].update({"frazione_segnalate": fr, "frazione_non_segnalate": c_nf / max(len(nf2), 1),
                          "fisher_p": float(p), "esito": "superato" if fr >= 0.5 and p < 0.05 else "non superato"})
    # descrittivi: segnalate di P1, proteine del clone nel sangue
    out["descrittivi"] = {"P1_segnalate_per_etichetta": fl["label"].value_counts().to_dict(),
                          "P1_segnalate_senza_clone_proteico": int(fl.prot_clone.isna().sum())}
    (R / "proteine.json").write_text(json.dumps(out, indent=1, ensure_ascii=False, default=str))
    print(json.dumps(out, indent=1, ensure_ascii=False, default=str))


if __name__ == "__main__":
    main()
