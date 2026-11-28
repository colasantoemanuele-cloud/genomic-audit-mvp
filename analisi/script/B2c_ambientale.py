"""B2c: sensibilità dell'arricchimento all'RNA ambientale (criteri/B2c_sensibilita_RNA_ambientale.md).
Legge risultati/B2/caso_GSE131907_forzata/<tipo>/result.pkl; scrive ambientale.json e
arricchimento_senza_ambientale.csv nella stessa cartella. Non riesegue alcun modello."""
import json
import pickle
import re
from pathlib import Path

from core.gene_sets import load_gene_sets
from core.pathway_audit import FDR_ALPHA, enrichment

BASE = Path("risultati/B2/caso_GSE131907_forzata")
NON_EPI = r"^(IGH|IGK|IGL)|^JCHAIN$|^MZB1$|^HBA|^HBB$|^HBD$|^HBM$|^MT-|^PPBP$|^PF4$"
EPI = r"^SFTP|^SCGB|^NAPSA$|^AGER$"


def main():
    gs = load_gene_sets(None)
    for d in sorted(p for p in BASE.iterdir() if p.is_dir()):
        r = pickle.loads((d / "result.pkl").read_bytes())
        e = r.explain
        pat = re.compile(NON_EPI if d.name == "Epithelial_cells" else NON_EPI + "|" + EPI)
        st = e.stable_genes
        amb = st[st.gene.map(lambda g: bool(pat.search(g)))]
        keep = [g for g in st.gene if not pat.search(g)]
        uni = [g for g in e.universe if not pat.search(g)]
        enr = enrichment(keep, uni, gs)
        enr.to_csv(d / "arricchimento_senza_ambientale.csv", index=False)
        before = set(e.enrichment.loc[e.enrichment.q < FDR_ALPHA, "gene_set"])
        after = set(enr.loc[enr.q < FDR_ALPHA, "gene_set"])
        out = {"tipo": d.name, "geni_stabili": len(st), "geni_ambientali": amb.gene.tolist(),
               "quota_importanza_ambientale": float(amb.mean_importance.sum() / st.mean_importance.sum()),
               "universo_ridotto": len(uni), "set_fdr05_prima": len(before), "set_fdr05_dopo": len(after),
               "restano": sorted(before & after), "spariscono": sorted(before - after), "nuovi": sorted(after - before),
               "primi_dopo": enr.loc[enr.q < FDR_ALPHA, ["collection", "gene_set", "q"]].head(15).to_dict("records")}
        (d / "ambientale.json").write_text(json.dumps(out, indent=1))
        print(d.name, len(st), len(amb), round(out["quota_importanza_ambientale"], 3), len(before), len(after))


if __name__ == "__main__":
    main()
