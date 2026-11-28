"""C2b: Modulo B sui dataset con TCR aggiunti a C2 (criteri/C2b_dataset_TCR_GEO.md, c2/MAPPA_ETICHETTE_TCR.md).

Uso: python C2b_tcr.py build_cxg | build_gse139555 | build_gse176021
Ogni build scrive dati/<id>/build/<id>.h5ad (conteggi grezzi, cellule T mappate a CD4T/CD8T, le altre
escluse e contate) e, per i dataset GEO, il manifest VDJ; poi si esegue `audit-sc tcr` (vedi riproduci.sh).
"""
import os as _os
_REPO = _os.environ.get("GA_REPO", str(__import__("pathlib").Path(__file__).resolve().parents[2]))
_EXT = _os.environ.get("GA_EXT", str(__import__("pathlib").Path(_REPO).parent / "dati_esterni"))
_PDAC = _os.environ.get("GA_PDAC", str(__import__("pathlib").Path(_REPO).parent / "pdac-ml"))
import json
import re
import sys
import tarfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

RES = Path("risultati/C2b")


def write(a, did, info):
    out = Path(f"dati/{did}/build")
    out.mkdir(parents=True, exist_ok=True)
    a.write_h5ad(out / f"{did}.h5ad")
    (RES / did).mkdir(parents=True, exist_ok=True)
    (RES / did / "build.json").write_text(json.dumps(info, indent=1, default=str))
    print(json.dumps(info, indent=1, default=str)[:3000])


def build_cxg():
    did = "ca140407"
    src = "c2/h5ad/ca140407-efd4-48e3-a040-524b8a7752cc.h5ad"
    a = ad.read_h5ad(src)
    X = a.raw.X if a.raw is not None else a.X
    X = sp.csr_matrix(X)
    var = a.raw.var if a.raw is not None else a.var
    sym = var["feature_name"].astype(str).values if "feature_name" in var else var.index.astype(str).values
    m4 = {"CD4-positive, alpha-beta memory T cell", "naive thymus-derived CD4-positive, alpha-beta T cell",
          "CD4-positive, CD25-positive, alpha-beta regulatory T cell", "CD4-positive, alpha-beta T cell"}
    m8 = {"CD8-positive, alpha-beta T cell", "naive thymus-derived CD8-positive, alpha-beta T cell"}
    ct = a.obs["cell_type"].astype(str)
    lab = ct.map(lambda c: "CD4T" if c in m4 else ("CD8T" if c in m8 else None))
    keep = (lab.notna() & a.obs["clone_id"].notna()).values
    integer = bool(np.allclose(X.data[:2_000_000], np.round(X.data[:2_000_000])))
    obs = pd.DataFrame({"patient": a.obs["donor_id"].astype(str).values, "compartment": a.obs["tissue"].astype(str).values,
                        "label": lab.values, "clone": a.obs["clone_id"].astype(str).values,
                        "chain_VDJ": a.obs["IR_VDJ_1_locus"].astype(str).values}, index=a.obs_names)
    b = ad.AnnData(X=X[keep], obs=obs[keep], var=pd.DataFrame(index=pd.Index(sym).astype(str)))
    b.var_names_make_unique()
    info = {"fonte": src, "cellule_totali": int(a.n_obs), "cellule_tenute": int(keep.sum()), "conteggi_interi": integer,
            "escluse_per_etichetta": ct[lab.isna()].value_counts().to_dict(),
            "pazienti_per_compartimento": pd.crosstab(b.obs.patient, b.obs.compartment).to_dict(),
            "nota_clone": "clone_id di scirpy degli autori/curatori (definizione non documentata nell'h5ad)"}
    write(b, did, info)


def _read_10x_mtx(mtx, bc, genes):
    import scipy.io
    X = sp.csr_matrix(scipy.io.mmread(mtx).T)
    b = pd.read_csv(bc, header=None)[0].astype(str).values
    g = pd.read_csv(genes, header=None, sep="\t")
    sym = g[1].astype(str).values if g.shape[1] > 1 else g[0].astype(str).values
    return X, b, sym


def build_gse139555():
    did = "GSE139555"
    base = Path(f"dati/{did}")
    ex = base / "estratti"
    if not ex.exists():
        ex.mkdir()
        with tarfile.open(base / f"{did}_RAW.tar") as t:
            t.extractall(ex, filter="data")
    meta = pd.read_csv(f"{_EXT}/GSE139555/meta/GSE139555_tcell_metadata.txt.gz",
                       sep="\t", index_col=0)
    cd4 = {"4.1-Trm", "4.2-RPL32", "4.3-TCF7", "4.4-FOS", "4.5-IL6ST", "4.6a-Treg", "4.6b-Treg"}
    cd8 = {"8.1-Teff", "8.2-Tem", "8.3a-Trm", "8.3b-Trm", "8.3c-Trm", "8.4-Chrom", "8.6-KLRB1"}
    meta["label"] = meta["ident"].astype(str).map(lambda c: "CD4T" if c in cd4 else ("CD8T" if c in cd8 else None))
    parts, man, genes_ref = [], [], None
    for mtx in sorted(ex.glob("*.matrix.mtx.gz")):
        stem = mtx.name.replace(".matrix.mtx.gz", "")
        code = stem.split("-")[-1].upper()
        X, b, sym = _read_10x_mtx(mtx, ex / f"{stem}.barcodes.tsv.gz", ex / f"{stem}.genes.tsv.gz")
        if genes_ref is None:
            genes_ref = sym
        assert list(sym) == list(genes_ref), stem
        idx = [f"{code}_{x}" for x in b]
        m = meta.reindex(idx)
        keep = m["label"].notna().values
        if keep.sum() == 0:
            continue
        mm = m[keep]
        obs = pd.DataFrame({"patient": mm["patient"].astype(str).values, "compartment": mm["source"].astype(str).values,
                            "label": mm["label"].values, "barcode": np.array(b)[keep], "library": code,
                            "ident": mm["ident"].astype(str).values}, index=np.array(idx)[keep])
        parts.append(ad.AnnData(X=X[keep], obs=obs, var=pd.DataFrame(index=pd.Index(genes_ref).astype(str))))
        contig = ex / f"{stem}.filtered_contig_annotations.csv.gz"
        if contig.exists():
            man.append({"path": str(contig.resolve()), "patient": obs.patient.iloc[0],
                        "compartment": obs.compartment.iloc[0], "library": code})
    for p_ in parts:
        p_.var_names_make_unique()
    a = ad.concat(parts, join="inner")
    integer = bool(np.allclose(a.X.data[:2_000_000], np.round(a.X.data[:2_000_000])))
    out = base / "build"
    out.mkdir(exist_ok=True)
    pd.DataFrame(man).to_csv(out / "manifest.csv", index=False)
    info = {"cellule_metadati_T": int(len(meta)), "cellule_tenute": int(a.n_obs), "conteggi_interi": integer,
            "escluse_per_etichetta": meta.loc[meta.label.isna(), "ident"].astype(str).value_counts().to_dict(),
            "librerie_con_contig": len(man),
            "pazienti_per_compartimento": pd.crosstab(a.obs.patient, a.obs.compartment).to_dict()}
    write(a, did, info)


def _gz_layers(path):
    import gzip
    import io
    data = Path(path).read_bytes()
    while data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return io.BytesIO(data)


def build_gse176021():
    import scipy.io
    did = "GSE176021"
    base = Path(f"dati/{did}")
    ex = base / "estratti"
    if not ex.exists():
        ex.mkdir()
        with tarfile.open(base / f"{did}_RAW.tar") as t:
            t.extractall(ex, filter="data")
    ann = pd.read_csv(base / "CD3_annotations.csv.gz")
    cd4 = {"CD4-Th(1)", "CD4-Th(2)", "CD4-Th(3)", "CD4-Tfh(1)", "CD4-Tfh(2)", "CD4-Treg"}
    cd8 = {"CD8-Effector(1)", "CD8-Effector(2)", "CD8-Effector(3)", "CD8-TRM(1)", "CD8-TRM(2)", "CD8-MHCII"}
    ann["label"] = ann.CellType.astype(str).map(lambda c: "CD4T" if c in cd4 else ("CD8T" if c in cd8 else None))
    ann = ann.set_index("barcode")
    parts, man, skipped, genes_ref = [], [], {}, None
    vdj_dir = base / "build" / "vdj"
    vdj_dir.mkdir(parents=True, exist_ok=True)
    for f in sorted(ex.glob("GSM*.tar.gz")):
        # file VDJ: «.vdj.tar.gz»; in GEO tre campioni hanno il suffisso scritto male («.vdt», «.tdj»):
        # NY016-025_tumor_3, MD043-003_tumor_1, MD043-003_tumor_3 (stesso GSM del file d'espressione)
        if re.search(r"\.(vdj|vdt|tdj)\.tar\.gz$", f.name):
            continue
        stem = re.sub(r"^GSM\d+_", "", f.name.replace(".tar.gz", ""))  # es. MD01-024_tumor_1
        pat, comp, rep = re.match(r"^(.+?)_([A-Za-z0-9.]+)_(\d+)$", stem).groups()
        if comp not in ("tumor", "normal"):
            skipped[stem] = "fuori dal confronto dichiarato normale→tumore (LN, mettumor, Flu*, MANA*, M*, W*)"
            continue
        vdj = next((f.with_name(f.name.replace(".tar.gz", f".{x}.tar.gz")) for x in ("vdj", "vdt", "tdj")
                    if f.with_name(f.name.replace(".tar.gz", f".{x}.tar.gz")).exists()),
                   f.with_name(f.name.replace(".tar.gz", ".vdj.tar.gz")))
        if not vdj.exists():
            skipped[stem] = "senza file VDJ"
            continue
        with tarfile.open(fileobj=_gz_layers(f)) as t:
            mem = {Path(m.name).name: m for m in t.getmembers() if not Path(m.name).name.startswith("._")}
            X = sp.csr_matrix(scipy.io.mmread(_gz_layers_bytes(t.extractfile(mem["matrix.mtx.gz"]).read())).T)
            b = pd.read_csv(t.extractfile(mem["barcodes.tsv.gz"]), header=None, compression="gzip")[0].astype(str).values
            g = pd.read_csv(t.extractfile(mem["features.tsv.gz"]), header=None, sep="\t", compression="gzip")
        if g.shape[1] > 2:
            gex = (g[2].astype(str) == "Gene Expression").values
        else:
            gex = np.ones(len(g), bool)
        sym = g[1].astype(str).values[gex]
        X = X[:, gex].astype(np.float32)
        if genes_ref is None:
            genes_ref = sym
        assert list(sym) == list(genes_ref), stem
        lib = f"{pat}:{comp}-{rep}"
        idx = [f"{lib}_{x}" for x in b]
        m = ann.reindex(idx)
        keep = m["label"].notna().values
        if keep.sum() == 0:
            skipped[stem] = "nessuna cellula annotata CD4/CD8"
            continue
        obs = pd.DataFrame({"patient": pat, "compartment": comp, "label": m["label"].values[keep],
                            "barcode": np.array(b)[keep], "library": lib,
                            "celltype_autori": m["CellType"].values[keep]}, index=np.array(idx)[keep])
        parts.append(ad.AnnData(X=X[keep], obs=obs, var=pd.DataFrame(index=pd.Index(genes_ref).astype(str))))
        with tarfile.open(fileobj=_gz_layers(vdj)) as t:
            mem = [m for m in t.getmembers() if Path(m.name).name == "filtered_contig_annotations.csv"]
            out_c = vdj_dir / f"{stem}_filtered_contig_annotations.csv"
            out_c.write_bytes(t.extractfile(mem[0]).read())
        man.append({"path": str(out_c.resolve()), "patient": pat, "compartment": comp, "library": lib})
    for p_ in parts:
        p_.var_names_make_unique()
    a = ad.concat(parts, join="inner")
    integer = bool(np.allclose(a.X.data[:2_000_000], np.round(a.X.data[:2_000_000])))
    pd.DataFrame(man).to_csv(base / "build" / "manifest.csv", index=False)
    info = {"cellule_annotate": int(len(ann)), "cellule_tenute": int(a.n_obs), "conteggi_interi": integer,
            "escluse_per_etichetta": ann.loc[ann.label.isna(), "CellType"].astype(str).value_counts().to_dict(),
            "campioni_saltati": skipped, "librerie": len(man),
            "pazienti_per_compartimento": pd.crosstab(a.obs.patient, a.obs.compartment).to_dict()}
    write(a, did, info)


def _gz_layers_bytes(data):
    import gzip
    import io
    while data[:2] == b"\x1f\x8b":
        data = gzip.decompress(data)
    return io.BytesIO(data)


if __name__ == "__main__":
    RES.mkdir(parents=True, exist_ok=True)
    {"build_cxg": build_cxg, "build_gse139555": build_gse139555, "build_gse176021": build_gse176021}[sys.argv[1]]()
