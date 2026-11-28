"""D0: sottocampione di GSE131907 per la prova di fattibilità CNV (criteri/D0_fattibilita_CNV.md)."""
import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

REF = ["T lymphocytes", "B lymphocytes", "NK cells", "Myeloid cells", "MAST cells", "Fibroblasts", "Endothelial cells"]
NORM = ["AT1", "AT2", "Ciliated", "Club"]
rng = np.random.default_rng(0)
a = ad.read_h5ad("dati/GSE131907/GSE131907.h5ad", backed="r")
o = a.obs.copy()
o["classe"] = np.where(o.Cell_subtype.astype(str) == "Malignant cells", "maligna",
                       np.where(o.Cell_subtype.astype(str).isin(NORM), "non_maligna",
                                np.where(o.Cell_type.astype(str).isin(REF), "riferimento", "altro")))
cnt = pd.crosstab(o.patient.astype(str), o.classe)
mal = cnt["maligna"].sort_values(ascending=False).head(6).index.tolist()
nor = cnt["non_maligna"].sort_values(ascending=False).head(6).index.tolist()
keep = []
for p in sorted(set(mal) | set(nor)):
    for cl in ("maligna", "non_maligna", "riferimento"):
        idx = np.flatnonzero((o.patient.astype(str) == p).values & (o.classe == cl).values)
        if len(idx):
            keep.extend(rng.choice(idx, size=min(300, len(idx)), replace=False))
keep = np.sort(np.array(keep))
sub = a[keep].to_memory()
sub.obs = sub.obs[["patient", "tissue", "Cell_type", "Cell_subtype"]].astype(str).assign(classe=o.classe.values[keep])
sub.X = sp.csr_matrix(sub.X)
sub.write_h5ad("dati/D/D0_sub.h5ad")
print(sub.shape); print(pd.crosstab(sub.obs.patient, sub.obs.classe))
