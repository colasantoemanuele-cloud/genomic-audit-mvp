"""Matrice UMI -> h5ad sparso con le sole cellule T/mieloidi/epiteliali dei 10 pazienti (lettura riga per riga)."""
import gzip, resource, time
import anndata as ad, numpy as np, pandas as pd, scipy.sparse as sp
D="/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/GSE131907/"; OUT="/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi/GSE131907_pilota.h5ad"
PAZ=['P0006','P0008','P0009','P0018','P0019','P0020','P0028','P0030','P0031','P0034']
CT={"T lymphocytes":"T","Myeloid cells":"Mieloidi","Epithelial cells":"Epiteliali"}
a=pd.read_csv(D+"GSE131907_Lung_Cancer_cell_annotation.txt.gz",sep="\t").set_index("Index")
s=pd.read_csv("/home/nemo/UNIVERSITY/progetti/pomarico/genomic-audit-mvp/validation_esterna/results/GSE131907_samples.csv").set_index("title")
a["patient"]=a.Sample.map(s["patient id"]); a["tipo"]=a.Cell_type.map(CT)
a=a[a.patient.isin(PAZ)&a.Sample_Origin.isin(["tLung","nLung"])&a.tipo.notna()]
t0=time.time(); genes=[]; ptr=[0]; idx=[]; dat=[]
with gzip.open(D+"GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz","rt") as f:
    cells=np.array([c.strip('"') for c in f.readline().rstrip("\r\n").split("\t")[1:]])
    pos=np.flatnonzero(pd.Index(cells).isin(a.index)); assert len(pos)==len(a)
    for i,line in enumerate(f):
        g,rest=line.split("\t",1); v=np.fromstring(rest,dtype=np.int32,sep="\t")
        if v.size!=cells.size: raise SystemExit(f"riga {i}: {v.size} valori")
        w=v[pos]; nz=np.flatnonzero(w)
        genes.append(g.strip('"')); idx.append(nz.astype(np.int32)); dat.append(w[nz]); ptr.append(ptr[-1]+nz.size)
        if i%5000==0: print(i,f"{time.time()-t0:.0f}s nnz {ptr[-1]:,}",flush=True)
m=sp.csr_matrix((np.concatenate(dat),np.concatenate(idx),np.array(ptr)),shape=(len(genes),len(pos)))
del dat,idx
X=m.T.tocsr(); del m
obs=a.loc[cells[pos],["Sample","Sample_Origin","patient","tipo","Cell_subtype"]].copy()
obs["y"]=(obs.Sample_Origin=="tLung").astype(int)
obs=obs.fillna({"Cell_subtype":"NA"})
assert (X.data>0).all() and X.data.dtype.kind=="i"
A=ad.AnnData(X=X,obs=obs,var=pd.DataFrame(index=genes)); A.write_h5ad(OUT)
print(A.shape,"nnz",X.nnz,"tempo",round(time.time()-t0),"s RAM max GB",resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
print(obs.groupby(["tipo","y"],observed=True).size())
