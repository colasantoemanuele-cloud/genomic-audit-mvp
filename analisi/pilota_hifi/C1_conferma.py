import sys,traceback; sys.path.insert(0,"/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi")
from pilota import *
import anndata as ad, gzip, io, re, tarfile, glob
from scipy.io import mmread
D="/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/"; P=D+"pilota_hifi/"
def somma_dup(X,g):
    c,u=pd.factorize(np.asarray(g)); M=sp.csr_matrix((np.ones(len(c)),(np.arange(len(c)),c)),shape=(len(c),len(u))); return (sp.csr_matrix(X)@M).tocsr(),list(u)
def carica(fonti, obs):
    """fonti: campione -> funzione che dà (celle×geni sparsa, barcode, simboli). Tiene solo le celle di obs."""
    xs,ob,genes=[],[],None
    for s,ix in obs.groupby("sample",sort=True,observed=True).groups.items():
        if s not in fonti: print("CAMPIONE SENZA FILE",s,len(ix),flush=True); continue
        X,bc,gs=fonti[s](); X,gs=somma_dup(X,gs); pos=pd.Index(bc).get_indexer(obs.loc[ix,"bc"]); ok=pos>=0
        if not ok.all(): print("barcode assenti",s,int((~ok).sum()),"su",len(ok),flush=True)
        X=X[pos[ok]]
        if genes is None: genes=gs
        elif gs!=genes:
            p=pd.Index(gs).get_indexer(genes)
            if (p<0).any(): # unione per simbolo: solo geni comuni
                com=[g for g in genes if g in set(gs)]; q=pd.Index(genes).get_indexer(com); xs=[x[:,q] for x in xs]; genes=com; p=pd.Index(gs).get_indexer(genes); print("geni comuni",len(genes),flush=True)
            X=X[:,p]
        xs.append(X); ob.append(obs.loc[ix[ok]])
    return ad.AnnData(X=sp.vstack(xs).tocsr(),obs=pd.concat(ob),var=pd.DataFrame(index=genes))
def coorte139():
    m=pd.read_csv(D+"GSE139555/GSE139555_tcell_metadata.txt.gz",sep="\t",index_col=0); m=m[m.patient.str.startswith("Lung")&m.source.isin(["Tumor","NAT"])].copy()
    m["y"]=(m.source=="Tumor").astype(int); m["tipo"]="T"; m["bc"]=m.index.str.split("_",n=1).str[1]
    f={}
    for p in glob.glob(D+"GSE139555/*.matrix.mtx.gz"):
        s=re.search(r"-(l[tn]\d)\.matrix",p)[1].upper()
        def leggi(p=p):
            X=mmread(gzip.open(p)).T.tocsr(); b=p.replace("matrix.mtx","barcodes.tsv"); g=p.replace("matrix.mtx","genes.tsv")
            return X,[l.strip() for l in gzip.open(b,"rt")],[l.rstrip("\n").split("\t")[1] for l in gzip.open(g,"rt")]
        f[s]=leggi
    return m,f
def coorte176():
    m=pd.read_csv(D+"GSE176021/CD3_annotations.csv.gz",index_col=0); m=m[m.tessuto.isin(["tumor","normal"])&m.imid.notna()].copy()
    m["patient"]=m.imid; m["y"]=(m.tessuto=="tumor").astype(int); m["tipo"]="T"; m["bc"]=m.barcode.str.rsplit("_",n=1).str[1]; m["sample"]=m["sample"].astype(str)
    f={}
    for p in glob.glob(D+"GSE176021/GSM*.tar.gz"):
        a=re.match(r"GSM\d+_(.+?)_(tumor|normal)_(\d+)\.tar\.gz$",p.split("/")[-1]); s=f"{a[1]}:{a[2]}-{a[3]}"
        def leggi(p=p):
            out={}
            with tarfile.open(p) as t:
                for mem in t.getmembers():
                    k=mem.name.split("/")[-1]
                    if not mem.isfile() or k.startswith("._"): continue
                    b=t.extractfile(mem).read(); b=gzip.decompress(b) if k.endswith(".gz") else b
                    if k.startswith("matrix"): out["X"]=mmread(io.BytesIO(b)).T.tocsr()
                    elif k.startswith("barcodes"): out["b"]=b.decode().split()
                    elif k.startswith(("features","genes")): out["g"]=[l.split("\t")[1] for l in b.decode().splitlines()]
            return out["X"],out["b"],out["g"]
        f[s]=leggi
    return m,f
val=pd.read_csv(P+"GSE131907_T_valutazione.csv"); test=val[val.passa]
for nome,fn in (("GSE139555",coorte139),("GSE176021",coorte176)):
    try:
        t0=time.time(); m,f=fn(); ct=pd.crosstab(m.patient,m.y).reindex(columns=[0,1],fill_value=0); ok=ct.index[(ct>=20).all(axis=1)]
        print("=====",nome,"pazienti utilizzabili",len(ok),"\n",ct.to_string(),flush=True)
        if len(ok)<5: print(nome,"NON VALUTABILE"); continue
        m=m[m.patient.isin(ok)]; m=m.iloc[sottocampiona(m)]; A=carica(f,m); assert A.obs_names.is_unique and (A.X.data>0).all() and (A.X.data==np.round(A.X.data)).all()
        A.obs=A.obs[["sample","patient","y","tipo"]].astype({"patient":str,"sample":str}); A.write_h5ad(P+nome+"_pilota.h5ad")
        c2=pd.crosstab(A.obs.patient,A.obs.y); print("celle caricate",A.shape,"lettura",round(time.time()-t0),"s"); print(c2.to_string(),flush=True)
        if ((c2>=20).all(axis=1)).sum()<5 or not (c2>=20).all().all(): print("ATTENZIONE: pazienti sotto 20 dopo la lettura")
        i,tab=analizza(A,"T",P+nome); print(json.dumps({k:i[k] for k in i if k not in("meta","conte")},indent=1,default=str))
        print(tab.merge(test[["punteggio","variabile"]]).to_string(),flush=True)
    except Exception: print("FALLITO",nome); traceback.print_exc()
