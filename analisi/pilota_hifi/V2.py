"""Pilota v2: punteggio scanpy.tl.score_genes + 3 covariate tecniche (criteri: analisi/pilota_hifi_v2_criteri.md)."""
import sys; sys.path.insert(0,"/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi")
from pilota import *
import anndata as ad, scanpy as sc, traceback, warnings
from importlib.metadata import version
from scipy.stats import spearmanr
warnings.filterwarnings("ignore"); sc.settings.verbosity=0
TEC=["TEC_log_conteggi","TEC_log_geni","TEC_pct_mito"]; P="/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi/"
def tecniche(X,var):
    mt=np.asarray(pd.Index(var).str.startswith("MT-")); X=sp.csr_matrix(X); tot=np.asarray(X.sum(1)).ravel(); ng=np.diff(X.indptr)
    return pd.DataFrame({TEC[0]:np.log(tot),TEC[1]:np.log(ng),TEC[2]:100*np.asarray(X[:,mt].sum(1)).ravel()/tot})
def logn(X, genes):
    X=sp.csr_matrix(X,dtype=np.float64); tot=np.asarray(X.sum(1)).ravel(); L=sp.diags(1e4/tot)@X; L.data=np.log1p(L.data); L=L.tocsc()
    ok=np.diff(L.indptr)/L.shape[0]>=MIN_FRAC; return ad.AnnData(X=L[:,ok].tocsr(),var=pd.DataFrame(index=np.asarray(genes)[ok]))
def score(L, sets):
    out={}
    for k,v in sets.items():
        sc.tl.score_genes(L,list(L.var_names[v]),score_name="s",random_state=0,use_raw=False); out[k]=L.obs["s"].to_numpy().copy()
    return pd.DataFrame(out)
def mediana_abs(S,T,g):
    return pd.DataFrame({t:[np.median([abs(spearmanr(S[h][g==p],T[t][g==p])[0]) for p in np.unique(g)]) for h in S] for t in TEC[:2]},index=[h.replace("HALLMARK_","") for h in S])
def esegui(A, tipo, out, hall_test=None):
    t0=time.time(); sub=np.flatnonzero((A.obs.tipo==tipo).to_numpy()); sub=sub[sottocampiona(A.obs.iloc[sub])]
    obs=A.obs.iloc[sub]; y,g=obs.y.to_numpy(),obs.patient.astype(str).to_numpy(); Xs=A.X[sub]
    E=Espressione(Xs,A.var_names); L=logn(Xs,A.var_names); assert list(L.var_names)==list(E.genes)
    hall,corti=set_hallmark(E); T=tecniche(Xs,A.var_names); Sh=score(L,hall)
    w=within_share(pd.concat([Sh,T],axis=1),g); esc=[c for c,q in zip(list(Sh)+TEC,w) if q<MIN_WITHIN_SHARE]; assert not esc,esc
    cor=mediana_abs(Sh,T,g).join(mediana_abs(E.punteggi(hall),T,g),rsuffix="_vecchio")
    r=hifi(pd.concat([Sh,T],axis=1),y,g,"lpm",n_jobs=6); t1=time.time(); rnd=[]
    for d in range(1,N_DRAWS+1):
        s,_=set_casuali(E,hall,d); rr=hifi(pd.concat([score(L,s),T],axis=1),y,g,"lpm",n_jobs=6); q=valuta(rr,g,None); rnd.append(q[~q.variabile.isin(TEC)])
    rnd=pd.concat(rnd); soglie={k:float(np.percentile(rnd[rnd.punteggio==k].globale,95)) for k in "URS"}
    tab=valuta(r,g,soglie); tab["covariata_in_z"]=tab.z.fillna("").map(lambda z:any(t in z for t in TEC)); h=tab[~tab.variabile.isin(TEC)]
    info=dict(tipo=tipo,celle=len(sub),pazienti=len(set(g)),geni=len(E.genes),set_corti=corti,scanpy=version("scanpy"),soglie=soglie,
        N={k:int(h[h.punteggio==k].passa.sum()) for k in "URS"},casuali_passano={k:int((rnd[rnd.punteggio==k].pipe(lambda q:(q.globale>soglie[k])&q.c2&q.c3)).sum()) for k in "URS"},
        requisito={c:int((cor[c]<=0.2).sum()) for c in cor},n_set=len(cor),tempo_hifi=t1-t0,tempo=time.time()-t0,ram_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6)
    tab.to_csv(out+f"_{tipo}_valutazione.csv",index=False); cor.to_csv(out+f"_{tipo}_correlazioni.csv"); r.table.to_csv(out+f"_{tipo}_hifi.csv")
    pickle.dump(dict(r=r,y=y,g=g),open(out+f"_{tipo}.pkl","wb")); json.dump(info,open(out+f"_{tipo}_info.json","w"),indent=1,default=str)
    return info,tab,cor
if __name__=="__main__":
    A=ad.read_h5ad(P+"GSE131907_pilota.h5ad")
    for tipo in ("T","Mieloidi","Epiteliali"):
        try:
            info,tab,cor=esegui(A,tipo,P+"V2_GSE131907"); print("=====",json.dumps(info,default=str),flush=True)
            print(cor.round(2).to_string())
            p=tab[tab.passa & ~tab.variabile.isin(TEC)].sort_values(["punteggio","globale"],ascending=[True,False])
            print(p.assign(variabile=p.variabile.str[9:],z=p.z.fillna("").str.replace("HALLMARK_","")).drop(columns=["c1","c2","c3","passa","n_paz"]).round(4).to_string(index=False),flush=True)
        except Exception: print("FALLITO",tipo); traceback.print_exc()
