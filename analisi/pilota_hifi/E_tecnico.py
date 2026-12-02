import sys; sys.path.insert(0,"/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi")
from pilota import *
import anndata as ad, traceback
from scipy.stats import spearmanr
P="/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi/"; TEC=["TEC_log_conteggi","TEC_log_geni","TEC_pct_mito"]
A=ad.read_h5ad(P+"GSE131907_pilota.h5ad"); mt=np.asarray(A.var_names.str.startswith("MT-")); print("geni MT-",mt.sum(),list(A.var_names[mt]))
def tecniche(X):
    X=sp.csr_matrix(X); tot=np.asarray(X.sum(1)).ravel(); ng=np.diff(X.indptr); m=np.asarray(X[:,mt].sum(1)).ravel()
    return pd.DataFrame({TEC[0]:np.log(tot),TEC[1]:np.log(ng),TEC[2]:100*m/tot})
for tipo in ("Mieloidi","Epiteliali"):
  try:
    t0=time.time(); sub=np.flatnonzero((A.obs.tipo==tipo).to_numpy()); sub=sub[sottocampiona(A.obs.iloc[sub])]
    obs=A.obs.iloc[sub]; y,g=obs.y.to_numpy(),obs.patient.astype(str).to_numpy(); E=Espressione(A.X[sub],A.var_names); hall,_=set_hallmark(E); T=tecniche(A.X[sub])
    old=pickle.load(open(P+f"GSE131907_{tipo}.pkl","rb")); Xh=E.punteggi(hall); assert np.allclose(Xh.to_numpy(),old["X"].to_numpy(),atol=1e-12) and (y==old["y"]).all() and (g==old["g"]).all()
    w=within_share(T,g); print(tipo,"quota entro paziente tecniche",dict(zip(TEC,np.round(w,3))),flush=True); assert (w>=MIN_WITHIN_SHARE).all()
    X=pd.concat([Xh,T],axis=1); r=hifi(X,y,g,"lpm",n_jobs=6)
    rnd=[]
    for d in range(1,N_DRAWS+1):
        s,_=set_casuali(E,hall,d); rr=hifi(pd.concat([E.punteggi(s),T],axis=1),y,g,"lpm",n_jobs=6); q=valuta(rr,g,None); rnd.append(q[~q.variabile.isin(TEC)])
    rnd=pd.concat(rnd); soglie={sc:float(np.percentile(rnd[rnd.punteggio==sc].globale,95)) for sc in "URS"}
    tab=valuta(r,g,soglie); tab["tecnica_in_z"]=tab.z.fillna("").map(lambda z:any(t in z for t in TEC))
    prima=pd.read_csv(P+f"GSE131907_{tipo}_valutazione.csv"); prima=prima[prima.passa][["punteggio","variabile","globale"]]
    m=prima.merge(tab[["punteggio","variabile","globale","passa","tecnica_in_z","n_pos","ic_inf","ic_sup","z"]],on=["punteggio","variabile"],suffixes=("_prima","_dopo"))
    m["resta"]=m.passa & ~m.tecnica_in_z
    print("=====",tipo,"soglie",soglie,"N nuovi (solo Hallmark)",{sc:int(tab[(tab.punteggio==sc)&~tab.variabile.isin(TEC)].passa.sum()) for sc in "URS"},"tempo",round(time.time()-t0),"s",flush=True)
    for sc in "RS":
        q=m[m.punteggio==sc]
        if len(q): print(sc,"del pilota",len(q),"restano",int(q.resta.sum()),"| non passano più",int((~q.passa).sum()),"| tecnica nei partner",int(q.tecnica_in_z.sum()))
    m.to_csv(P+f"E_{tipo}_confronto.csv",index=False); tab.to_csv(P+f"E_{tipo}_valutazione.csv",index=False); r.table.to_csv(P+f"E_{tipo}_hifi.csv")
    print(m.assign(variabile=m.variabile.str[9:],z=m.z.str.replace("HALLMARK_","")).drop(columns=["z"]).round(4).to_string(index=False))
    print("variabili tecniche:\n",tab[tab.variabile.isin(TEC)].drop(columns=["z"]).round(4).to_string(index=False))
    c=pd.DataFrame({t:[spearmanr(Xh[h],T[t])[0] for h in Xh] for t in TEC},index=[h[9:] for h in Xh])
    cp=pd.DataFrame({t:[np.median([spearmanr(Xh[h][g==p],T[t][g==p])[0] for p in np.unique(g)]) for h in Xh] for t in TEC},index=[h[9:] for h in Xh])
    cc=c.join(cp,rsuffix="_entro"); cc.to_csv(P+f"E_{tipo}_correlazioni.csv"); print("correlazioni (Spearman; _entro = mediana entro paziente)\n",cc.round(2).to_string())
  except Exception: print("FALLITO",tipo); traceback.print_exc()
