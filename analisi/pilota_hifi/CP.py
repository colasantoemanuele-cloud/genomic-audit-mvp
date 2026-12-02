"""Controllo positivo semi-sintetico (criteri: analisi/pilota_hifi_controllo_positivo.md).
Uso: CP.py prepara | CP.py corse <intensità> <parte> <n_parti>"""
import sys; sys.path.insert(0,"/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi")
import V3, V2
from V3 import *
from sklearn.metrics import roc_auc_score
D=P+"CP/"; SCEN=("sinergia","ridondanza","unico"); INT={"0.65":0.65,"0.75":0.75,"0.85":0.85}; NREP=10
def binarizza(ys,g):
    out=np.zeros(len(ys),int)
    for p in np.unique(g): i=g==p; out[i]=(ys[i]>np.median(ys[i])).astype(int)
    return out
def etichetta(Pz,beta,g,rng):
    u=rng.normal(size=len(np.unique(g))); gi=pd.factorize(g,sort=True)[0]
    return binarizza(beta*Pz+u[gi]+rng.normal(size=len(Pz)),g)
def auc(Pz,beta,g,seed,n=200):
    rng=np.random.default_rng(seed); return np.mean([roc_auc_score(etichetta(Pz,beta,g,rng),Pz) for _ in range(n)])
def prepara():
    A=ad.read_h5ad(P+"GSE131907_pilota.h5ad"); tipo="Mieloidi"
    sub=np.flatnonzero((A.obs.tipo==tipo).to_numpy()); sub=sub[sottocampiona(A.obs.iloc[sub])]; obs=A.obs.iloc[sub]
    g=obs.patient.astype(str).to_numpy(); Xs=A.X[sub]; E=Espressione(Xs,A.var_names); L=logn(Xs,A.var_names)
    hall,_=set_hallmark_v3(E); T=tecniche(Xs,A.var_names); Sh=score(L,hall)
    old=pickle.load(open(P+"V3_GSE131907_Mieloidi.pkl","rb")); assert list(old["r"].table.index)==list(Sh)+TEC and (old["g"]==g).all()
    rnd=[score(L,set_casuali_v3(E,hall,d)[0]) for d in range(1,N_DRAWS+1)]
    C=Sh.corr().to_numpy().copy(); n=C.shape[0]; names=list(Sh); np.fill_diagonal(C,np.nan); rng=np.random.default_rng(2026)
    coppie=[(i,j) for i in range(n) for j in range(i+1,n) if 0.3<=C[i,j]<=0.7]; a,b=coppie[rng.integers(len(coppie))]
    print("correlazioni fra Hallmark: max r",np.nanmax(C),"quantili |r|",np.nanquantile(np.abs(C),[.5,.9,.99]),"coppie r>=0.5",int((C>=0.5).sum()//2),flush=True)
    cc=[k for k in range(n) if k not in (a,b) and np.nanmax(C[k])>=0.5]; devC=None
    if cc: c=cc[rng.integers(len(cc))]
    else:
        alt=[k for k in range(n) if k not in (a,b)]; c=max(alt,key=lambda k:np.nanmax(C[k])); devC=f"nessun Hallmark (diverso da A, B) con r>=0,5; scelto il massimo r = {np.nanmax(C[c]):.3f}"
    dd=[k for k in range(n) if k not in (a,b,c) and np.nanmax(np.abs(C[k]))<0.2]; dev=None
    if dd: d=dd[rng.integers(len(dd))]
    else:
        alt=[k for k in range(n) if k not in (a,b,c)]; d=min(alt,key=lambda k:np.nanmax(np.abs(C[k]))); dev=f"nessun Hallmark con |r|<0,2 con tutti; scelto il minimo del max|r| = {np.nanmax(np.abs(C[d])):.3f}"
    scelta=dict(A=names[a],B=names[b],C=names[c],D=names[d],r_AB=C[a,b],coppie_ammissibili=len(coppie),candidati_C=len(cc),candidati_D=len(dd),
        C_max_r=float(np.nanmax(C[c])),C_partner=names[int(np.nanargmax(C[c]))],D_max_abs_r=float(np.nanmax(np.abs(C[d]))),deviazione_D=dev,deviazione_C=devC)
    z=lambda v:(v-v.mean())/v.std()
    Pz={"sinergia":z(Sh[names[a]]-Sh[names[b]]).to_numpy(),"ridondanza":z(Sh[names[c]]).to_numpy(),"unico":z(Sh[names[d]]).to_numpy()}
    beta={}
    for s in SCEN:
        for k,t in INT.items():
            lo,hi=0.0,10.0
            for _ in range(40):
                mid=(lo+hi)/2; a_=auc(Pz[s],mid,g,seed=[99,SCEN.index(s)])
                (lo,hi)=(mid,hi) if a_<t else (lo,mid)
                if hi-lo<1e-4: break
            beta[(s,k)]=(hi+lo)/2; print(s,k,"beta",round(beta[(s,k)],4),"AUC",round(auc(Pz[s],beta[(s,k)],g,seed=[98,SCEN.index(s)]),4),flush=True)
    pickle.dump(dict(Sh=Sh,T=T,rnd=rnd,g=g,Pz=Pz,beta=beta,scelta=scelta),open(D+"prep.pkl","wb")); print(json.dumps(scelta,indent=1,default=str))
def corsa(prep,s,k,rep):
    t0=time.time(); g=prep["g"]; rng=np.random.default_rng([2026,SCEN.index(s),list(INT).index(k),rep])
    y=etichetta(prep["Pz"][s],prep["beta"][(s,k)],g,rng); sc=prep["scelta"]; T=prep["T"]
    r=hifi(pd.concat([prep["Sh"],T],axis=1),y,g,"lpm",n_jobs=6); rnd=[]
    for R in prep["rnd"]:
        q=valuta(hifi(pd.concat([R,T],axis=1),y,g,"lpm",n_jobs=6),g,None); rnd.append(q[~q.variabile.isin(TEC)])
    rnd=pd.concat(rnd); soglie={x:float(np.percentile(rnd[rnd.punteggio==x].globale,95)) for x in "URS"}
    tab=valuta(r,g,soglie); h=tab[~tab.variabile.isin(TEC)]; ok=lambda v,x:bool(h[(h.variabile==v)&(h.punteggio==x)].passa.iloc[0])
    costruiti={"sinergia":[sc["A"],sc["B"]],"ridondanza":[sc["C"]],"unico":[sc["D"]]}[s]
    fp={x:int(h[(h.punteggio==x)&~h.variabile.isin(costruiti)].passa.sum()) for x in "URS"}
    zA,zB=r.table.loc[sc["A"],"z_max"],r.table.loc[sc["B"],"z_max"]
    res=dict(scenario=s,intensita=k,replica=rep,prevalenza=float(y.mean()),auc=float(roc_auc_score(y,prep["Pz"][s])),soglie=soglie,fp=fp,
        A_S=ok(sc["A"],"S"),B_S=ok(sc["B"],"S"),C_R=ok(sc["C"],"R"),D_U=ok(sc["D"],"U"),B_in_zmaxA=sc["B"] in zA,A_in_zmaxB=sc["A"] in zB,
        valori={v:{x:float(h[(h.variabile==v)&(h.punteggio==x)].globale.iloc[0]) for x in "URS"} for v in costruiti},secondi=time.time()-t0)
    tab.to_csv(D+f"tab_{s}_{k}_{rep}.csv",index=False); return res
if __name__=="__main__":
    if sys.argv[1]=="prepara": prepara()
    else:
        k,parte,nparti=sys.argv[2],int(sys.argv[3]),int(sys.argv[4]); prep=pickle.load(open(D+"prep.pkl","rb"))
        jobs=[(s,rep) for rep in range(NREP) for s in SCEN][parte::nparti]
        with open(D+f"ris_{k}_{parte}.jsonl","a") as f:
            for s,rep in jobs:
                try: f.write(json.dumps(corsa(prep,s,k,rep))+"\n"); f.flush()
                except Exception: traceback.print_exc()
