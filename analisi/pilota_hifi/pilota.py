"""Pilota Hi-Fi: funzioni comuni a GSE131907 e alle coorti di conferma (criteri + emendamento)."""
import sys; sys.path.insert(0,"/home/nemo/UNIVERSITY/progetti/pomarico/genomic-audit-mvp")
import json, math, pickle, resource, time
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import t as tdist
from core.gene_sets import load_gene_sets
from core.hifi import hifi, logistic_sensitivity, make_folds, within_share, MIN_WITHIN_SHARE, _Regression, _prepare
N_SUB,N_DRAWS,N_BINS,CLIP,MIN_FRAC,MIN_GENES=200,10,25,10.0,0.01,10

def sottocampiona(obs, n=N_SUB):
    keep=[]
    for _,ix in obs.reset_index(drop=True).groupby(["patient","y"],sort=True,observed=True).indices.items():
        ix=np.sort(ix); keep.append(ix if len(ix)<=n else np.sort(np.random.default_rng(0).choice(ix,n,replace=False)))
    return np.sort(np.concatenate(keep))

class Espressione:
    """log1p(conteggi a 10.000), z per gene tagliati a ±10, senza mai densificare: scarto dallo zero sparso."""
    def __init__(self, X, genes):
        X=sp.csr_matrix(X,dtype=np.float64); tot=np.asarray(X.sum(1)).ravel(); assert (tot>0).all()
        X=sp.diags(1e4/tot)@X; X.data=np.log1p(X.data); X=X.tocsc()
        n=X.shape[0]; frac=np.diff(X.indptr)/n; ok=np.flatnonzero(frac>=MIN_FRAC)
        X=X[:,ok]; self.genes=np.asarray(genes)[ok]
        self.mean=np.asarray(X.mean(0)).ravel(); sq=np.asarray(X.multiply(X).mean(0)).ravel(); sd=np.sqrt(sq-self.mean**2)
        assert (sd>0).all()
        self.z0=np.clip(-self.mean/sd,-CLIP,CLIP); D=X.copy(); col=np.repeat(np.arange(X.shape[1]),np.diff(X.indptr))
        D.data=np.clip((X.data-self.mean[col])/sd[col],-CLIP,CLIP)-self.z0[col]; self.D=D.tocsr()
    def punteggi(self, sets):
        """sets: dict nome -> array di indici di gene."""
        I=sp.csc_matrix((np.concatenate([np.full(len(v),1/len(v)) for v in sets.values()]),
            (np.concatenate(list(sets.values())),np.repeat(np.arange(len(sets)),[len(v) for v in sets.values()]))),shape=(len(self.genes),len(sets)))
        return pd.DataFrame((self.D@I).toarray()+self.z0@I,columns=list(sets))

def set_hallmark(E):
    pos={g:i for i,g in enumerate(E.genes)}; h=load_gene_sets()["Hallmark"]
    s={k:np.array(sorted(pos[g] for g in v if g in pos)) for k,v in sorted(h.items())}
    return {k:v for k,v in s.items() if len(v)>=MIN_GENES}, [k for k,v in s.items() if len(v)<MIN_GENES]

def set_casuali(E, hall, seed):
    rng=np.random.default_rng(seed); r=np.argsort(np.argsort(E.mean,kind="stable"),kind="stable"); b=r*N_BINS//len(r)
    inany=np.zeros(len(r),bool); inany[np.concatenate(list(hall.values()))]=True; out={}; fallback=0
    for k,v in hall.items():
        own=np.zeros(len(r),bool); own[v]=True; ch=[]
        for bb in np.unique(b[v]):
            m=int((b[v]==bb).sum()); pool=np.flatnonzero((b==bb)&~inany)
            if len(pool)<m: pool=np.flatnonzero((b==bb)&~own); fallback+=1
            ch.append(rng.choice(pool,m,replace=False))
        out["RND_"+k]=np.sort(np.concatenate(ch))
    return out,fallback

def valuta(r, patient, soglie):
    """Tre criteri per U, R, S; soglie: dict punteggio -> 95° percentile (None: solo criteri 2 e 3)."""
    rows=[]
    for sc in "URS":
        m=getattr(r,sc).groupby(np.asarray(patient)).mean(); n=len(m); q=tdist.ppf(.975,n-1)
        for v in r.table.index:
            x=m[v].to_numpy(); se=x.std(ddof=1)/math.sqrt(n); lo,hi=x.mean()-q*se,x.mean()+q*se; g=float(r.table.loc[v,sc])
            c1=None if soglie is None else bool(g>soglie[sc]); c2=bool((x>0).sum()>=math.ceil(.75*n)); c3=bool(lo>0)
            rows.append(dict(punteggio=sc,variabile=v,globale=g,n_pos=int((x>0).sum()),n_paz=n,media_paz=x.mean(),ic_inf=lo,ic_sup=hi,
                c1=c1,c2=c2,c3=c3,passa=None if c1 is None else bool(c1 and c2 and c3),
                z=" | ".join(r.table.loc[v,"z_max" if sc=="S" else "z_min"])))
    return pd.DataFrame(rows)

def analizza(A, tipo, out, n_jobs=6):
    """Analisi completa di un tipo cellulare. A: AnnData con obs patient, y, tipo."""
    t0=time.time(); sub=np.flatnonzero((A.obs.tipo==tipo).to_numpy()); sub=sub[sottocampiona(A.obs.iloc[sub])]
    obs=A.obs.iloc[sub]; E=Espressione(A.X[sub],A.var_names); hall,corti=set_hallmark(E)
    y,g=obs.y.to_numpy(),obs.patient.astype(str).to_numpy()
    def prepara(s):
        X=E.punteggi(s); w=within_share(X,g); esc=[c for c,q in zip(X,w) if q<MIN_WITHIN_SHARE]
        return X.drop(columns=esc),esc
    Xh,esc=prepara(hall); t1=time.time(); r=hifi(Xh,y,g,"lpm",n_jobs=n_jobs); t2=time.time()
    Xz,yz,gz,_,folds,_=_prepare(Xh,y,g,"lpm",None,5,"oof"); en=_Regression(Xz,yz,folds,"oof",1.0)
    e0,eall=en.error([]),en.error(range(Xh.shape[1]))
    sens=logistic_sensitivity(Xh,y,g,r); t3=time.time()
    rnd,meta=[],[]
    for d in range(1,N_DRAWS+1):
        s,fb=set_casuali(E,hall,d); X,e=prepara(s); rr=hifi(X,y,g,"lpm",n_jobs=n_jobs)
        tab=valuta(rr,g,None); tab["estrazione"]=d; rnd.append(tab); meta.append(dict(estrazione=d,ripieghi=fb,esclusi=e))
        print(tipo,"estrazione",d,round(time.time()-t3),"s",flush=True)
    rnd=pd.concat(rnd); soglie={sc:float(np.percentile(rnd[rnd.punteggio==sc].globale,95)) for sc in "URS"}
    tab=valuta(r,g,soglie); rnd["sopra"]=[v>soglie[p] for v,p in zip(rnd.globale,rnd.punteggio)]; rnd["passa"]=rnd.sopra&rnd.c2&rnd.c3
    info=dict(tipo=tipo,celle=len(sub),geni=len(E.genes),pazienti=len(set(g)),conte=pd.crosstab(g,y).to_dict(),set_corti=corti,esclusi_entro=esc,
        meta=meta,errore_baseline=e0,errore_tutti=eall,interpretabile=bool(eall<e0),soglie=soglie,N={sc:int(tab[tab.punteggio==sc].passa.sum()) for sc in "URS"},
        spearman_logistica={sc:float(r.table[sc].corr(sens.table[sc],method="spearman")) for sc in "URS"},
        casuali={sc:{k:int(rnd[rnd.punteggio==sc][k].sum()) for k in ("sopra","c2","c3","passa")} for sc in "URS"}|{"n":int((rnd.punteggio=="S").sum())},
        z_medi=[float(r.table.z_min.map(len).mean()),float(r.table.z_max.map(len).mean())],
        tempi=dict(preparazione=t1-t0,hifi=t2-t1,logistica=t3-t2,casuali=time.time()-t3,totale=time.time()-t0),
        ram_max_gb=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6,ram_figli_gb=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/1e6)
    base=f"{out}_{tipo}"; tab.to_csv(base+"_valutazione.csv",index=False); rnd.to_csv(base+"_casuali.csv",index=False); r.table.to_csv(base+"_hifi.csv"); sens.table.to_csv(base+"_logistica.csv")
    pickle.dump(dict(r=r,X=Xh,y=y,g=g),open(base+".pkl","wb")); json.dump(info,open(base+"_info.json","w"),indent=1,default=str)
    return info,tab
