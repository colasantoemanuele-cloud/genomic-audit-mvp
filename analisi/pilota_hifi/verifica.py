import sys; sys.path.insert(0,"/home/nemo/UNIVERSITY/progetti/pomarico/genomic-audit-mvp")
import pickle,numpy as np,pandas as pd
from sklearn.linear_model import LinearRegression
from sklearn.model_selection import GroupKFold
from math import comb
for t in ("T","Mieloidi","Epiteliali"):
    d=pickle.load(open(f"GSE131907_{t}.pkl","rb")); X=d["X"];y=d["y"];g=d["g"]; yz=(y-y.mean())/y.std(); Z=(X-X.mean())/X.std(ddof=0)
    def err(c):
        e=np.empty(len(y))
        for tr,te in GroupKFold(5).split(Z,groups=g):
            p=LinearRegression().fit(Z.iloc[tr][c],yz[tr]).predict(Z.iloc[te][c]) if c else np.full(len(te),yz[tr].mean()); e[te]=(yz[te]-p)**2
        return e.mean()
    m=0
    for v,r in d["r"].table.iterrows():
        L=lambda z: err(list(z))-err(list(z)+[v]); a,b,c=L([]),L(r.z_min),L(r.z_max); m=max(m,abs(b-r.U),abs(a-b-r.R),abs(c-a-r.S))
    print(t,"scarto massimo U/R/S da scikit-learn:",m)
H=pd.read_csv("GSE131907_T_valutazione.csv"); C={c:pd.read_csv(c+"_T_valutazione.csv") for c in("GSE139555","GSE176021")}
for sc in "S":
    q={c:set(x[(x.punteggio==sc)&x.passa].variabile) for c,x in C.items()}; u=q["GSE139555"]|q["GSE176021"]; b=q["GSE139555"]&q["GSE176021"]; s=set(H[(H.punteggio==sc)&H.passa].variabile)
    print(sc,"passano nelle coorti",{c:len(x) for c,x in q.items()},"unione",len(u),"entrambe",len(b),"| fra i",len(s),"testati: unione",len(s&u),"entrambe",len(s&b),"per coorte",{c:len(s&x) for c,x in q.items()})
    k,K,n=len(s&u),len(u),len(s); print("P(almeno",k,"su",n,"estratti a caso fra 49) =",sum(comb(K,i)*comb(49-K,n-i) for i in range(k,n+1))/comb(49,n)); k,K=len(s&b),len(b); print("entrambe: P(>=",k,")",sum(comb(K,i)*comb(49-K,n-i) for i in range(k,n+1))/comb(49,n))
