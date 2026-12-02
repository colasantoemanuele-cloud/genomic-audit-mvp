import sys; sys.path.insert(0,"/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi")
import pilota; from pilota import *
import anndata as ad
rng=np.random.default_rng(0); H=load_gene_sets()["Hallmark"]; G=sorted(set().union(*H.values()))+[f"X{i}" for i in range(7000)]
n=1000; mu=rng.gamma(.3,1,size=len(G)); X=sp.csr_matrix(rng.poisson(mu*rng.lognormal(0,.3,size=(n,1))))
obs=pd.DataFrame({"patient":np.repeat([f"p{i}" for i in range(5)],200),"y":np.tile([0,1],500),"tipo":"T"},index=[str(i) for i in range(n)])
A=ad.AnnData(X=X,obs=obs,var=pd.DataFrame(index=G))
E=Espressione(A.X,G); h,c=set_hallmark(E); P_=E.punteggi(h)
L=np.log1p(X.toarray()/X.toarray().sum(1,keepdims=True)*1e4); k=(X.toarray()>0).mean(0)>=.01; L=L[:,k]; Z=np.clip((L-L.mean(0))/L.std(0),-10,10)
print("scarto dal calcolo denso",max(np.abs(Z[:,v].mean(1)-P_[q]).max() for q,v in h.items()),"geni",k.sum(),len(E.genes))
s,fb=set_casuali(E,h,1); print("taglie uguali",all(len(s["RND_"+q])==len(v)==len(set(s["RND_"+q])) for q,v in h.items()),"ripieghi",fb,"media hall/casuali",np.mean([E.mean[v].mean() for v in h.values()]),np.mean([E.mean[v].mean() for v in s.values()]))
pilota.N_DRAWS=1; i,t=analizza(A,"T","/tmp/claude-1000/-home-nemo-pomarico-genomic-audit-mvp/cc668d52-9926-449c-b7a1-ad15647a3f6a/scratchpad/sim"); print(i["N"],i["tempi"],i["ram_max_gb"],i["interpretabile"]); print(t.head(3).to_string())
