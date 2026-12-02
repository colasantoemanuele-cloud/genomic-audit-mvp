import sys; sys.path.insert(0,"/home/nemo/UNIVERSITY/progetti/pomarico/genomic-audit-mvp")
import json,pickle,time,resource,warnings
import numpy as np,pandas as pd,shap
from lightgbm import LGBMClassifier
from sklearn.metrics import log_loss,roc_auc_score
from core.pathway_audit import LGBM_PARAMS
from core.hifi import make_folds
P="/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi/"; warnings.simplefilter("ignore")
for t in sys.argv[1:]:
    t0=time.time(); d=pickle.load(open(P+f"GSE131907_{t}.pkl","rb")); X=d["X"]; y=d["y"]; g=d["g"]; V=list(X.columns); A=X.to_numpy()
    sv=np.zeros(A.shape); inter=np.zeros((len(V),len(V))); p=np.zeros(len(y))
    for tr,te in make_folds(g):
        m=LGBMClassifier(**LGBM_PARAMS,random_state=0,n_jobs=1,verbose=-1,deterministic=True,force_row_wise=True).fit(A[tr],y[tr]); p[te]=m.predict_proba(A[te])[:,1]
        ex=shap.TreeExplainer(m); s=np.asarray(ex.shap_values(A[te])); s=s[...,1] if s.ndim==3 else s; assert s.shape==A[te].shape; sv[te]=s
        for c in np.array_split(te,4):
            iv=np.asarray(ex.shap_interaction_values(A[c])); iv=iv[...,1] if iv.ndim==4 else iv; inter+=np.abs(iv).sum(0)
    ms=pd.Series(np.abs(sv).mean(0),V); inter/=len(y); iu=np.triu_indices(len(V),1); pr=2*inter[iu]; o=np.argsort(-pr,kind="stable")[:10]
    tab=d["r"].table[["U","R","S","L_zmax"]].assign(shap=ms); tab.to_csv(P+f"D_{t}_shap.csv")
    pairs=pd.DataFrame([(V[iu[0][k]],V[iu[1][k]],pr[k]) for k in o],columns=["a","b","interazione"]); pairs.to_csv(P+f"D_{t}_interazioni.csv",index=False)
    f=lambda s:[x.replace("HALLMARK_","") for x in s.nlargest(10).index]
    print("=====",t,"AUC oof %.3f logloss %.3f"%(roc_auc_score(y,p),log_loss(y,p)),"Spearman SHAP vs L_zmax %.2f, vs S %.2f"%(tab.shap.corr(tab.L_zmax,method="spearman"),tab.shap.corr(tab.S,method="spearman")),"tempo %.0f s"%(time.time()-t0),"RAM GB %.2f"%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6))
    print(pd.DataFrame({"SHAP":f(tab.shap),"L_zmax":f(tab.L_zmax),"S":f(tab.S)}).to_string()); print(pairs.round(4).to_string())
