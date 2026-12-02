"""v4: v3 dei mieloidi + indicatori di Cell_subtype come covariate (criteri: analisi/pilota_hifi_v4_sottotipi_mieloidi.md)."""
import sys; sys.path.insert(0,"/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi")
import V3, V2
from V3 import *
A=ad.read_h5ad(P+"GSE131907_pilota.h5ad"); tipo="Mieloidi"
m=A.obs[A.obs.tipo==tipo]; cond=np.where(m.y==1,"tumore","normale")
print("== composizione, tutte le cellule mieloidi\n",pd.crosstab([m.patient,cond],m.Cell_subtype.astype(str)).to_string(),flush=True)
sub=np.flatnonzero((A.obs.tipo==tipo).to_numpy()); sub=sub[sottocampiona(A.obs.iloc[sub])]; o=A.obs.iloc[sub]
st=o.Cell_subtype.astype(str).replace({"nan":"NA"}).to_numpy(); g=o.patient.astype(str).to_numpy()
print("== composizione, 4.000 analizzate\n",pd.crosstab([g,np.where(o.y==1,"tumore","normale")],st).to_string(),flush=True)
freq=pd.Series(st).value_counts(); rari=list(freq[freq<0.01*len(st)].index); st2=np.where(np.isin(st,rari),"altro",st)
print("categorie unite in 'altro':",rari,flush=True)
def indicatori(st2):
    f=pd.Series(st2).value_counts(); ref=f.index[0]
    return ref,pd.DataFrame({f"SUB_{c}":(st2==c).astype(float) for c in f.index if c!=ref})
ref,I=indicatori(st2); unioni=[]
while True:
    w=pd.Series(within_share(I,g),index=I.columns); bad=[c for c in w.index if w[c]<MIN_WITHIN_SHARE]
    if not bad: break
    if bad==["SUB_altro"] or all(b=="SUB_altro" for b in bad): I=I.drop(columns=bad); unioni.append(("escluso",bad)); break
    b=[x for x in bad if x!="SUB_altro"]; st2=np.where(np.isin(st2,[x[4:] for x in b]),"altro",st2); unioni.append(("unito ad altro",b)); ref,I=indicatori(st2)
print("riferimento:",ref,"| indicatori:",list(I.columns),"| unioni/esclusioni:",unioni,"| quota entro paziente:",dict(zip(I.columns,np.round(within_share(I,g),3))),flush=True)
SUB=list(I.columns); _tec=V2.tecniche
def tecniche_piu(X,var):
    T=_tec(X,var); assert len(T)==len(I); return pd.concat([T.reset_index(drop=True),I.reset_index(drop=True)],axis=1)
V2.tecniche=tecniche_piu; V2.TEC.extend(SUB)
info,tab,cor=V2.esegui(A,tipo,P+"V4_GSE131907")
print(json.dumps({k:info[k] for k in ("N","casuali_passano","n_set","tempo")}),flush=True)
p=tab[tab.passa & ~tab.variabile.isin(V2.TEC)].sort_values(["punteggio","globale"],ascending=[True,False])
for r in p.itertuples():
    z=str(r.z); tag=(" [cov]" if any(t in z for t in V2.TEC[:3]) else "")+(" [sottotipo]" if "SUB_" in z else "")
    print(f"{r.punteggio} {r.variabile[9:]} {r.globale:.4f} {r.n_pos}/10 [{r.ic_inf:.4f}, {r.ic_sup:.4f}]{tag} | {z.replace('HALLMARK_','').replace(' | ',', ')}",flush=True)
print("covariate che passano:",tab[tab.variabile.isin(V2.TEC)&tab.passa][["punteggio","variabile","globale"]].values.tolist())
