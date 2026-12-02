"""Coppie reciproche per S (criteri: analisi/pilota_hifi_reciprocita.md). Solo risultati salvati."""
import glob, json, pandas as pd, numpy as np
P="/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi/"
def tipo(v): return "Hallmark" if v.startswith("HALLMARK_") else "tecnica" if v.startswith("TEC_") else "sottotipo" if v.startswith("SUB_") else "casuale" if v.startswith("RND_") else "?"
def reciproche(tab):
    s=tab[(tab.punteggio=="S")&tab.passa.astype(bool)]; z={r.variabile:set(str(r.z).split(" | ")) if isinstance(r.z,str) else set() for r in s.itertuples()}
    return sorted({tuple(sorted((x,y))) for x in z for y in z[x] if y in z and x in z[y] and x!=y})
# punto 2
sc=pd.read_pickle(P+"CP/prep.pkl")["scelta"]; AB=tuple(sorted((sc["A"],sc["B"]))); righe=[]
for f in glob.glob(P+"CP/tab_*.csv"):
    _,s,k,rep=f[:-4].split("/")[-1].split("_"); c=[p for p in reciproche(pd.read_csv(f)) if tipo(p[0])==tipo(p[1])=="Hallmark"]
    righe.append(dict(scenario=s,intensita=k,replica=int(rep),n=len(c),AB=AB in c,solo_AB=c==[AB],altre=[p for p in c if p!=AB]))
cp=pd.DataFrame(righe); print("== punto 2 (controllo positivo)")
print(cp.groupby(["scenario","intensita"]).agg(repliche=("n","size"),solo_AB=("solo_AB","mean"),AB_reciproca=("AB","mean"),coppie_medie=("n","mean"),coppie_max=("n","max")).round(2).to_string())
alt=cp.explode("altre").dropna(subset=["altre"]); print("altre coppie Hallmark reciproche (scenario, intensità, conteggio):")
print(alt.groupby(["scenario","intensita"]).altre.apply(lambda x:x.map(lambda p:p[0][9:]+"–"+p[1][9:]).value_counts().to_dict()).to_string())
# punto 3
print("\n== punto 3 (dati reali)")
out={}
for nome,f in [("v3 T","V3_GSE131907_T"),("v3 Mieloidi","V3_GSE131907_Mieloidi"),("v3 Epiteliali","V3_GSE131907_Epiteliali"),("v4 Mieloidi","V4_GSE131907_Mieloidi"),
               ("v1 T (pilota, z-score)","GSE131907_T"),("v1 Mieloidi (pilota, z-score)","GSE131907_Mieloidi"),("v1 Epiteliali (pilota, z-score)","GSE131907_Epiteliali")]:
    t=pd.read_csv(P+f+"_valutazione.csv"); c=reciproche(t); g={}
    for p in c: g.setdefault("–".join(sorted((tipo(p[0]),tipo(p[1])))),[]).append(p[0].replace("HALLMARK_","")+" – "+p[1].replace("HALLMARK_",""))
    nS=int(t[(t.punteggio=="S")&t.passa&t.variabile.str.startswith("HALLMARK_")].shape[0]); out[nome]=g
    print(f"-- {nome}: Hallmark che passano per S = {nS}; coppie reciproche per tipo: {({k:len(v) for k,v in g.items()})}")
    for k,v in g.items(): print("   ",k,":",v)
# punto 4: disponibile solo per la v1
print("\n== riferimento casuale (solo v1, punteggio z-score: non previsto dai criteri)")
for t in ("T","Mieloidi","Epiteliali"):
    r=pd.read_csv(P+f"GSE131907_{t}_casuali.csv"); n=[]
    for d,q in r.groupby("estrazione"):
        q=q.assign(passa=q.passa.astype(bool)); n.append(len([p for p in reciproche(q) if tipo(p[0])==tipo(p[1])=="casuale"]))
    print(t,"coppie reciproche casuale–casuale per estrazione:",n,"media",np.mean(n))
