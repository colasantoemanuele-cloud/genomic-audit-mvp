"""v3: Hallmark disgiunti (geni condivisi rimossi); il resto come V2 (criteri: analisi/pilota_hifi_v3_sovrapposizione.md)."""
import sys; sys.path.insert(0,"/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi")
import V2; from V2 import *
from collections import Counter
from itertools import combinations
from scipy.stats import mannwhitneyu
H=load_gene_sets()["Hallmark"]; cnt=Counter(g for v in H.values() for g in v); CONDIVISI={g for g,c in cnt.items() if c>1}; TUTTI=set(cnt)
def set_hallmark_v3(E):
    pos={g:i for i,g in enumerate(E.genes)}
    s={k:np.array(sorted(pos[g] for g in v-CONDIVISI if g in pos)) for k,v in sorted(H.items())}
    return {k:v for k,v in s.items() if len(v)>=MIN_GENES}, {k:len(v) for k,v in s.items() if len(v)<MIN_GENES}
def set_casuali_v3(E, hall, seed):
    rng=np.random.default_rng(seed); r=np.argsort(np.argsort(E.mean,kind="stable"),kind="stable"); b=r*N_BINS//len(r)
    inany=np.isin(E.genes,list(TUTTI)); out={}; fb=0
    for k,v in hall.items():
        own=np.zeros(len(r),bool); own[v]=True; ch=[]
        for bb in np.unique(b[v]):
            m=int((b[v]==bb).sum()); pool=np.flatnonzero((b==bb)&~inany)
            if len(pool)<m: pool=np.flatnonzero((b==bb)&~own); fb+=1
            ch.append(rng.choice(pool,m,replace=False))
        out["RND_"+k]=np.sort(np.concatenate(ch))
    return out,fb
V2.set_hallmark=set_hallmark_v3; V2.set_casuali=set_casuali_v3
J={frozenset((a,b)):len(H[a]&H[b])/len(H[a]|H[b]) for a,b in combinations(sorted(H),2)}
if __name__=="__main__":
    print("geni condivisi",len(CONDIVISI),"su",len(TUTTI),"| Jaccard medio",np.mean(list(J.values())),"mediana",np.median(list(J.values())),"quota >0",np.mean([v>0 for v in J.values()]),flush=True)
    A=ad.read_h5ad(P+"GSE131907_pilota.h5ad")
    for tipo in (sys.argv[1:] or ("T","Mieloidi","Epiteliali")):
        try:
            sub=np.flatnonzero((A.obs.tipo==tipo).to_numpy()); sub=sub[sottocampiona(A.obs.iloc[sub])]; E=Espressione(A.X[sub],A.var_names); _,corti=set_hallmark_v3(E)
            print("=====",tipo,"set esclusi (geni misurati rimasti):",corti,flush=True)
            info,tab,cor=esegui(A,tipo,P+"V3_GSE131907"); print(json.dumps({k:info[k] for k in ("N","casuali_passano","requisito","n_set","tempo")}),flush=True)
            v2=pd.read_csv(P+f"V2_GSE131907_{tipo}_valutazione.csv"); s=v2[(v2.punteggio=="S")&v2.passa&~v2.variabile.str.startswith("TEC_")]
            sin={frozenset((r.variabile,p)) for r in s.itertuples() for p in str(r.z).split(" | ") if p.startswith("HALLMARK_")}
            js=[J[k] for k in sin]; jo=[v for k,v in J.items() if k not in sin]
            print(f"coppie sinergiche v2: {len(sin)} | Jaccard media {np.mean(js):.4f} mediana {np.median(js):.4f} quota>0 {np.mean([x>0 for x in js]):.2f} | altre {len(jo)}: media {np.mean(jo):.4f} mediana {np.median(jo):.4f} quota>0 {np.mean([x>0 for x in jo]):.2f} | MW unilaterale p={mannwhitneyu(js,jo,alternative='greater').pvalue:.3g}",flush=True)
            p=tab[tab.passa & ~tab.variabile.str.startswith("TEC_")].sort_values(["punteggio","globale"],ascending=[True,False])
            for r in p.itertuples(): print(f"{r.punteggio} {r.variabile[9:]} {r.globale:.4f} {r.n_pos}/10 [{r.ic_inf:.4f}, {r.ic_sup:.4f}]{' [cov]' if r.covariata_in_z else ''} | {str(r.z).replace('HALLMARK_','').replace(' | ',', ')}",flush=True)
        except Exception: print("FALLITO",tipo); traceback.print_exc()
