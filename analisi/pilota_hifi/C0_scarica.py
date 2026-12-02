import os,re,subprocess,sys
D="/home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/"; B="https://ftp.ncbi.nlm.nih.gov/geo/samples/"
def righe(g): return [l.split("\t") for l in open(D+g+"/filelist.txt") if l.startswith("File")]
jobs=[]
for r in righe("GSE139555"):
    n=r[1]
    if re.search(r"-l[tn][1-6]\.(barcodes|genes|matrix)",n): jobs.append(("GSE139555",n,int(r[3])))
PZ="MD01-005 MD01-010 MD01-019 MD043-003 MD043-006 MD043-008 MD043-011 NY016-007 NY016-015 NY016-022 NY016-025".split()
for r in righe("GSE176021"):
    n=r[1]; m=re.match(r"GSM\d+_(.+?)_(tumor|normal)_(\d+)\.tar\.gz$",n)
    if m and m[1] in PZ: jobs.append(("GSE176021",n,int(r[3])))
print(len(jobs),"file, GB",sum(j[2] for j in jobs)/1e9,flush=True)
for g,n,size in jobs:
    gsm=n.split("_")[0]; out=f"{D}{g}/{n}"
    for k in range(6):
        if os.path.exists(out) and os.path.getsize(out)==size: break
        subprocess.run(["curl","-sS","-f","--retry","5","--connect-timeout","30","--speed-limit","2000","--speed-time","60","-C","-","-o",out,f"{B}{gsm[:-3]}nnn/{gsm}/suppl/{n}"])
    print("ok" if os.path.exists(out) and os.path.getsize(out)==size else "FALLITO",g,n,flush=True)
print("FINE",flush=True)
