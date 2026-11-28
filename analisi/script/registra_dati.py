"""Registra provenienza, data e SHA-256 dei dati scaricati in analisi/dati_scaricati.md (log/sha256_dati.txt)."""
import csv
import datetime
import os
import re

GEO = "https://ftp.ncbi.nlm.nih.gov/geo/series"
sha = {}
for line in open("log/sha256_dati.txt"):
    if line.startswith("FINE"):
        continue
    h, f = line.split(None, 1)
    sha[f.strip()] = h
urls = {ln.split()[1]: ln.split()[0] for ln in open("c2/urls.txt") if ln.strip()}
sel = {r["dataset_id"]: r for r in csv.DictReader(open("c2/selezionati.csv"))}


def geo_url(b, g):
    if "series_matrix" in b:
        return f"{GEO}/{g[:-3]}nnn/{g}/matrix/{b}"
    return f"{GEO}/{g[:-3]}nnn/{g}/suppl/{b}"


rows = []
for f, h in sha.items():
    st = os.stat(f)
    size, date = st.st_size, datetime.datetime.fromtimestamp(st.st_mtime).strftime("%Y-%m-%d %H:%M")
    b = os.path.basename(f)
    if f.startswith("c2/h5ad/"):
        did = b.replace(".h5ad", "")
        ds = f"CELLxGENE {did} ({sel.get(did, {}).get('title', '')[:60]})"
        ver = urls[did].rsplit("/", 1)[1].replace(".h5ad", "")
        src = f"{urls[did]} (dataset_version_id {ver}; catalogo API CELLxGENE del 2026-11-16)"
    elif "genesets" in f:
        ver = re.search(r"v(\d{4}\.\d)", b).group(1)
        ds = f"MSigDB {ver}.Hs"
        src = f"https://data.broadinstitute.org/gsea-msigdb/msigdb/release/{ver}.Hs/{b}"
    else:
        ds = re.search(r"GSE\d+", f).group(0)
        if b == "CD3_annotations.csv.gz":
            src = "derivato da GSE176021_CD3_annotations.rds.gz (readRDS in R, esportato in CSV)"
        elif b == "GSE176021_CD3_annotations.rds":
            src = "gunzip di GSE176021_CD3_annotations.rds.gz"
        else:
            src = geo_url(b, ds)
    rows.append((ds, b, size, date, src, h))
rows.sort(key=lambda r: (r[0], r[1]))
L = ["# Dati scaricati per le analisi: provenienza e checksum", "",
     "Registrati il 2026-11-17 prima di cancellare i file locali per liberare spazio. Data di download = data di",
     "modifica del file. Checksum SHA-256 dei file come scaricati (per CELLxGENE l'URL contiene il",
     "`dataset_version_id`, cioè la versione esatta del file). Restano in locale e non sono elencati qui:",
     "GSE278694 (progetto pdac-ml), GSE200996, GSE131907, GSE253723. GSE125449 è nel repository",
     "(`validation_esterna/data/`).", "",
     "| Dataset | File | Byte | Scaricato | Fonte | SHA-256 |", "|---|---|---|---|---|---|"]
L += [f"| {ds} | `{b}` | {size:,} | {date} | {src} | `{h}` |" for ds, b, size, date, src, h in rows]
L += ["", "## File derivati (si rigenerano con gli script, non scaricati)", "",
      "- `dati/GSE132465/GSE132465.h5ad`: `script/build_txt_h5ad.py` (passo `costruzione`).",
      "- `dati/GSE139555/estratti`, `dati/GSE139555/build`: `script/C2b_tcr.py build_gse139555`.",
      "- `dati/GSE176021/estratti`, `dati/GSE176021/build`: `script/C2b_tcr.py build_gse176021`.",
      "- `dati/ca140407/build`: `script/C2b_tcr.py build_cxg` (dal file CELLxGENE ca140407).",
      "- `dati_esterni/GSE144735/prova/studio.h5ad`: conversione descritta in `revisione/C2_prova_guida.md`.", "",
      "## File usati solo nella ricerca dei dataset (nessuna analisi)", "",
      "GSE164522 e GSE206325 (esclusi in C2b, `ricerca/C2b_ricerca.md`): metadati e tabelle TCR scaricati per la",
      "verifica di eleggibilità."]
open("dati_scaricati.md", "w").write("\n".join(L) + "\n")
print(len(rows), "righe")
