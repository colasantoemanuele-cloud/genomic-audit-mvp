#!/usr/bin/env bash
# C3 — Rigenera ogni numero e figura dell'articolo dai dati pubblici.
#
# Uso:  REPO=/percorso/genomic-audit-mvp PDAC=/percorso/pdac-ml ./riproduci.sh [passo...]
#       passi: ambiente dati costruzione L1 faseA B1 B2 C1 C2 D0 figure  (default: tutti, in quest'ordine)
# Scrive dati/, risultati/ e log/ accanto a sé: dal repository, copiare prima la cartella analisi/ in una
# cartella di lavoro fuori dal repository (servono ~45 GB liberi: 18 GB di dati GEO, 17 GB di file CELLxGENE e i build) e indicare REPO.
# Ogni passo scrive in risultati/ e log/; i criteri di ogni validazione sono in criteri/ (scritti
# prima delle esecuzioni). Semi fissi (0). Tempi indicativi su 12 core / 31 GB: ~10-14 h in totale.
#
# Eccezione dichiarata: l'h5ad di GSE278694 (sc_raw.h5ad) si costruisce con la pipeline del progetto
# pdac-ml (src/00_fetch_metadata.py, src/02_build_h5ad.py, src/download_tcr.sh), dai file GEO
# pubblici di GSE278688 e GSE300435; qui si assume già costruito in $PDAC/data/interim/sc_raw.h5ad.
set -euo pipefail
cd "$(dirname "$0")"
REPO=${REPO:-$(git -C "$(dirname "$0")" rev-parse --show-toplevel)}
PDAC=${PDAC:-$(dirname "$REPO")/pdac-ml}
EXT=${EXT:-$(dirname "$REPO")/dati_esterni}
export GA_REPO="$REPO" GA_EXT="$EXT" GA_PDAC="$PDAC"
PY=".venv-an/bin/python -W ignore"
GEO=https://ftp.ncbi.nlm.nih.gov/geo/series
MSIG=https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2025.1.Hs
mkdir -p log risultati dati c2/h5ad
steps=${*:-ambiente dati costruzione L1 faseA B1 B2 C1 C2 D0 figure}

ambiente() {
  uv venv --python 3.13 .venv-an
  VIRTUAL_ENV=.venv-an uv pip install -e "$REPO[pathway]" scirpy==0.26.1 scanpy==1.13.0 lightgbm==4.7.0 shap==0.54.1 pytest
  Rscript -e 'remotes::install_github("heiniglab/scPower", upgrade="never")'   # scPower 1.0.4; limma da Bioconductor
}

dati() {
  df -h . | tail -1
  mkdir -p dati/GSE131907 dati/GSE132465 dati/GSE253723 dati/genesets
  curl -s -o dati/GSE131907/GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz $GEO/GSE131nnn/GSE131907/suppl/GSE131907_Lung_Cancer_raw_UMI_matrix.txt.gz
  curl -s -o dati/GSE132465/GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz $GEO/GSE132nnn/GSE132465/suppl/GSE132465_GEO_processed_CRC_10X_raw_UMI_count_matrix.txt.gz
  for f in GSE253721/suppl/GSE253721_RAW.tar GSE253721/suppl/GSE253721_Blood_RNAADT_Final.h5ad.gz \
           GSE253720/suppl/GSE253720_RAW.tar GSE253720/suppl/GSE253720_Biopsy_RNA_Final.h5ad.gz; do
    curl -s -o dati/GSE253723/$(basename $f) $GEO/GSE253nnn/$f
  done
  for c in h.all c2.cp.reactome c5.go.bp; do curl -s -o dati/genesets/$c.v2025.1.Hs.symbols.gmt $MSIG/$c.v2025.1.Hs.symbols.gmt; done
  # GSE125449, GSE131907/GSE132465 (annotazioni, series matrix): script del repository
  (cd "$REPO" && uv run python -m validation_esterna.build_gse125449)
  # GSE200996: validation_esterna_B/GSE200996/build_gse200996.py (download dichiarato nel suo REPORT.md)
  # GSE144735: matrice e annotazione KUL3 in $EXT/GSE144735, conversione come revisione/C2_prova_guida.md
  # CELLxGENE: catalogo e selezione con seme 0 (criteri/C2_dataset_pubblici.md)
  curl -s -o c2/cxg_datasets.json https://api.cellxgene.cziscience.com/curation/v1/datasets
  python3 script/C2_seleziona.py
  while read url id; do [ -s c2/h5ad/$id.h5ad ] || curl -s -o c2/h5ad/$id.h5ad "$url"; echo "$id $(stat -c %s c2/h5ad/$id.h5ad)"; done < c2/urls.txt > c2/download.log
}

costruzione() {
  V=$REPO/validation_esterna
  $PY script/build_txt_h5ad.py GSE132465 dati/GSE132465/*raw_UMI_count_matrix.txt.gz $V/data/GSE132465_cell_annotation.txt.gz $V/results/GSE132465_samples.csv dati/GSE132465/GSE132465.h5ad
  $PY script/build_txt_h5ad.py GSE131907 dati/GSE131907/*raw_UMI_matrix.txt.gz $V/data/GSE131907_cell_annotation.txt.gz $V/results/GSE131907_samples.csv dati/GSE131907/GSE131907.h5ad
  (cd dati/GSE253723 && mkdir -p estratti && tar xf GSE253721_RAW.tar -C estratti && tar xf GSE253720_RAW.tar -C estratti && gunzip -kf *.h5ad.gz)
  $PY -I script/B1_build.py
  # C2b: dataset con TCR (criteri/C2b_dataset_TCR_GEO.md, ricerca/C2b_ricerca.md); GSE176021 si costruisce
  # in script/C2_coda.sh prima del suo giro
  mkdir -p dati/GSE139555 dati/GSE176021
  curl -s -o dati/GSE139555/GSE139555_RAW.tar $GEO/GSE139nnn/GSE139555/suppl/GSE139555_RAW.tar
  curl -s -o dati/GSE176021/GSE176021_RAW.tar $GEO/GSE176nnn/GSE176021/suppl/GSE176021_RAW.tar
  $PY script/C2b_tcr.py build_cxg
  $PY script/C2b_tcr.py build_gse139555
}

L1() {   # convergenza e dipendenza dai thread di lbfgs (criteri/L1_*, criteri/L1c_*)
  # L1 e L1b girarono con il codice precedente al limite BLAS (prima della decisione L1c)
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 $PY script/L1_lbfgs.py > log/L1_GSE144735.log
  { $PY script/L1b_thread.py thr12; OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 $PY script/L1b_thread.py thr1; } > risultati/L1/L1b_thread.jsonl
  for c in "1e-6 12" "1e-6 1" "1e-8 12"; do $PY script/L1c_tol.py $c | tail -1; done > risultati/L1/L1c_tol.jsonl
  $PY script/L1d_blas.py > risultati/L1/L1d_blas.out
}

faseA() {
  $PY script/A_moduloA_confronto.py $REPO/validation_esterna/data/GSE125449.h5ad Type patient GSE125449 risultati/A/moduloA_GSE125449.json
  $PY script/A_moduloA_confronto.py $EXT/GSE144735/prova/studio.h5ad Cell_subtype Patient GSE144735 risultati/A/moduloA_GSE144735.json
  $PY script/A_moduloA_confronto.py dati/GSE132465/GSE132465.h5ad Cell_subtype patient GSE132465 risultati/A/moduloA_GSE132465.json
  $PY script/A_moduloB_scirpy.py $EXT/GSE200996/build/GSE200996_principale.h5ad $EXT/GSE200996/build/manifest_principale.csv patient compartment label barcode GSE200996 risultati/A/moduloB_GSE200996.json
  $PY script/A_moduloB_scirpy.py $PDAC/data/interim/sc_raw.h5ad $REPO/validation/results/vdj_manifest_gse278694.csv patients tissue all_celltype barcode GSE278694 risultati/A/moduloB_GSE278694.json
  $PY script/A_disegno_confronto.py
}

B1() {
  B=dati/GSE253723/build; R=risultati/B1
  echo '{"CD4T": ["CD4"], "CD8T": ["CD8A", "CD8B"]}' > $R/marcatori.json
  for d in P1:Blood P2:Colon; do
    (cd "$REPO" && uv run audit-sc tcr --h5ad "$OLDPWD/$B/B1.h5ad" --vdj-manifest "$OLDPWD/$B/manifest.csv" \
      --patient-col patient --compartment-col compartment --celltype-col label --barcode-col barcode \
      --library-col library --marker-map "$OLDPWD/$R/marcatori.json" --reference-compartment ${d##*:} \
      --export-flags --out "$OLDPWD/$R/${d%%:*}/report_${d%%:*}.html") > $R/${d%%:*}/cli_stdout.txt
  done
  $PY -I script/B1_proteine.py
  $PY -I indipendente/B1_P3_indipendente.py
}

B2() {
  $PY script/B2_run.py controllo_GSE278694 > log/B2_controllo_GSE278694.log
  $PY script/B2_run.py caso_GSE131907 > log/B2_caso_GSE131907.log
  $PY script/B2_run.py caso_GSE131907_forzata > log/B2_caso_GSE131907_forzata.log   # post hoc (criteri/B2b_*)
  $PY script/B2_run.py controllo_GSE131907 > log/B2_controllo_GSE131907.log
  $PY script/B2c_ambientale.py > log/B2c_ambientale.log   # criteri/B2c_*
  $PY script/B2_report.py
}

C1() {
  for m in A B C; do $PY script/C1_calibrazione.py $m 10 > log/C1_$m.log; done
  $PY script/C1_calibrazione.py C1b_deriva 4 > log/C1b_deriva.log          # criteri/C1b_*
  $PY script/C1_calibrazione.py C1b_conferma 4 150 1000 > log/C1b_conferma_150.log
  $PY script/C1_calibrazione.py C1b_conferma 4 200 2000 > log/C1b_conferma_200.log
  $PY script/C1_calibrazione.py grafici
}
C2() { sh script/C2_coda.sh; }
D0() {   # fattibilità CNV (criteri/D0_*); infercnvpy 0.6.1 nell'ambiente pdac del progetto pdac-ml
  $PY script/D0_estrai.py > log/D0_estrai.log
  ${PDAC_PY:-$HOME/miniforge3/envs/pdac/bin/python} -W ignore script/D0_cnv.py > log/D0_cnv.log
}
figure() { $PY script/figure_articolo.py; }

for s in $steps; do echo "== $s $(date)"; $s; done
