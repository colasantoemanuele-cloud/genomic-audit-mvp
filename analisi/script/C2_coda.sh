#!/bin/sh
# Esegue C2 su tutti i dataset selezionati e sui locali, con il codice congelato (hash in ogni JSON).
cd ${GA_ANALISI:-$HOME/genomic-audit-analisi}
P=".venv-an/bin/python -W ignore"
for id in $(awk '{print $2}' c2/urls.txt); do
  [ -s risultati/C2/$id.json ] && continue
  while ! grep -q "^$id " c2/download.log; do sleep 30; done
  nice -n 5 $P script/C2_run.py cxg $id > log/C2_$id.log 2>&1
done
for g in GSE278694 GSE200996 GSE131907 GSE125449 GSE144735 GSE132465 GSE253723 GSE139555 GSE176021; do
  [ -s risultati/C2/$g.json ] && continue
  if [ $g = GSE176021 ] && [ ! -s dati/GSE176021/build/GSE176021.h5ad ]; then
    $P script/C2b_tcr.py build_gse176021 > log/C2b_build_GSE176021.log 2>&1
  fi
  nice -n 5 $P script/C2_run.py locale $g > log/C2_$g.log 2>&1
done
$P script/C2_run.py tabella > log/C2_tabella.log 2>&1
