#!/bin/bash
cd /home/nemo/UNIVERSITY/progetti/pomarico/dati_esterni/pilota_hifi
while pgrep -f "CP.py corse 0.75" >/dev/null; do sleep 20; done
for k in 0.65 0.85; do
  for p in 0 1; do ../venv_scanpy/bin/python CP.py corse $k $p 2 > CP/corse_${k}_$p.log 2>&1 & done
  wait
done
date > CP/FINE
