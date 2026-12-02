# Pilota Hi-Fi su GSE131907: script

Copie degli script eseguiti per il pilota Hi-Fi, nell'ordine; i dati e i risultati restano fuori dal
repository (`../dati_esterni/pilota_hifi/`). I percorsi assoluti sono quelli della macchina di lavoro. Gli
script si importano a vicenda dalla cartella dei risultati (`sys.path`), non da qui.

Criteri, scritti prima di ogni calcolo: `../pilota_hifi_*.md`.

| Script | Passo | Criteri |
|---|---|---|
| `pilota.py` | funzioni comuni (sottocampione, punteggio z-score, set casuali, valutazione) | criteri, emendamento |
| `prova_sim.py` | verifica del punteggio sparso su dati simulati | – |
| `B1_leggi.py` | matrice UMI → h5ad sparso (T, mieloidi, epiteliali dei 10 pazienti) | emendamento |
| `B2_esegui.py` | pilota Hi-Fi | criteri, emendamento |
| `verifica.py` | ricalcolo indipendente di U, R, S con scikit-learn; tasso di base della conferma | – |
| `C0_scarica.py`, `C1_conferma.py` | conferma su GSE139555 e GSE176021 (solo T) | emendamento |
| `D_shap.py` | LightGBM e SHAP, descrittivo | emendamento |
| `E_tecnico.py` | covariate tecniche | controllo tecnico |
| `V2.py` | punteggio `scanpy.tl.score_genes` + covariate tecniche (ambiente con scanpy 1.13.0) | v2 |
| `V3.py` | Hallmark disgiunti | v3 |
| `V4.py` | sottotipi mieloidi come covariate | v4 |
| `CP.py`, `CP_catena.sh` | controllo positivo semi-sintetico | controllo positivo |
| `reciprocita.py` | coppie reciproche per S su risultati salvati (nessun nuovo calcolo Hi-Fi) | reciprocità |
