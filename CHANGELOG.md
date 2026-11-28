# Changelog

## 0.10.0 — 2026-11-16 (non rilasciata: modifiche nella copia di lavoro)

- **Modulo C (nuovo, esplorativo)**: `audit-sc pathways`. Confronto logistica / LightGBM lasciando
  fuori un paziente alla volta con una porta fissata prima (Δ macro-F1 ≥ 0,03); se aperta,
  importanza per permutazione, geni stabili fra i fold, interazioni SHAP sui 50 geni principali,
  controllo con termini di interazione nella logistica, arricchimento Hallmark/Reactome/GO da file
  locali (MSigDB v2025.1.Hs). Dipendenze opzionali: extra `pathway` (lightgbm, shap). Sezione nel
  report HTML e Markdown e nella «Sintesi dei controlli» (mai verde). `core/pathway_audit.py`,
  `core/gene_sets.py`, `tests/test_pathway_audit.py`.
- **Modulo C, minimo di cellule per paziente**: i pazienti con meno di 200 cellule sono esclusi
  prima della porta (elencati nel risultato e nel report); il modulo parte solo se ne restano almeno 8.
  Il valore viene da uno studio di calibrazione su dati sintetici (METODI §8.1); 150 non superava la
  conferma con semi nuovi. Opzione `--min-cells-per-patient`.
- **Moduli A e C, riproducibilità numerica**: fit e predict della regressione logistica girano con un
  solo thread BLAS (`threadpoolctl`). lbfgs converge, ma il punto d'arresto dipendeva dal numero di
  thread (macro-F1 di un fold di GSE144735: 0,7111 con 12 thread, 0,7186 con 1). I numeri del Modulo A
  possono cambiare al terzo decimale rispetto alla 0.9.1 (METODI §5). `threadpoolctl` diventa una
  dipendenza dichiarata (lo era già di scikit-learn).
- **Messaggi in inglese**: `audit-sc --lang en ...` (oppure `GENOMIC_AUDIT_LANG=en`) stampa messaggi,
  aiuti, narrative e report (HTML e Markdown) in inglese; l'italiano resta il default. Cambiano solo le
  stringhe: due dataset rieseguiti danno numeri identici. Non tradotti: la web app e la frazione di CD8
  sperimentale. `core/i18n.py`, `tests/test_i18n.py`. Documentazione in inglese: `README.en.md`,
  `docs/USER_GUIDE.en.md`, `docs/METHODS.en.md`.
- **Cartella `analisi/`**: script, criteri scritti prima delle esecuzioni e `riproduci.sh` dell'analisi
  per l'articolo (calibrazione, confronto con gli strumenti esistenti, Modulo C su dati reali, 29 dataset
  pubblici); esclusa da ruff, non fa parte del pacchetto.
- **Modulo B**: `--clone-col` usa un clone già definito in `adata.obs` (per esempio da scirpy) al
  posto dei file VDJ; `--export-flags` scrive anche `<nome>_audit_clones.csv` con le unità per clone
  (`tests/test_clone_col.py`).
- **Modulo B, confronto con un riferimento proteico** (GSE253723, CITE-seq): documentato in
  `docs/METODI.md` §4 e nel README.
- `docs/METODI.md` §4: precisati quattro punti emersi da un'implementazione indipendente (marcatore
  positivo = almeno un gene, positività non esclusiva, clone entro paziente fra librerie, CDR3
  nucleotidica); relazione con scikit-learn, limma, scPower e scirpy.
- Sintesi dei controlli: aggiornato un limite fisso superato («Modulo B eseguito solo su GSE278694»).
- `CITATION.cff`, questo file, workflow di integrazione continua (passi eseguiti in locale su Linux con Python 3.12 e 3.13: 166 test passati, 3 saltati per dati reali assenti; testato su Linux (CI su Ubuntu); Windows e macOS non verificati).

## 0.9.1

Versione pilota: audit del disegno, Modulo A, Modulo B con validazione tecnica esterna su GSE200996.
