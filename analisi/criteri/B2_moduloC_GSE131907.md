# B2 — Modulo C (interazioni non lineari e pathway): parametri congelati e criteri su GSE131907

Scritto il 2026-11-16 alle 15:45 CET, PRIMA di scaricare la matrice dei conteggi di GSE131907 e
prima di scrivere il Modulo C. Sul disco c'erano già solo l'annotazione per cellula e la series
matrix (usate dall'audit del disegno della 0.9). Non si modifica dopo: se un parametro cambia dopo
aver visto i risultati, lo si dichiara e si rivalida su un secondo dataset (GSE132465).

Tutto il modulo è ESPLORATIVO: nessun p-value del confronto fra modelli, enrichment con FDR per
collezione, limiti dovuti al numero di pazienti dichiarati in ogni output.

## Parametri del modulo (default del codice, fissati ora)

- Attivazione: almeno 8 pazienti (`MIN_PATIENTS = 8`) e porta (gate) aperta.
- Confronto (porta): LeaveOneGroupOut per paziente; in ogni fold, stimati sul solo training:
  log-CPM (1e4), 2.000 geni a varianza più alta, training limitato a 20.000 cellule (stratificato per
  paziente, come il Modulo A). Riferimento: regressione logistica del Modulo A (C = 1, pesi
  bilanciati, standardizzazione senza centratura). Modello non lineare: LightGBM
  (`n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=20, subsample=0.8,
  subsample_freq=1, colsample_bytree=0.5, class_weight="balanced", random_state=0`). Metrica:
  macro-F1 sulle classi presenti nel paziente lasciato fuori.
  **Porta aperta se Δ = media(LightGBM) − media(logistica) ≥ 0,03 e LightGBM fa meglio in più
  pazienti di quanti in cui fa peggio.** Descrittivo, nessun p-value.
- Spiegazione (solo con porta aperta, oppure con l'opzione esplicita `--forza-spiegazione`,
  dichiarata nel report): 2.000 geni più variabili calcolati una volta su tutte le cellule (senza
  etichette) = universo dell'arricchimento. StratifiedGroupKFold a 5 fold per paziente (seme 0); in
  ogni fold LightGBM sul training (limite 20.000 cellule) e importanza per permutazione sul test
  (al più 2.000 cellule, stratificate per classe; 3 ripetizioni, seme 0; misura = aumento della
  log-loss; i geni mai usati dagli alberi hanno importanza 0 senza permutazione).
  **Gene stabile = fra i primi 100 per importanza (con importanza > 0) in almeno 4 fold su 5.**
- Interazioni: i 50 geni con importanza media più alta; LightGBM rifatto su quei 50 geni con
  tutte le cellule (limite 20.000); valori di interazione SHAP (TreeExplainer) su 1.000 cellule
  stratificate per classe e paziente (seme 0); punteggio di una coppia = media di |interazione|
  (somma sulle classi se più di 2). Riportate le prime 10 coppie. Misurati tempo e memoria di picco.
- Controllo delle interazioni: logistica sui 2.000 geni più i prodotti delle prime 10 coppie
  (valori standardizzati), stessi fold LeaveOneGroupOut della porta.
  Chiusura del divario = (F1(logistica+interazioni) − F1(logistica)) / (F1(LightGBM) − F1(logistica)).
  Le coppie sono scelte su tutti i pazienti: la chiusura è un limite superiore (ottimistica).
- Arricchimento: test ipergeometrico unilaterale dei geni stabili contro l'universo dei 2.000
  geni; gene set Hallmark, GO Biological Process e Reactome (MSigDB, file locali); solo set con
  5-500 geni nell'universo; FDR di Benjamini-Hochberg separata per collezione; riportati i set con
  FDR < 0,05. Stesso test, descrittivo, sui geni delle prime 10 coppie.

## Caso clinico: tumore contro normale (GSE131907)

- Campioni tLung (tumore) e nLung (polmone normale) soli; etichetta = tessuto di origine.
- Un'analisi per ogni tipo cellulare degli autori (colonna `Cell_type`) con almeno 8 pazienti che
  abbiano almeno 20 cellule del tipo in almeno una delle due classi, ed entrambe le classi
  presenti in almeno 3 pazienti ciascuna. Seme 0.
- Nessun criterio di successo: si riporta per ogni tipo cellulare Δ, porta, e (se aperta) geni
  stabili, coppie e gene set con FDR < 0,05. Un esito «porta chiusa ovunque» è un risultato.

## Controllo positivo: CD4 / CD8 / NK

- Prima: contare in GSE278694 i pazienti con almeno 20 cellule di ciascuna delle tre classi; se
  meno di 8, usare GSE131907 (dataset con più pazienti fra quelli disponibili) e dichiararlo.
- In GSE131907, da `Cell_subtype`: mappa nome → {CD4, CD8, NK, escluso} scritta prima di eseguire,
  usando solo i nomi (misti, MAIT, γδ, NKT, ciclanti → esclusi). Tutti i campioni. Pazienti con
  almeno 20 cellule di ciascuna classe; servono almeno 8 pazienti.
- Spiegazione eseguita anche se la porta è chiusa (`--forza-spiegazione`, dichiarato).
- **Successo se** (a) almeno un gene set con FDR < 0,05 ha nel nome CYTOTOX, KILLING,
  NATURAL_KILLER, GRANZYME o PERFORIN, e (b) almeno 2 dei geni GZMA, GZMB, GZMH, GZMK, PRF1, NKG7,
  GNLY, CD8A, CD8B, CD4, KLRD1, KLRF1 sono fra i geni stabili.

## Seconda validazione, solo se un parametro cambia dopo i risultati

GSE132465 (Lee et al. 2020, colon-retto), tumore contro normale, stessi parametri modificati.
