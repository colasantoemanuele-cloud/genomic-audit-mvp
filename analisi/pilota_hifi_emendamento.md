# Pilota Hi-Fi su GSE131907: emendamento ai criteri

Scritto il 2026-12-01 alle 23:24:22 CET, PRIMA di qualsiasi calcolo sui dati reali: nessun valore di
espressione letto (della matrice letti solo i nomi di cellule e geni). Emenda
`analisi/pilota_hifi_criteri.md` (SHA-256 aa83d2c377c0ebda4b5671ebc2fa70fa467b8656c66f55d767a43ae2ab8e903b),
che non viene modificato; ciò che qui non è cambiato resta valido.

## Punti decisi dal responsabile del progetto

1. Soglia di risultato negativo N ≤ 8: approvata.
2. Punteggio: conteggi normalizzati a 10.000 per cellula, log1p, z-score per gene entro tipo cellulare
   (tumore e normale insieme, sulle cellule analizzate), media sui geni del set. Senza etichette.
3. Controllo casuale: 10 estrazioni indipendenti di 50 set appaiati; soglia = 95° percentile dei 500
   valori (sostituisce l'unica estrazione).
4. Limiti: coespressione degli Hallmark assente nei set casuali; tumore e normale sono campioni
   distinti, effetti tecnici non separabili.
5. Conferma: si testano SOLO gli Hallmark passati in GSE131907, nello stesso tipo cellulare e con lo
   stesso punteggio (U, R o S), con gli stessi criteri, in GSE176021 e GSE139555 (solo pazienti con tumore
   polmonare, con tumore e normale). «Confermato» = passa in almeno una delle due; l'esito si riporta
   per ciascuna coorte. Se una coorte ha meno di 5 pazienti utilizzabili o non contiene il tipo
   cellulare, non è valutabile.
6. SHAP: LightGBM sulle stesse 50 variabili Hallmark e sulle stesse cellule, validazione per paziente;
   media di |SHAP| e prime interazioni SHAP. Confronto descrittivo con Hi-Fi, nessun criterio.

## Precisazioni operative [P], scritte ora e non dopo i risultati

- Del file dei criteri restano il filtro dei geni (espressi in almeno l'1% delle cellule analizzate), il
  taglio degli z a ±10 e il minimo di 10 geni per set. Media e deviazione standard per gene sono calcolate
  sulle cellule sottocampionate.
- Set casuali: estrazione k (k = 1..10) con seme k; ogni estrazione è una corsa Hi-Fi separata, e i suoi 50
  set sono candidati per z solo fra loro. Il percentile è `numpy.percentile(500 valori, 95)`.
- «Esclude zero»: limite inferiore dell'intervallo t > 0.
- Hi-Fi `n_jobs=6`, seme 0; semi del sottocampione: 0 per ogni gruppo paziente × condizione, in ordine fisso.
- Conferma: stesso tipo cellulare secondo l'annotazione degli autori; stesso sottocampione (200 per
  paziente e condizione), stessi 10 gruppi di set casuali ricalcolati nella coorte. Un paziente è utilizzabile
  se ha almeno 20 cellule del tipo in ciascuna condizione. Hi-Fi gira sui 50 Hallmark (servono come
  candidate per z), ma si valutano solo quelli passati. Con n pazienti il 75% è ceil(0,75 n); gruppi e fold: 
  GroupKFold a min(5, n). Più campioni dello stesso paziente e condizione si uniscono.
- Conferma, scelta del tessuto: tumore = tumore primario polmonare (sito del tumore, non linfonodi,
  metastasi, sangue); normale = tessuto polmonare normale adiacente. Se nelle annotazioni pubblicate su
  GEO manca il tipo cellulare, la coorte non è valutabile: non si annota qui.
- «Passa» = i tre criteri del file. Se un tipo cellulare e punteggio è «negativo» (N ≤ 8), i suoi Hallmark che
  passano si testano comunque in conferma (il punto 5 non li esclude), ma l'esito negativo resta tale.
- SHAP: LightGBM con i parametri del Modulo C (`LGBM_PARAMS`, seme 0), stessi fold GroupKFold di Hi-Fi; SHAP e
  interazioni (TreeExplainer) calcolati sulle cellule lasciate fuori di ogni fold, poi media di |valore| su
  tutte le cellule; interazione di una coppia = somma dei due termini simmetrici. Si riportano le prime 10.
- Ordine Hi-Fi per il confronto con SHAP: L_zmax = U + R + S (e, accanto, S).
