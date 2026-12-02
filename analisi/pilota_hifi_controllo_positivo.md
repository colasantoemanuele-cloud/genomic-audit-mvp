# Pilota Hi-Fi: controllo positivo semi-sintetico sui mieloidi di GSE131907

Scritto il 2026-12-02 alle 12:46:17 CET, PRIMA di scegliere gli Hallmark, tarare β e calcolare qualunque replica.
Si sostituisce solo l'etichetta: le variabili sono quelle della v3 (`pilota_hifi_v3_sovrapposizione.md`).

## Decisi dal responsabile del progetto

- Dati: cellule mieloidi di GSE131907 della v3 (stesse 4.000 cellule, 10 pazienti, Hallmark disgiunti
  con `score_genes`, covariate tecniche in X). Si sostituisce SOLO l'etichetta.
- Etichette sintetiche:
  - sinergia: due Hallmark A e B con correlazione fra 0,3 e 0,7; y* = β·(A − B) + effetto paziente + rumore;
  - ridondanza: Hallmark C con correlazione ≥ 0,5 con almeno un altro; y* = β·C + effetto paziente + rumore;
  - unico: Hallmark D con |r| < 0,2 con tutti gli altri; y* = β·D + effetto paziente + rumore.
  A, B, C, D distinti e scelti prima di eseguire. y* binarizzato alla mediana entro paziente.
- Tre intensità di β, tarate perché l'AUC dell'etichetta rispetto al predittore vero sia circa 0,65, 0,75 e
  0,85. 10 repliche per intensità (rumore ed effetti paziente diversi).
- Ogni replica: pipeline e criteri identici al pilota (lpm, 10 estrazioni casuali, 95° percentile, ≥ 75%
  dei pazienti, IC 95%).
- Misure: potenza (quota di repliche in cui A e B passano per S, C per R, D per U); falsi positivi (quanti
  altri Hallmark passano per S, R, U; atteso ≤ 8); A e B l'uno nello z_max dell'altro.
- Lettura: potenza ≥ 80% all'intensità 0,75 → il metodo avrebbe visto una sinergia di forza paragonabile
  ai dati reali; < 50% → il risultato negativo del pilota non è informativo a quell'intensità.
- Se il tempo supera 4 ore ci si ferma dopo la prima intensità.

## Precisazioni operative [P]

- Correlazioni fra Hallmark: Pearson sulle 4.000 cellule, punteggi v3 (45 set valutati). Le covariate
  tecniche non contano per la scelta.
- Scelta (generatore numpy con seme 2026, in quest'ordine): A, B = una coppia estratta a caso fra quelle con
  0,3 ≤ r ≤ 0,7; C = estratto fra gli Hallmark diversi da A e B con r ≥ 0,5 con almeno un altro Hallmark;
  D = estratto fra gli Hallmark diversi da A, B, C con |r| < 0,2 con tutti gli altri 44. Se un insieme è
  vuoto, lo si dichiara e si sceglie il candidato più vicino alla regola (per D: il minimo del massimo |r|),
  segnalandolo come deviazione.
- Predittore vero standardizzato: P = z(A − B), z(C), z(D). y* = β·P + u_paziente + ε, con u ~ N(0, 1) per
  paziente ed ε ~ N(0, 1) per cellula. Nota: la binarizzazione alla mediana entro paziente rende l'etichetta
  indipendente dall'effetto paziente (lo si genera comunque, come richiesto).
- Taratura di β, per scenario e intensità, prima delle repliche e con semi diversi da esse: bisezione su β
  della media su 200 estrazioni dell'AUC (tutte le cellule insieme) dell'etichetta binaria rispetto a P;
  tolleranza 0,002.
- Repliche: seme [2026, scenario, intensità, replica]; i tre scenari sono corse separate, in tutto 90 corse.
- I punteggi dei set casuali (10 estrazioni, appaiati come nella v3) non dipendono da y: si calcolano una
  volta e si riusano; le 11 corse Hi-Fi di ogni replica si rifanno con la nuova etichetta.
- Esecuzione: `n_jobs=6` per Hi-Fi, due repliche alla volta (12 processi in tutto). I semi non dipendono
  dall'ordine, quindi i risultati non cambiano.
- Ordine delle intensità: 0,75, poi 0,65, poi 0,85. Se dopo la prima la stima del tempo totale supera 4
  ore, ci si ferma: la prima è quella su cui è definita la lettura.
- Potenza: «A e B» = entrambi passano per S nella stessa replica (si riportano anche A e B da soli).
  Falsi positivi: per ogni replica, numero di Hallmark diversi da quelli costruiti (A, B nella sinergia; C
  nella ridondanza; D nell'unico) che passano per S, R e U; si riportano media, massimo e quota di repliche
  con più di 8. z_max reciproco: quota di repliche con B nello z_max di A, e viceversa.
