# Pilota Hi-Fi su GSE131907 (tumore contro polmone normale): criteri

Scritto il 2026-12-01 alle 20:55:44 CET, PRIMA di qualsiasi calcolo: nessun valore di espressione
letto, nessun punteggio calcolato. Letti solo: annotazione per cellula e tabella dei campioni (conte).
Codice: `core/hifi.py` del commit 3835b14, più l'eventuale opzione `n_jobs` (stessi punteggi).
Non si modifica dopo aver visto i risultati; ogni deviazione si dichiara con data e motivo.
Le voci marcate [P] sono precisazioni di chi ha scritto il file, non date dalla richiesta: da approvare
prima dell'esecuzione.

Non è un dataset vergine: GSE131907 è già stato usato nel progetto (disegno, Modulo C: criteri
`B2_*`). Il pilota è ESPLORATIVO e non conferma nulla senza una coorte indipendente.

## Dati

- GEO GSE131907: matrice UMI grezza e annotazione per cellula. Paziente da
  `validation_esterna/results/GSE131907_samples.csv`.
- Tumore = `tLung` (1); normale = `nLung` (0). [P] Esclusi linfonodi, metastasi, versamenti e `tL/B`.
- Pazienti con entrambe le condizioni: 10 (P0006, P0008, P0009, P0018, P0019, P0020, P0028, P0030,
  P0031, P0034), un campione per condizione ciascuno.
- [P] Tipi cellulari da `Cell_type` (come in B2): T = `T lymphocytes`, mieloidi = `Myeloid cells`,
  epiteliali = `Epithelial cells`. Tre analisi separate, nessuna combinazione fra loro.
- Sottocampione: 200 cellule per paziente e condizione, senza reinserimento, seme 0; se sono meno si
  usano tutte e si dichiara. T 4.000 cellule, mieloidi 4.000, epiteliali 3.658 (1.706 tumore, 1.952
  normale): sotto 200 solo fra le epiteliali P0006 normale (178) e tumore (145), P0008 tumore (42),
  P0009 tumore (119), P0019 normale (174).

## Variabili

- 50 Hallmark di MSigDB v2025.1.Hs, già nel repository (`core/data/gene_sets/`).
- [P] Per tipo cellulare, sulle sole cellule sottocampionate e senza usare le etichette: log1p dei
  conteggi scalati a 10.000 per cellula (totale su tutti i geni); tenuti i geni espressi in almeno l'1%
  delle cellule; z-score per gene, tagliato a ±10; punteggio = media degli z sui geni del set.
  Un set con meno di 10 geni tenuti si esclude, con il suo set casuale, e si dichiara.
- Hi-Fi: `task="lpm"`, gruppi = paziente (GroupKFold a 5 fold, 2 pazienti per fold), default del
  modulo (baseline oof, 100 surrogati entro paziente, seme 0, nessun limite su z). Nessuno SHAP.
- Variabili con quota di varianza entro paziente sotto l'1%: escluse ed elencate.

## Controllo negativo

- 50 set casuali, uno per Hallmark, con lo stesso numero di geni tenuti.
- [P] Appaiamento gene per gene: geni tenuti divisi in 25 classi (quantili) di espressione media; ogni
  gene del Hallmark è sostituito con uno della stessa classe, senza ripetizioni nel set, fra i geni che non
  stanno in nessun Hallmark; se nella classe non bastano, fra quelli non nel Hallmark corrispondente
  (si dichiara quante volte). Seme 1.
- Stessa procedura, stesse cellule, stessi fold, in una corsa separata: i set casuali sono candidati per z
  solo fra loro. [P] Una sola estrazione.

## Variabile «sinergica» (tutti e tre i criteri)

1. S globale sopra il 95° percentile (`numpy.percentile`) delle 50 S dei set casuali dello stesso tipo
   cellulare.
2. S locale media positiva in almeno il 75% dei pazienti, cioè 8 su 10 (media delle S_i delle cellule del
   paziente, entrambe le condizioni).
3. Intervallo t al 95% delle 10 medie per paziente (9 gradi di libertà) che esclude zero, [P] dal lato
   positivo.

Stessi criteri, con R e U al posto di S, per «ridondante» e «unica». Una variabile può soddisfarne più di
uno. Per ogni sinergica si riportano i partner in z_max (nell'ordine di ingresso), per ogni ridondante e
unica quelli in z_min.

## Che cosa conta come risultato negativo [P]

Per ogni tipo cellulare e punteggio (9 combinazioni), N = numero di Hallmark che soddisfano i tre criteri:

- **Negativo:** N ≤ 8. Se Hallmark e set casuali fossero scambiabili, quelli sopra il 95° percentile dei
  casuali (cioè sopra il terzo valore casuale più alto) sarebbero in media circa 3, e 8 o più capiterebbero
  circa nel 5% dei casi (9 o più: circa 3%). I nomi si elencano come descrizione, senza interpretarli.
- **Sopra il caso:** N ≥ 9. Resta esplorativo. Nessuna correzione per le 9 combinazioni: con 9
  combinazioni una sopra il caso è poco sorprendente.
- **Non interpretabile:** nel tipo cellulare la lpm con tutti i Hallmark ha errore fuori campione non minore
  della baseline, oppure la procedura si ferma con un errore.
- **Pilota negativo:** nessuna combinazione per S sopra il caso nei tre tipi cellulari. È un esito valido e
  si riporta. Non si cambiano soglie, semi, punteggi o set casuali per cercarne un altro.

Si riportano sempre tutte le variabili, anche quelle che non soddisfano i criteri, e quanti set casuali
soddisfano i criteri 2 e 3.

## Analisi di sensibilità (non decide l'esito)

`logistic_sensitivity` sugli z di lpm: correlazione di Spearman di U, R, S con lpm.

## Limiti noti prima di calcolare

- Condizione e campione coincidono dentro ogni paziente: differenze tecniche fra campioni (profondità,
  RNA ambientale, dissociazione) non sono separabili dal tumore.
- Epiteliali: le cellule normali sono AT1, AT2, ciliate e club, quelle tumorali in gran parte maligne. Il
  confronto è soprattutto fra identità cellulari.
- z_min e z_max sono scelti sugli stessi dati su cui si misurano: R e S globali sono ottimistici. Lo stesso
  vale per i set casuali, che sono il confronto.
- I geni di un Hallmark sono coespressi, quelli casuali no: un Hallmark può avere punteggi più alti
  perché ha più segnale, non per una sinergia. Un «sopra il caso» non dimostra un meccanismo.
- Hallmark con geni in comune sono in parte ridondanti per costruzione.
- Le medie per paziente vengono da modelli con training in comune: l'intervallo t è approssimato. Con 10
  pazienti la potenza è bassa.
- Punteggi lineari (lpm): interazioni moltiplicative non compaiono in S.
