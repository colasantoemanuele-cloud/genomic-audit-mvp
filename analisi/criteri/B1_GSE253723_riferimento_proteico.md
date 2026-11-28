# B1 — Modulo B contro un riferimento proteico (CITE-seq) su GSE253723

Scritto il 2026-11-16 alle 15:34 CET, PRIMA di scaricare qualsiasi file di dati di GSE253723
(sono stati letti solo la pagina di serie GEO e i filelist.txt). Non si modifica dopo. Ricerca
dei dataset: ~/genomic-audit-analisi/ricerca/B1_ricerca.md.

Dataset: GSE253723 (He JY et al., J Immunother Cancer 2024;12:e008628): sangue con CITE-seq + TCR
sulle stesse cellule (GSE253721), biopsie di colon con scRNA + TCR (GSE253720). Pazienti con
colite da inibitori dei checkpoint, colite ulcerosa e controlli sani; pool di più persone,
demultiplati dagli autori con freemuxlet/demuxlet.

Informazioni preliminari NON verificate: 4 pool di sangue, 6 pool di biopsia; file h5ad finali
degli autori (`*_Final.h5ad.gz`) e matrici raw + all_contig_annotations per pool.

## Codice e parametri congelati

- Strumento: copia di lavoro di genomic-audit 0.9.1 (master 1342eed) senza modifiche al Modulo B
  (core/tcr_validation.py, core/stats.py). Comando: `audit-sc tcr` con i default:
  margine 0,20 (`MIN_MARGIN_DEFAULT`), almeno 3 cellule del clone nel riferimento, almeno 5 pazienti
  per gli intervalli, pareggi esclusi, clone = CDR3 nucleotidica della TRB, convenzione `both`.
- Mappa dei marcatori: `{"CD4T": ["CD4"], "CD8T": ["CD8A", "CD8B"]}` (quella di GSE200996).
- Etichette: dalla colonna di annotazione degli autori; mappa etichetta → {CD4T, CD8T, escluso}
  scritta in ~/genomic-audit-analisi/b1/MAPPA_ETICHETTE.md dopo aver letto solo i nomi delle
  colonne e delle categorie (non i conteggi per clone, non le proteine, nessun risultato del modulo),
  PRIMA di eseguire il modulo. Cluster misti, ciclanti senza linea, MAIT, γδ, NKT, DN/DP → esclusi
  (tolti dall'h5ad prima del modulo, con il conteggio).
- File VDJ: se ci sono solo `all_contig_annotations`, si filtrano a `is_cell`, `high_confidence`,
  `productive` (equivalente a `filtered_contig_annotations`), regola dichiarata nello script.
- Chiamata proteica (fissata ora, senza guardare i dati): per ogni pool di sangue e per ciascun
  anticorpo CD4 e CD8 (CD8a; se esistono più cloni anticorpali di CD8 si usa CD8a), trasformazione
  CLR per anticorpo fra le cellule (log1p(x) − media di log1p sulle cellule del pool, come
  Seurat margin = 2) e mistura gaussiana a 2 componenti (sklearn GaussianMixture, seme 0); positiva
  = probabilità a posteriori della componente con media più alta > 0,5. Identità proteica della
  cellula: CD4+CD8− → CD4T; CD8+CD4− → CD8T; altrimenti ambigua (esclusa dai confronti).
  Identità proteica del clone nel sangue: stessa regola del modulo (almeno 3 cellule, frazioni di
  positive per CD4 e per CD8, margine ≥ 0,20), con le chiamate proteiche invece dei trascritti.

## Eleggibilità (se una manca: non eleggibile, si riporta e si passa all'alternativa del punto 4)

- E1. Almeno 5 pazienti hanno sia cellule T di sangue con CITE-seq e TCR sia cellule T di biopsia
  con TCR, con lo stesso identificativo di paziente nei metadati degli autori.
- E2. Il pannello del sangue contiene anticorpi per CD4 e per CD8.
- E3. Matrici RNA con conteggi grezzi interi per i geni della mappa dei marcatori.
- E4. Almeno il 50% delle cellule T etichettate ha un TCR produttivo abbinato (per compartimento).

## Analisi e criteri di successo (una sola esecuzione del modulo per direzione)

- P1 (principale, uso standard: riferimento = sangue, giudicata = biopsia). Per le cellule di
  biopsia segnalate come discordanti (`audit_label_vs_reference == True`) il cui clone ha
  un'identità proteica nel sangue, frazione in cui l'identità proteica del clone coincide con
  l'identità di riferimento del modulo (la segnalazione è confermata dalla proteina).
  **Successo se ≥ 0,80** con almeno 20 cellule segnalate valutabili; con meno di 20: «non
  valutabile». Riportati anche i cloni (non solo le cellule).
- P1b. Accordo fra identità di riferimento del modulo (trascritti) e identità proteica del clone,
  sui cloni con entrambe: **successo se accordo ≥ 0,90** (con almeno 30 cloni).
- P2 (secondaria, riferimento = biopsia, giudicato = sangue: le cellule segnalate hanno la
  proteina). Fra le cellule di sangue segnalate con identità proteica non ambigua, frazione in cui
  la proteina contraddice l'etichetta assegnata (conferma della segnalazione), confrontata con la
  stessa frazione fra le cellule non segnalate. **Successo se la frazione fra le segnalate è ≥ 0,50
  e maggiore di quella fra le non segnalate (test esatto di Fisher unilaterale, p < 0,05)**, con
  almeno 20 cellule segnalate valutabili; altrimenti «non valutabile».
- P3 (implementazione indipendente). Uno script che non importa nulla da core/ ricalcola, dai soli
  METODI §4, le identità di riferimento dei cloni e i flag per cellula di P1. **Successo se i flag
  coincidono per tutte le cellule** (stesso numero di True, False e NA).
- Descrittivi (senza soglia): tassi d'errore per cellula e per clone con intervallo; per i cloni
  in disaccordo, gli anticorpi coinvolti; quante cellule segnalate sono doppie positive o doppie
  negative alla proteina.

Interpretazione dichiarata in anticipo: la proteina è misurata nel sangue; nella direzione P1 è un
riferimento a livello di clone e vale sotto la stessa ipotesi del modulo (stesso clone, stessa
linea). Le etichette del sangue degli autori possono essere state fatte usando le proteine: P2 lo
deve dichiarare se i Metodi lo dicono.
