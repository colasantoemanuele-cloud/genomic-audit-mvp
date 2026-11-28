# C2b — Dataset GEO con TCR aggiunti allo studio C2 (Modulo B)

Scritto il 2026-11-16 alle 20:19:33 CET, PRIMA di cercare e scaricare i dataset. Non si modifica dopo.
Motivo: dei 20 dataset CELLxGENE di C2 uno solo ha il TCR per cellula utilizzabile
(ca140407…, cellule T di cancro gastrico, 5 donatori, clone_id di scirpy in obs); un secondo
(0bf30b02…) ha solo la classe di espansione del clone, senza identificativo: non utilizzabile.
Su richiesta dell'utente (meno di 5 dataset con TCR) si aggiungono dataset GEO con VDJ.

## Inclusione (tutte)
- T1 tumore umano, scRNA-seq 10x con scTCR-seq (VDJ) della stessa cellula, pubblico su GEO.
- T2 per cellula: conteggi grezzi (o UMI) e un'annotazione degli autori che distingua CD4 e CD8.
- T3 contig VDJ per cellula (filtered_contig_annotations o equivalente con barcode, catena, CDR3 nt,
  UMI), oppure un identificativo di clone degli autori per cellula (usato con --clone-col, dichiarato).
- T4 almeno 5 pazienti con cellule T con TCR in due compartimenti (sangue, tumore, tessuto normale,
  linfonodo...). Riferimento: il sangue se ≥ 5 pazienti lo hanno insieme a un altro compartimento;
  altrimenti il tessuto non tumorale; giudicato: il tumore.
- T5 download ≤ 30 GB per dataset; spazio libero controllato prima.
- T6 non già usato (GSE278694, GSE200996, GSE253723 sono già nella tabella).
GSE139555 era «non eleggibile» per la validazione del Modulo B (CRITERI.md, che richiedeva il
sangue in ≥ 5 pazienti); qui la regola T4 ammette il tessuto normale come riferimento: è un criterio
diverso, scritto ora, e lo si dichiara. Si esaminano i candidati nell'ordine della ricerca (registrata
in ricerca/C2b_ricerca.md) e ci si ferma a 3 dataset eleggibili.

## Esecuzione (uguale per tutti, nessun parametro scelto sui risultati)
- Mappa etichette → CD4T/CD8T scritta da soli nomi prima di eseguire (MAIT, γδ, NKT, ciclanti,
  misti → esclusi), marcatori {"CD4T": ["CD4"], "CD8T": ["CD8A", "CD8B"]}.
- Modulo B con le opzioni di default (convenzioni per cellula e per clone), seme 0.
- Riportati: unità clone, unità in errore («cloni incoerenti»), tasso per clone e per cellula nel
  compartimento giudicato con IC, eccesso di discordanza. Nessun criterio di successo: descrittivo.
