# C2 — Studio su dataset pubblici: criteri di inclusione e analisi (scritti prima della selezione e dei download)

Scritto il 2026-11-16 alle 16:29 CET. Catalogo: API pubblica di CELLxGENE Discover
(https://api.cellxgene.cziscience.com/curation/v1/datasets, scaricato il 2026-11-16, 2.295 dataset),
scelto perché tutti i dataset hanno lo stesso schema (donor_id, cell_type, tissue, disease, assay,
conteggi grezzi): lo stesso script vale per tutti. Non si modifica dopo.

## Inclusione (dai soli metadati del catalogo)
- I1 organismo Homo sapiens; nessun dato spaziale.
- I2 almeno una malattia neoplastica maligna (etichetta che contiene: carcinoma, cancer, melanoma,
  adenocarcinoma, glioblastoma, glioma, neoplasm, tumor, lymphoma, leukemia, myeloma, sarcoma,
  blastoma, mesothelioma).
- I3 almeno 5 donatori (donor_id).
- I4 solo saggi 10x (etichetta che inizia con «10x»).
- I5 fra 10.000 e 300.000 cellule; file H5AD ≤ 4 GB.
- I6 dati primari: primary_cell_count / cell_count ≥ 0,9 (esclude le ricomposizioni di atlanti).
- I7 un solo dataset per collezione (quello con più donatori; a parità, più cellule).
- Scelta: fra le collezioni eleggibili, 20 estratte a caso con seme 0 (numpy default_rng(0)),
  nell'ordine dell'identificativo di collezione. Si aggiungono i 6 dataset GEO locali già usati
  (GSE278694, GSE200996, GSE125449, GSE144735, GSE132465, GSE131907): totale 26.
- Esclusione dopo il download (riportata con il motivo): conteggi non interi in X e in raw.X; meno di 5
  donatori dopo aver tolto le cellule senza donatore o tipo cellulare; meno di 2 classi utilizzabili.

## Analisi (default dello strumento, seme 0)
- Disegno: tabella delle combinazioni distinte di donor_id, tissue, disease, assay, suspension_type
  (più la colonna del campione se esiste fra sample, sample_id, sample_uuid, library_id, in
  quest'ordine, dichiarata come library). Confronti richiesti automaticamente, se i livelli esistono:
  disease normale contro la malattia neoplastica più frequente; i due saggi più frequenti; cell
  contro nucleus; i due tessuti più frequenti. Si riporta per dataset il numero di confronti «non
  stimabili» sul totale richiesto.
- Modulo A (`--rapido`, come la CLI): target cell_type degli autori, tenendo le classi presenti in
  almeno 2 donatori e con almeno 20 cellule; divario e macro-F1 per paziente. Si riporta il divario
  mediano fra i dataset e quanti superano +0,05.
- Modulo B: solo dove c'è il TCR (GSE278694, GSE200996, e GSE253723 come dataset non tumorale,
  riportato a parte): unità per clone e quante in errore (cloni incoerenti).
- Modulo C: non eseguito su tutti i dataset (costo: LeaveOneGroupOut con LightGBM su 2.000 geni);
  eseguito solo nelle analisi B2. Dichiarato.
- Nessun criterio di successo: è uno studio descrittivo. Tempi e memoria per dataset riportati.
