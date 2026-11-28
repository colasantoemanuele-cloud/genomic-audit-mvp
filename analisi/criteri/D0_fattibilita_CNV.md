# D0 — Prova di fattibilità del Modulo D (CNV): le maligne si separano dalle non maligne?

Scritto il 2026-11-17 alle 13:22:57 CET, prima di qualunque calcolo CNV. Non si modifica dopo.

## Dati (sviluppo)
GSE131907 (Kim 2020, polmone), già costruito (dati/GSE131907/GSE131907.h5ad, conteggi grezzi).
- Maligne: Cell_subtype «Malignant cells» (campioni tL/B, mLN, mBrain).
- Non maligne: epiteliali AT1, AT2, Ciliated, Club (polmone normale nLung).
- Esclusi da D0: tS1/tS2/tS3 (epiteliali del tumore precoce, malignità non dichiarata dagli autori), Undetermined.
- Riferimento diploide per paziente: T lymphocytes, B lymphocytes, NK cells, Myeloid cells, MAST cells,
  Fibroblasts, Endothelial cells dello stesso paziente (scelti per tipo cellulare, senza l'etichetta di malignità).
- Sottocampione (seme 0): 6 pazienti con maligne e 6 con epiteliali normali (quelli con più cellule della classe),
  al più 300 cellule epiteliali e 300 di riferimento per paziente.
- Limite noto, dichiarato: gli autori hanno definito «Malignant cells» anche con inferCNV, quindi l'accordo è in
  parte circolare; D0 serve solo a verificare che il metodo funzioni, non lo valida.

## Metodo
infercnvpy 0.6.1 (ambiente pdac), un'esecuzione per paziente con il riferimento del paziente; log-normalizzazione
(CPM 1e4, log1p) sulle cellule del paziente; coordinate dei geni Ensembl 116 (tabella del progetto pdac-ml),
solo cromosomi 1-22; window_size 100, step 10, dynamic_threshold 1.5 (default di infercnvpy). Punteggio CNV per
cellula = media del valore assoluto della matrice CNV.

## Criterio di successo (fissato ora)
AUC del punteggio CNV maligne contro non maligne (epiteliali), cellule di tutti i pazienti insieme, **≥ 0,80**,
e mediana del punteggio delle maligne sopra la mediana delle non maligne in ogni paziente con maligne quando
confrontata con la mediana delle non maligne di tutti i pazienti. Se fallisce: risultato negativo, parte 2 chiusa.
Si riporta anche l'AUC delle cellule di riferimento contro le non maligne (controllo: deve essere vicina a 0,5).
