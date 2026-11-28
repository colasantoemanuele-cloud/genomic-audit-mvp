# Mappa Cell_subtype → classe del controllo positivo (GSE131907)

Scritta il 2026-11-16 leggendo SOLO i nomi delle categorie di `Cell_subtype` (lista completa
stampata con value_counts sull'intero dataset), prima di eseguire il Modulo C. Regola dei
criteri B2: misti, MAIT, γδ, NKT, ciclanti → esclusi.

- CD4: Naive CD4+ T; CD4+ Th; Treg; Exhausted Tfh
- CD8: Naive CD8+ T; Cytotoxic CD8+ T; Exhausted CD8+ T; CD8 low T
- NK: NK
- Esclusi: CD8+/CD4+ Mixed Th (misto); Undetermined; tutte le categorie non T/NK.

Nota: «CD8 low T» è tenuto fra le CD8 perché il nome indica la linea CD8 (bassa espressione di
CD8), non una popolazione mista; è una scelta dichiarata qui, non verificata sui dati.
