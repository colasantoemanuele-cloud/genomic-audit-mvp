# Parte 1 — ricerca di dataset con RNA + CITE-seq (CD4, CD8) + scTCR-seq nel tessuto e sangue degli stessi pazienti (≥5)
Eseguita il 2026-11-17 13:18-13:22 (tetto 2 h). Fonti: GEO E-utilities (query: CITE-seq/ADT/antibody-derived
AND TCR AND tumor AND PBMC/blood, Homo sapiens, GSE: 80 serie, file candidati.tsv), ricerche web, PMC.

| Dataset | Esito | Motivo |
|---|---|---|
| GSE154826 (Leader 2021, NSCLC) | escluso | ADT e TCR in librerie diverse; solo 2 pazienti con entrambi e non sulle stesse cellule; nessun sangue |
| GSE287301 (HNSCC, 28 pazienti) | escluso | CITE-seq+TCR solo sul tumore; TCR del sangue in serie separata (non a cellula singola con RNA) |
| Lucca 2021 JEM (melanoma, 11 pazienti, CITE-seq+TCR tumore e sangue) | escluso | dati in dbGaP ad accesso controllato (phs002289) |
| GSE267552 (Burn 2026, seno) | escluso | etichette degli autori solo sottotipi CD8 (TEM/TRM/TEX…), nessuna etichetta CD4/CD8; sangue da donne sane, non dagli stessi pazienti; riferimento possibile solo tessuto peri-tumorale (5 pazienti) |
| GSE309625 (Burn 2026, fegato) | escluso | depositato solo un oggetto con le CD8 filtrate |
| GSE309444 | escluso | solo espressione e hashtag |
| GSE307831 (HCC Treg) | escluso | solo Treg CD4 |
| GSE278692, GSE295704, Nat Commun 2026 NSCLC | esclusi | solo CD8 |
| GSE171811 (CTCL) | escluso | cellule T maligne clonali (linfoma), non un'annotazione da verificare |
| GSE293860 (vescica), GSE148190 (melanoma) | esclusi | nessun CITE-seq |
| hum0521 (utero) | escluso | accesso controllato, nessun sangue indicato |
| Krishna 2021 (ccRCC) | escluso | nessun CITE-seq dichiarato; nella versione CELLxGENE niente TCR né ADT |
| GSE253723 (He 2024, già usato in B1) | già usato | proteina solo nel sangue |

Esito: **nessun dataset eleggibile trovato entro il tetto**. Il controllo positivo con proteine nel tessuto resta da
fare (punto aperto già dichiarato nel README).
