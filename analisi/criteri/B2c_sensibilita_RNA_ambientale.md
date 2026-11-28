# B2c — Sensibilità dell'arricchimento all'RNA ambientale (POST HOC, dichiarata)

Scritto il 2026-11-16 alle 20:26:26 CET, dopo aver visto i geni stabili dei linfociti T (B2b:
IGKC, IGHA1, IGHG*, IGLC*, SFTPC, SCGB1A1 fra i primi) e PRIMA di vedere quelli di mieloidi ed
epiteliali e prima di calcolare questa analisi. Non si modifica dopo.

Ipotesi: nel confronto tumore/normale, geni molto espressi da altri tipi cellulari del tessuto
(plasmacellule nel tumore, epitelio alveolare nel normale, eritrociti) entrano nelle cellule come RNA
ambientale o doppietti e separano i tessuti senza dire nulla del tipo cellulare analizzato.

Lista dei geni «a rischio ambientale» fissata ora, per prefisso o nome, indipendente dal tipo cellulare:
- immunoglobuline: IGH*, IGK*, IGL*, JCHAIN, MZB1;
- epitelio polmonare: SFTP*, SCGB*, NAPSA, AGER;
- eritrociti: HBA*, HBB, HBD, HBM;
- mitocondriali: MT-*;
- piastrine: PPBP, PF4.

Analisi (per T, mieloidi, epiteliali di B2b; per gli epiteliali si tolgono solo IG*, JCHAIN, MZB1,
HB*, MT-*, PPBP, PF4, non i geni epiteliali, che lì sono propri del tipo cellulare):
1. quanti geni stabili sono nella lista e la loro quota dell'importanza totale dei geni stabili;
2. arricchimento ripetuto con le stesse regole del modulo (ipergeometrico, universo = 2.000 geni meno
   quelli della lista, FDR BH per collezione, 5-500 geni) sui geni stabili non in lista;
3. gene set con FDR < 0,05 che restano e che spariscono.
Nessun criterio di successo; nessuna rianalisi della porta né dell'importanza. Lo strumento non viene
modificato da questa analisi; un controllo dell'RNA ambientale nel report è un miglioramento futuro.
