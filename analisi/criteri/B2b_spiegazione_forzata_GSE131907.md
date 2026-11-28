# B2b — Spiegazione forzata sul caso clinico GSE131907 (analisi POST HOC, dichiarata)

Scritto il 2026-11-16 alle 19:44:04 CET, DOPO aver visto che la porta del Modulo C è chiusa
in tutti gli 8 tipi cellulari del caso tumore contro normale (risultati/B2/caso_GSE131907/tabella.json).
Non si modifica dopo.

Perché: la domanda del gruppo IRCCS riguarda i pathway che caratterizzano le classificazioni. La
porta chiusa dice che un modello non lineare non aggiunge nulla di misurabile alla logistica; resta
descrivere quali geni e gene set il modello usa per separare tumore e normale. Questo NON è il caso
pre-registrato (che si ferma alla porta chiusa) ed è etichettato come post hoc in ogni output.

Regola di scelta (non dipende dai risultati della porta): i 3 tipi cellulari con più cellule nei
campioni tLung/nLung: T lymphocytes (29.659), Myeloid cells (25.466), Epithelial cells (10.973).
Stessi pazienti (≥ 20 cellule), stessi parametri del modulo (criteri/B2_moduloC_GSE131907.md),
--forza-spiegazione, seme 0. Nessun parametro cambiato.

Nessun criterio di successo. Si riportano: geni stabili, gene set con FDR < 0,05 per collezione,
prime 10 coppie SHAP e chiusura. La chiusura con la porta chiusa ha un denominatore piccolo (Δ < 0,03)
e non è interpretabile: si riporta solo per completezza.
Controllo di specificità descrittivo (dichiarato ora): si conta quanti gene set con FDR < 0,05 sono
comuni ai tre tipi cellulari (firma di tessuto/ambiente condivisa, es. risposta allo stress o
interferone) e quanti sono specifici di uno solo.
