# Pilota Hi-Fi v3 su GSE131907: controllo dei geni condivisi fra Hallmark

Scritto il 2026-12-02 alle 11:13:50 CET, PRIMA di ricalcolare i punteggi. Analisi ESPLORATIVA: decisa dopo aver
visto i risultati della v2 (`pilota_hifi_v2_criteri.md`).

## Decisi dal responsabile del progetto

- I 50 Hallmark si ricalcolano escludendo i geni presenti in più di un Hallmark: i set diventano
  disgiunti. I set che scendono sotto 10 geni misurati si escludono e si riportano.
- Punteggio (`scanpy.tl.score_genes`), covariate tecniche, cellule, seme, controlli casuali (10
  estrazioni, appaiati ai nuovi set) e criteri identici alla v2.
- Esito per tipo cellulare e punteggio: se N scende a ≤ 8, la sinergia (o ridondanza) della v2 è
  attribuita alla sovrapposizione dei geni.
- Si riportano la sovrapposizione media fra coppie di Hallmark (indice di Jaccard) e se le coppie
  sinergiche della v2 avevano sovrapposizione più alta delle altre.

## Precisazioni operative [P]

- «Presente in più di un Hallmark»: secondo i 50 set di MSigDB v2025.1.Hs, prima di ogni filtro sui geni
  misurati (4.384 geni distinti in tutto). Poi lo stesso filtro della v2 (geni espressi in almeno l'1% delle
  cellule analizzate) e il minimo di 10 geni.
- I geni rimossi restano nel serbatoio dei geni di controllo di `score_genes`, come tutti i geni misurati.
- Set casuali: stessa regola e stessi semi (estrazione k, seme k), appaiati gene per gene ai nuovi set; si
  pescano fra i geni che non stanno in nessun Hallmark originale (geni condivisi compresi), con lo stesso
  ripiego della v2.
- Se un tipo e punteggio ha N > 8 nella v2 e N ≤ 8 nella v3: «attribuito alla sovrapposizione». Se ha N > 8
  in entrambe: «non attribuito». Se N ≤ 8 già nella v2: nulla da attribuire, si riporta solo N.
- Jaccard calcolato sui set completi di MSigDB (non filtrati), su tutte le 1.225 coppie non ordinate.
- Coppie sinergiche della v2: per ogni Hallmark che passa per S nella v2, le coppie (Hallmark, partner
  in z_max) con un partner Hallmark (le covariate tecniche si ignorano), senza ripetizioni, per tipo
  cellulare. Confronto descrittivo con le altre coppie: mediane, medie e quota con Jaccard > 0; si
  aggiunge un test di Mann-Whitney unilaterale, solo indicativo, perché le coppie non sono indipendenti.
- Gli Hallmark esclusi in v3 non possono passare; si dichiara se fra loro ce n'erano di passati in v2.
