# Pilota Hi-Fi v2 su GSE131907: punteggio con geni di controllo e covariate tecniche

Scritto il 2026-12-02 alle 10:40:42 CET, PRIMA di calcolare il nuovo punteggio e di ripetere Hi-Fi.

**L'analisi su GSE131907 è ESPLORATIVA**: punteggio e covariate sono decisi dopo aver visto i risultati del
pilota (`pilota_hifi_criteri.md`, `pilota_hifi_emendamento.md`) e del controllo tecnico
(`pilota_hifi_controllo_tecnico.md`, dove la media di z-score correlava 0.4–0.8 con la profondità). Un
risultato qui non è una conferma: lo diventa solo in una coorte indipendente.

## Decisi dal responsabile del progetto

- Punteggio: metodo di `scanpy.tl.score_genes` (geni di controllo per classe di espressione), sui conteggi
  normalizzati a 10.000 per cellula e log1p.
- Requisito: mediana entro paziente di |Spearman| con log dei conteggi totali e log dei geni rilevati
  ≤ 0.2 per la maggior parte degli Hallmark. Si riporta la tabella; se il requisito non è soddisfatto lo si
  dice e si prosegue comunque.
- Le 3 variabili tecniche (log conteggi, log geni, percentuale mitocondriale; definite come nel controllo
  tecnico) sono sempre in X come covariate, ma non contano in N e non sono risultati.
- Stessi criteri (tre criteri per U, R, S; soglia di risultato negativo N ≤ 8), stessi controlli casuali
  (10 estrazioni di 50 set appaiati, punteggio ricalcolato nello stesso modo), stesse cellule, stesso seme.
- Tipi: T, mieloidi, epiteliali. Si riportano N per U, R, S e gli Hallmark che passano, con i partner.

## Precisazioni operative [P]

- `scanpy.tl.score_genes` con i parametri di default (`ctrl_size=50`, `n_bins=25`, `random_state=0`,
  `use_raw=False`), chiamato su un AnnData con le sole cellule analizzate di un tipo e i soli geni espressi
  in almeno l'1% di esse (come prima): questi geni sono sia l'universo dei set sia il serbatoio dei
  controlli. Un set con meno di 10 geni si esclude con il suo casuale, e si dichiara.
- «Maggior parte» = più di metà dei Hallmark valutati, separatamente per log conteggi e log geni e per
  tipo cellulare. Mediana sui 10 pazienti di |Spearman| calcolato entro paziente.
- Set casuali: gli stessi set appaiati del pilota (estrazione k con seme k, stessa regola), punteggiati con
  `score_genes`. Le covariate tecniche sono in X anche nelle corse casuali; le soglie usano solo i valori
  dei set casuali (500, o 10 × il numero di set valutati).
- Partner: z_max per S, z_min per U e R; si segnala se contengono una covariata tecnica.
- Versione di scanpy annotata nell'output; scanpy si usa in un ambiente separato, non nel progetto.

## Conferma (GSE253013)

Si fa solo se la verifica preliminare dà: tecnologia 10x, almeno 5 pazienti con tumore e polmone normale
su tessuto intero, mieloidi e cellule epiteliali o tumorali nell'annotazione degli autori. Si testano solo
gli Hallmark passati qui, nello stesso tipo cellulare e con lo stesso punteggio, con gli stessi criteri e
le stesse precisazioni dell'emendamento del pilota (200 cellule per paziente e condizione, almeno 20
cellule per condizione, ≥ 5 pazienti utilizzabili). Le covariate tecniche sono in X anche lì.
