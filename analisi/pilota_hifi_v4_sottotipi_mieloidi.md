# Pilota Hi-Fi v4 su GSE131907: sottotipi mieloidi come covariate

Scritto il 2026-12-02 alle 12:20:58 CET, PRIMA di contare i sottotipi mieloidi e di ripetere Hi-Fi. Analisi
ESPLORATIVA: decisa dopo aver visto i risultati della v3 (`pilota_hifi_v3_sovrapposizione.md`).

## Decisi dal responsabile del progetto

- Sottotipo mieloide annotato dagli autori di GSE131907 (colonna `Cell_subtype` dell'annotazione per
  cellula). Si riporta la composizione per paziente e condizione (tumore/normale).
- Si ripete la v3 dei mieloidi (set disgiunti, stesse cellule, seme, controlli casuali, covariate
  tecniche) aggiungendo in X gli indicatori dei sottotipi come covariate, che non contano in N.
- Esito: se N per S scende a ≤ 8 (v3: 12), la sinergia residua dei mieloidi è attribuita alla composizione
  in sottotipi. Altrimenti non è attribuita.

## Precisazioni operative [P]

- Le categorie sono quelle di `Cell_subtype` fra le 4.000 cellule mieloidi analizzate (stesso
  sottocampione); un valore mancante è una categoria a sé («NA»).
- Le categorie con meno dell'1% delle cellule analizzate (meno di 40) si uniscono in «altro». Indicatori 0/1
  per tutte le categorie tranne la più frequente (riferimento, omessa per evitare la collinearità con
  l'intercetta).
- Se un indicatore ha quota di varianza entro paziente sotto l'1% (controllo di `hifi`), lo si unisce ad
  «altro»; se «altro» non lo supera ancora, lo si esclude. Ogni unione o esclusione si dichiara.
- Indicatori e covariate tecniche sono in X anche nelle 10 corse casuali; le soglie usano solo i set
  casuali. Gli indicatori sono candidati per z come le altre variabili.
- Partner: z_max per S, z_min per U e R. Si segnalano [cov] se fra i partner c'è una covariata tecnica e
  [sottotipo] se c'è un indicatore di sottotipo.
- Composizione riportata due volte: su tutte le cellule mieloidi dei 10 pazienti e sulle 4.000 analizzate.
