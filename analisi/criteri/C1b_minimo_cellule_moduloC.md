# C1b — Minimo di cellule per paziente del Modulo C (derivazione e conferma con semi nuovi)

Scritto il 2026-11-16 alle 20:19:58 CET, DOPO lo studio C1 (porta aperta sotto il nullo 0,2-0,3
con 50 cellule/paziente, fuori banda; 0,0-0,1 con 200) e PRIMA delle esecuzioni qui descritte.
Richiesto dall'utente. Non si modifica dopo.

## Derivazione (semi 0-9, come C1)
- Griglia aggiuntiva sotto il nullo (XOR, effetto 0): 100 e 150 cellule/paziente; 8, 12, 20 pazienti;
  10 repliche; stesse funzioni della porta di C1 (script/C1_calibrazione.py, modo C).
- Densità candidate: 50, 100, 150, 200 (50 e 200 da C1). **Minimo M = la più piccola densità con porta
  aperta sotto il nullo ≤ 0,10 in tutte e tre le numerosità** (stessa banda di C1).

## Conferma (semi nuovi 1000-1049)
- Densità M; nullo (XOR, effetto 0); 8, 12, 20 pazienti; 50 repliche per cella.
- **Superata se la porta aperta sotto il nullo è ≤ 0,10 in ogni cella.** Si riporta anche
  l'intervallo di Wilson al 95%.
- Sensibilità a M (XOR effetto 2, semi 1000-1009): riportata senza banda.
- Se la conferma fallisce: lo si riporta; si prova la densità successiva della lista (dichiarato) con
  semi 2000-2049; con 200 che fallisce, il minimo resta non determinato.

## Regola nello strumento
- I pazienti con meno di M cellule nei dati analizzati sono esclusi dal Modulo C (dichiarato, con il
  loro numero); il modulo parte solo se restano ≥ 8 pazienti. Valore di default della costante
  MIN_CELLS_PER_PATIENT = M; modificabile dall'utente da riga di comando, e il report lo dichiara.
- Limite: nei dati sintetici le due classi sono bilanciate dentro ogni paziente; con classi
  sbilanciate il minimo è necessario, non sufficiente.

## Verifica sui dati reali
- Per GSE278694 (controllo CD4/CD8/NK) e GSE131907 (caso tumore/normale, per tipo cellulare): numero
  di pazienti con ≥ M cellule nei dati analizzati. Se scende sotto 8 il modulo non sarebbe partito:
  lo si riporta all'utente, senza rieseguire (le esecuzioni già fatte restano come sono).
