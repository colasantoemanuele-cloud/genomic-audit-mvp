# L1 — Convergenza di lbfgs nel Modulo A (40 classi) e decisione sul codice

Scritto il 2026-11-16 alle 20:34:23 CET, PRIMA di eseguire il controllo. Non si modifica dopo.
Richiesto dall'utente prima di riprendere C2.

Domanda: le differenze fra lo strumento e la stessa pipeline scritta a mano (M1) — fino a 0,012 per
fold su GSE144735 (40 classi), ≤ 0,0012 su GSE125449 — vengono da lbfgs che si ferma a max_iter=1000
senza convergere? E la mancata convergenza cambia i risultati del Modulo A?

Dati: GSE144735 (Cell_subtype, 6 pazienti, 40 classi) e GSE125449 (Type, 19 pazienti) — gli stessi
della Fase A. Fold: quelli dello strumento (StratifiedGroupKFold e StratifiedKFold, seme 0, limite
20.000 cellule per fold).

Esecuzione per ogni fold, split per paziente e casuale:
- pipeline dello strumento (core.leakage_audit._pipeline + _reference_model) con max_iter 1000
  (attuale) e 10000; registrati n_iter_, convergenza (n_iter_ < max_iter), macro-F1 dello strumento;
- M1 (script/A_moduloA_confronto.py, stessa pipeline scritta a mano) con max_iter 10000;
- determinismo: lo strumento con max_iter 1000 eseguito in un solo processo e in processi joblib
  separati (come nel codice) deve dare gli stessi numeri.

Decisione (fissata ora):
- **Nessun cambiamento** se in ogni fold |F1(10000) − F1(1000)| ≤ 0,005 e, per dataset,
  |divario(10000) − divario(1000)| ≤ 0,005: max_iter resta 1000, la mancata convergenza resta
  dichiarata nell'output come oggi.
- **Altrimenti** max_iter del riferimento passa a 10000 (se converge ovunque; altrimenti si dichiara
  il fold che non converge), si rieseguono le parti della Fase A che usano il Modulo A e lo si
  dichiara; C2 parte solo dopo, con il codice nuovo.
- Ipotesi «la differenza strumento/M1 viene dalla convergenza» confermata se con max_iter 10000, nei
  fold che convergono, |F1(strumento) − F1(M1)| ≤ 0,001.
