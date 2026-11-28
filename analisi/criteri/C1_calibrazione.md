# C1 — Studio di calibrazione su dati sintetici (Moduli A, B, C)

Scritto il 2026-11-16 prima di eseguire lo studio. Non si modifica dopo. Codice: copia di lavoro
0.10.0 (Modulo C e modifiche del Modulo B di questa sessione). Generatori in core/synthetic.py.

## Griglia
- Pazienti: 3, 5, 8, 12, 20. Cellule per paziente: 50 e 200 (Modulo B: cellule per clone 3-10
  oppure 3-30, 15 cloni per paziente). Repliche: A 20, B 50, C 10 per cella della griglia; semi 0..R-1.
- Modulo A (`make_leakage_dataset`, 200 geni, `benchmark=False`): effetto = forza dell'impronta per
  paziente ∈ {0 (nullo), 1,0, 2,5}; segnalazione = divario > +0,05 (soglia dello strumento).
- Modulo B (`make_tcr_validation_dataset`, PBMC + Tumor): effetto = `injected_excess` ∈ {0 (nullo),
  0,10, 0,35}; segnalazione = intervallo dell'eccesso pesato interamente sopra 0; si registra anche
  l'eccesso a pesi uguali e il tasso per clone. Sotto 5 pazienti nessun intervallo (atteso).
- Modulo C (`make_interaction_dataset`, 200 geni): XOR con effetto ∈ {0 (nullo), 1,0, 2,0} e additivo
  con effetto ∈ {1,0, 2,0}; segnalazione = porta aperta (funzioni della porta dello strumento:
  stessi fold, modelli e soglia; la spiegazione non è calcolata per ridurre il tempo). Sotto 8
  pazienti il modulo non si esegue (atteso). Per l'XOR con porta aperta si calcola, in 3 repliche per
  cella, la quota del divario chiusa dai termini di interazione.

## Criteri (bande dichiarate ora)
- A: frequenza di segnalazione sotto l'effetto nullo ≤ 0,05 per ogni cella con ≥ 5 pazienti.
- B: frequenza di segnalazione sotto l'effetto nullo fra 0,00 e 0,08 per ogni cella con ≥ 5 pazienti.
- C: frequenza di porta aperta sotto l'effetto nullo ≤ 0,10 per ogni cella con ≥ 8 pazienti.
- Sensibilità (effetti non nulli) e frequenza di porta aperta nel caso additivo: riportate senza banda.
Un esito fuori banda si riporta come tale; nessuna soglia si cambia dopo.
