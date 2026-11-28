# L1c — Decisione sulla tolleranza di lbfgs (scritta prima di vedere i risultati di L1c)

Scritto il 2026-11-16 alle 21:13:53 CET. L1 ha mostrato che lbfgs converge (tol 1e-4) ma che la
macro-F1 di un fold cambia con il numero di thread BLAS (0,7111 con 12, 0,7186 con 1): il risultato del
Modulo A dipende dalla macchina al terzo decimale. Questo caso non era previsto dai criteri L1.
L1c misura, sul fold 0 per paziente di GSE144735, F1 e tempo con tol 1e-6 e 1e-8, con 12 e 1 thread.

Regola (in ordine):
1. Se con tol 1e-6 |F1(12 thread) − F1(1 thread)| ≤ 0,001 e il tempo (1 thread) è ≤ 3 volte quello
   con 1e-4 (riferimento: 1 thread, stesso fold) → tol del riferimento logistico = 1e-6.
2. Altrimenti, se vale lo stesso con 1e-8 entro 5 volte il tempo → tol = 1e-8.
3. Altrimenti → tol resta 1e-4 e il fit gira con 1 thread BLAS (threadpoolctl) per avere numeri uguali
   su macchine con lo stesso BLAS; la dipendenza dal punto d'arresto si dichiara nei limiti.
In ogni caso si aggiunge un test che fallisce se F1 cambia con il numero di thread oltre la tolleranza
scelta, si rieseguono i confronti della Fase A che usano il Modulo A (GSE125449, GSE144735), e C2 parte
con il codice nuovo (il dataset C2 già analizzato si rifà). La stessa tolleranza vale per la logistica
del Modulo C (stesso riferimento).
