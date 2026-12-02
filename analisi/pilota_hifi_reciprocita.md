# Pilota Hi-Fi: criterio di reciprocità fra partner sinergici

Scritto il 2026-12-02 alle 16:13:27 CET, PRIMA di applicare il criterio ai risultati reali. Analisi ESPLORATIVA: il
criterio è stato scelto DOPO il controllo positivo (`pilota_hifi_controllo_positivo.md`), dove fra gli Hallmark che
passavano per S solo la coppia costruita era reciproca. Le tabelle reali v3 e v4 erano già state lette per i rapporti
precedenti, ma la reciprocità non vi era mai stata calcolata. Nessun nuovo calcolo Hi-Fi: si usano solo i risultati salvati.

## Decisi dal responsabile del progetto

1. Una coppia (X, Y) è «reciproca» se X e Y passano entrambi i criteri per S e ciascuno è nello z_max
   dell'altro.
2. Verifica sul controllo positivo: quota di repliche in cui l'unica coppia reciproca fra Hallmark è A–B,
   per intensità.
3. Applicazione ai risultati reali v3 (T, mieloidi, epiteliali) e v4 (mieloidi): elenco delle coppie
   reciproche, distinte in Hallmark–Hallmark, Hallmark–sottotipo, Hallmark–covariata tecnica.
4. Riferimento: coppie reciproche casuale–casuale per ciascuna delle 10 estrazioni.

## Precisazioni operative [P]

- «Passa per S»: colonna `passa` delle tabelle di valutazione salvate (soglie dai set casuali della stessa
  corsa). Le covariate tecniche e i sottotipi hanno la loro riga di valutazione e possono quindi formare
  coppie; le coppie fra due covariate (tecnica–tecnica, sottotipo–sottotipo, tecnica–sottotipo) si
  riportano a parte.
- Punto 2: si considerano solo le coppie Hallmark–Hallmark. Oltre alla quota richiesta (unica coppia = A–B)
  si riportano: quota con A–B reciproca, numero medio di altre coppie reciproche, e le coppie reciproche
  negli scenari ridondanza e unico (dove non c'è una sinergia costruita).
- Punto 4: le corse Hi-Fi dei set casuali non sono state salvate con i loro z_max (né nella v3/v4 né nel
  controllo positivo): sono state salvate solo le soglie che ne derivano. Il punto 4 non è eseguibile senza
  rifare quelle corse; qui non si rifà nulla e lo si dichiara.
