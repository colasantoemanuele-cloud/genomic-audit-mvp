# Pilota Hi-Fi su GSE131907: controllo tecnico

Scritto il 2026-12-02 alle 10:01:28 CET, PRIMA di calcolare le variabili tecniche e di ripetere Hi-Fi.
I risultati del pilota (criteri: `pilota_hifi_criteri.md`, `pilota_hifi_emendamento.md`) sono già noti: questo
controllo è deciso dopo averli visti, ed è dichiarato come tale.

## Decisi dal responsabile del progetto

- Variabili tecniche per cellula: log dei conteggi totali, log dei geni rilevati, percentuale mitocondriale.
- Hi-Fi ripetuto su mieloidi ed epiteliali di GSE131907 (stesse cellule, stesso seme) con i 50 Hallmark
  più le 3 variabili tecniche, e lo stesso per le 10 estrazioni casuali.
- Una sinergia del pilota è «tecnica» se nel nuovo calcolo non passa più i criteri, oppure se fra i suoi
  partner in z_max entra una variabile tecnica. Si riporta quante delle 25 S (mieloidi), delle 26 S
  (epiteliali) e delle 16 R (epiteliali) restano.
- Correlazione di ogni Hallmark con le 3 variabili tecniche, in particolare CHOLESTEROL_HOMEOSTASIS e
  BILE_ACID_METABOLISM.

## Precisazioni operative [P]

- Conteggi totali e geni rilevati (conteggio > 0) su tutti i geni della matrice grezza; logaritmo naturale
  (tutte le cellule hanno almeno un conteggio). Percentuale mitocondriale = 100 × conteggi dei geni il cui
  simbolo inizia con «MT-» / conteggi totali.
- Le 3 variabili entrano in X come le altre (z-score in Hi-Fi), quindi sono anche candidate per z e vengono
  valutate; i loro punteggi non contano per N e non entrano nelle soglie.
- Soglie: 95° percentile dei 500 valori dei soli set casuali, ciascuna estrazione calcolata con le 3 variabili
  tecniche fra le candidate. Criteri 2 e 3 invariati.
- Per le R il partner è z_min: una R è «tecnica» se non passa più o se una variabile tecnica entra in z_min.
- Correlazione: Spearman sulle cellule analizzate (tutti i pazienti insieme), e mediana delle correlazioni
  di Spearman calcolate entro paziente (10 valori); descrittive, nessun test.
- Se una variabile tecnica ha quota di varianza entro paziente sotto l'1%, Hi-Fi si ferma: la si esclude e lo
  si dichiara.
