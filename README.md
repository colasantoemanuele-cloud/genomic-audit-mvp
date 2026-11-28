# genomic-audit

> **Strumento per la ricerca. Non è un dispositivo medico e non va usato per decisioni cliniche
> su singoli pazienti.**

**Versione 0.10.0 — prototipo per studio pilota.** È pensato per essere provato su uno studio
pilota da chi sa leggerne i limiti, non per l'uso corrente: il Modulo B ha una validazione tecnica
esterna e un confronto con le proteine CD4/CD8 misurate nel sangue (pochi cloni), il Modulo C è
esplorativo, e lo strumento non è stato provato da utenti esterni. Che cosa manca per la 1.0 è in
[`docs/ROADMAP.md`](docs/ROADMAP.md). In inglese: [`README.en.md`](README.en.md),
[`docs/USER_GUIDE.en.md`](docs/USER_GUIDE.en.md), [`docs/METHODS.en.md`](docs/METHODS.en.md); messaggi e
report in inglese con `audit-sc --lang en`.

## In breve

`genomic-audit` è uno strumento di controllo per studi di trascrittomica a singola cellula su
coorti cliniche piccole (10–100 pazienti). Affronta tre problemi:
1. **disegno sperimentale e confondimento**: quali confronti il disegno permette di stimare, e con
   quanti pazienti indipendenti;
2. **accuratezza gonfiata** quando le cellule di uno stesso paziente finiscono sia nel training
   sia nel test di un classificatore;
3. **coerenza delle annotazioni delle cellule T**, verificata con il TCR come riferimento
   indipendente dal clustering, sotto un'ipotesi biologica dichiarata (sezione
   [Ipotesi e limiti](#ipotesi-e-limiti));
4. (esplorativo) **interazioni non lineari e pathway**: se un modello non lineare classifica meglio
   della regressione logistica valutato per paziente, quali geni, coppie di geni e gene set usa.

Gira **solo in locale**: nessun dato lascia la macchina, non ci sono account né servizi esterni.
È un controllo riutilizzabile, mai un giudizio sul lavoro di un gruppo. La guida per chi lo usa sui
propri dati è in [`docs/GUIDA_UTENTE.md`](docs/GUIDA_UTENTE.md).

## Avvio rapido

Serve Python 3.12 o successivo. Con [uv](https://docs.astral.sh/uv/):

```bash
uv sync --extra dev --extra pathway                          # installa (pathway: Modulo C)
uv run audit-sc demo --out results/demo_report.html          # demo: report HTML autocontenuto
uv run pytest -n auto                                        # suite di test, in parallelo
```

Senza uv, con `venv` e `pip`:

```bash
python3 -m venv .venv && source .venv/bin/activate && pip install -e ".[dev,pathway]"
audit-sc demo --out results/demo_report.html
pytest -n auto
```

Esiti misurati: vedi [Test](#test). Per l'interfaccia web locale: `uv run audit-sc serve`, che
apre `http://localhost:8501`.

## Risultati su dati pubblici

Tre estratti di output dello strumento su dati pubblici. I file completi sono nella repo, ai
percorsi indicati.

**1. Audit del disegno — GSE278694** (adenocarcinoma duttale pancreatico; Chen M-M et al., *Cancer
Cell* 2025;43(9):1656-1676.e10, doi:10.1016/j.ccell.2025.06.020). Sui metadati (37 librerie, 22 pazienti) il confronto fra protocolli scRNA-seq e
snRNA-seq non è stimabile, perché nessun paziente è stato misurato con entrambi
(`validation/results/cli_design_real.txt`):

```
Confronto 'protocol': scRNA vs snRNA: non stimabile -- nessun paziente ha entrambi i livelli: la
differenza fra 'scRNA' e 'snRNA' coincide con la differenza fra due gruppi di pazienti diversi
(fattore confuso con il paziente). Unità indipendenti: 0; p-value minimo non definito (nessun
test possibile).
```

**2. Modulo A — GSE125449** (tumori primitivi del fegato; Ma L. et al., *Cancer Cell*
2019;36(4):418-430.e6; 9.946 cellule, 19 pazienti, 8 tipi cellulari). Lo split casuale delle cellule dà una macro-F1
più alta di quella dello split per paziente (`validation_esterna/results/A1_cli_stdout.txt`, versione
0.9.1; con la 0.10.0, che fissa a 1 i thread BLAS della logistica, 0.779 e +0.116).
In GSE125449 ogni paziente ha un solo campione, sequenziato su una sola delle due piattaforme: il
divario include quindi anche il passaggio fra piattaforme, non solo fra pazienti.

```
Split per paziente (stima della prestazione su pazienti non visti): macro-F1 = 0.778 ± 0.060 su 5
fold. Split casuale sulle cellule (controllo negativo, NON una valutazione valida perché mette
cellule dello stesso paziente sia in train sia in test): macro-F1 = 0.895 ± 0.004. Divario sulla
media: +0.117 -- lo split casuale dà una macro-F1 più alta di 0.117 punti rispetto allo split per
paziente, oltre la soglia di rumore dichiarata (±0.05).
```

**3. Modulo B — GSE278694.** Tasso d'errore dell'annotazione delle cellule T nel tumore, rispetto
all'identità del clone stimata nel sangue, con le due convenzioni affiancate
(`validation/results/cli_tcr_real_conventions_tesi.txt`):

```
[cell] per cellula: ogni cellula giudicata è un'unità; etichette fuori dalla mappa dei marcatori
escluse -- 'Tumor': 0.093 (IC95% [0.043, 0.188], 10 pazienti).
[clone] per clone: un'unità per coppia clone-compartimento con almeno 3 cellule, etichetta di
maggioranza (pareggi della maggioranza: esclusi dal calcolo); etichette fuori mappa contate come
errore (etichette ammesse fuori mappa: NK); positività esclusiva in ordine CD8T > CD4T --
'Tumor': 0.170 (IC95% [0.100, 0.274], 10 pazienti, 277 unità; unità in pareggio: 11).
```

I due valori misurano cose diverse (cellule contro cloni, con le etichette NK escluse oppure
contate come errore), e per questo lo strumento li riporta sempre insieme, ciascuno con la sua
definizione. Togliendo le etichette NK dalla convenzione per clone il tasso scende da 0,170 a
0,115, cioè del 72% della differenza fra le due convenzioni (`validation/results/b2_quota_nk.json`);
la quota dipende dall'ordine della scomposizione (sezione [Ipotesi e limiti](#ipotesi-e-limiti)).

**Fedeltà del porting.** Con le stesse opzioni e la stessa regola dei pareggi (esclusi) la
versione finale del caso studio da cui lo strumento è stato portato (progetto-ml, ramo `revisione`,
commit 05947d0, `results/tables/error_rate_blood.csv`) riporta nel tumore 0,170 su 277 cloni e
10 pazienti: lo strumento dà la stessa stima (0,16967509…, uguale fino all'ultima cifra) sugli
stessi 277 cloni. L'intervallo è diverso perché il metodo è diverso: [0,100; 0,274] con
l'intervallo t cluster-robusto dello strumento, [0,095; 0,252] con il bootstrap del caso studio. Le
sensibilità ai pareggi (`--tie-rule error|correct`) danno 0,201 e 0,163 su 288 unità, contro
0,199 e 0,164 su 287 nel caso studio: l'unità in più è un pareggio (PA12, tumore) che compare perché
una sua cellula ha due contig TRB a pari UMI e lo strumento sceglie quello con più reads, mentre
il caso studio tiene il primo di un ordinamento non stabile. Ricostruendo nel codice dello strumento la
scelta dei contig del caso studio, tutti i valori coincidono, anche il clone TRA+TRB (0,154 su 227
cloni; con la scelta dello strumento 0,152 su 231) (`validation/results/a1_moduleB.json`, sezione
`fedelta_S5`). Il vecchio valore del caso studio, 0,1951 [0,1230; 0,2737], che decideva i pareggi con
l'ordine delle righe, è **superato**. I valori del caso studio sono citati dal progetto da cui lo
strumento è stato portato, non prodotti da questo codice.

Il report HTML della demo (`audit-sc demo`, codice di questa versione), con la «Sintesi dei controlli» in apertura:

![Report HTML della demo](docs/img/report_demo.png)

## Verifiche e validazione

| Dataset | Che cosa è stato verificato | Esito |
|---|---|---|
| [GSE132465](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132465), carcinoma colorettale | audit del disegno, criteri D1-D4, contro uno script indipendente che non importa nulla da `core/` | prima esecuzione: **D2 e D4 falliti** (un difetto nella lettura dei valori mancanti, corretto nel commit `7bb30ca`); dopo la correzione: soddisfatti |
| [GSE131907](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE131907), adenocarcinoma polmonare | audit del disegno, criteri D1-D4 | soddisfatti dalla prima esecuzione |
| [GSE125449](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE125449), tumori primitivi del fegato | audit del disegno (D1-D4) e Modulo A (A1-A4: esecuzione, verifica indipendente, controllo negativo con 20 permutazioni, robustezza di formato) | disegno: soddisfatti. Modulo A, prima esecuzione: **A1 non terminato dopo 5 h 26 min, A4c fallito**; con il motore riscritto: A1-A4 soddisfatti sul dataset completo (19 pazienti). Sulla coorte ridotta a 10 pazienti la verifica indipendente A2 **non è soddisfatta** in LeaveOneGroupOut (0,7530 contro 0,7127: in 7 fold su 10 il paziente lasciato fuori non ha tutte le classi; `validation_esterna/REPORT.md`) |
| [GSE278694](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE278694), adenocarcinoma pancreatico | **verifica di fedeltà del porting**: con le regole del caso studio il codice riproduce i numeri del caso studio (`validation/gse278694_moduleB.py`). È lo stesso dataset su cui il metodo è nato: non è una validazione | riproduzione: tasso per clone nel tumore 0,170 su 277 cloni e 10 pazienti, uguale alla versione finale del caso studio (stima e numero di cloni; l'intervallo differisce perché il metodo è diverso). Il vecchio valore 0,1951 è superato (`validation/results/a1_moduleB.json`) |
| [GSE253723](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE253723), colite da inibitori dei checkpoint (sangue CITE-seq + TCR, colon scRNA + TCR, 13 pazienti) | Modulo B contro le proteine CD4/CD8 misurate nel sangue (criteri scritti prima del download), implementazione indipendente | sangue come riferimento: 45/45 cellule del colon segnalate confermate dall'identità proteica del loro clone (soglia 0,80), ma in 7 cloni di 7 pazienti; accordo trascritti/proteina sull'identità di 93 cloni: 100%; direzione opposta (proteina sulla cellula giudicata): non valutabile, 3 cellule segnalate; implementazione indipendente: flag identici su 43.588 cellule |

Gli script «indipendenti» verificano che il codice segua le regole dichiarate (stessi numeri con un
codice scritto da capo), non che le regole siano giuste.

**Verdetto della validazione esterna, nelle due versioni:** con i criteri originali, scritti
prima di toccare i dati, **NON PRONTO** (prima esecuzione); con i criteri modificati due volte
dopo aver visto i risultati, **PRONTO**. Il testo dei criteri prima e dopo, i motivi e gli esiti
di ogni dataset con entrambe le versioni sono in
[`validation_esterna/REPORT.md`](validation_esterna/REPORT.md).

**Il Modulo B ha una validazione tecnica esterna su GSE200996 (18 pazienti, altro laboratorio):
esecuzione, implementazione indipendente, controllo negativo e sensibilità superati; controllo
positivo non valutabile
([`validation_esterna_B/GSE200996/REPORT.md`](validation_esterna_B/GSE200996/REPORT.md);
GSE139555 non era eleggibile). Su GSE253723 le segnalazioni sono state confrontate con le proteine
CD4/CD8 (CITE-seq) del sangue: tutte confermate, ma su pochi cloni, e la proteina non c'è nel tessuto
giudicato ([`docs/METODI.md`](docs/METODI.md) §4). La frazione di CD8 è sperimentale e disponibile
solo da riga di comando.**

## Studio di calibrazione

Dati sintetici con effetto noto (generatori in `core/synthetic.py`), con 3, 5, 8, 12 e 20 pazienti e
due densità; criteri e bande scritti prima dell'esecuzione; semi 0..R−1. Frequenza di segnalazione
(sotto il nullo: falsi positivi):

| Modulo (segnalazione) | Scenario | Pazienti 5 / 8 / 12 / 20, densità bassa | densità alta | Banda sotto il nullo |
|---|---|---|---|---|
| A (divario > 0,05), 20 repliche, 50 o 200 cellule/paziente | nessuna impronta per paziente | 0,00 / 0,00 / 0,00 / 0,00 | 0,00 / 0,00 / 0,00 / 0,00 | ≤ 0,05: rispettata |
| | impronta 1,0 | 1,00 in ogni cella | 1,00 in ogni cella | |
| B (IC dell'eccesso pesato > 0), 50 repliche, 3-10 o 3-30 cellule/clone | nessun errore iniettato | 0,00 / 0,02 / 0,02 / 0,02 | 0,00 / 0,00 / 0,00 / 0,00 | 0-0,08: rispettata |
| | eccesso iniettato 0,10 (pesato) | 0,06 / 0,16 / 0,28 / 0,38 | 0,14 / 0,28 / 0,32 / 0,60 | |
| | eccesso iniettato 0,10 (a pesi uguali) | 0,10 / 0,36 / 0,50 / 0,82 | 0,34 / 0,64 / 0,90 / 1,00 | |
| | eccesso iniettato 0,35 (pesato) | 1,00 in ogni cella | 0,98 / 1,00 / 1,00 / 1,00 | |
| C (porta aperta), 10 repliche, 50 o 200 cellule/paziente | nullo (XOR, effetto 0) | — / 0,3 / 0,3 / 0,2 | — / 0,1 / 0,0 / 0,0 | ≤ 0,10: **non rispettata con 50 cellule** |
| | XOR, effetto 2 | — / 0,6 / 0,9 / 1,0 | — / 0,9 / 1,0 / 1,0 | |
| | additivo, effetto 1 (nessuna interazione) | — / 1,0 / 1,0 / 0,9 | — / 1,0 / 0,5 / 0,3 | |
| C, minimo di cellule: conferma con 50 repliche e semi nuovi | nullo, 150 cellule/paziente | — / **0,12** / 0,06 / 0,00 | | ≤ 0,10: non rispettata |
| | nullo, 200 cellule/paziente | — / 0,08 / 0,02 / 0,00 | | rispettata: minimo = 200 |

Con 3 pazienti nessun modulo produce un risultato (atteso: il Modulo A si ferma se una classe è in un
solo paziente, il Modulo B non dà intervalli sotto 5 pazienti, il Modulo C non gira sotto 8). Con 5
pazienti il Modulo A è valutabile in 13 repliche su 20, e sotto il nullo il divario medio è negativo
(−0,05/−0,07). Nel Modulo B l'eccesso a pesi uguali è più sensibile di quello pesato, con lo stesso
tasso di falsi positivi. Il Modulo C ha due risultati negativi, riportati in
[`docs/METODI.md`](docs/METODI.md) §8.1: con 50 cellule per paziente la porta si apre per caso nel
20-30% delle repliche, e senza alcuna interazione si apre quasi sempre quando le cellule di training
sono poche, perché LightGBM seleziona i geni informativi meglio della logistica. Dal primo risultato
viene un minimo di 200 cellule per paziente, sotto il quale il paziente è escluso dal Modulo C. Il
minimo è stato ricavato con una regola scritta prima e confermato con semi nuovi; 150 cellule, che
nella derivazione sembravano bastare, nella conferma non bastavano. Un'apertura della
porta non è quindi, da sola, prova di un'interazione: lo è solo se i termini di prodotto chiudono il
divario. Gli script sono in `analisi/script/` (`C1_calibrazione.py`); tabelle e grafici si
rigenerano con `analisi/riproduci.sh` e non sono nella repo.

![Calibrazione dei Moduli A, B e C](docs/img/fig1_calibrazione.png)

## Studio su dataset pubblici

Criteri scritti prima della selezione e dei download (`analisi/criteri/C2_*`). Sono 29 dataset:
- 20 scelti a caso, con seme 0, fra le collezioni CELLxGENE eleggibili: tumori umani, almeno 5
  donatori, saggi 10x, 10.000-300.000 cellule, dati primari, un dataset per collezione;
- 6 dataset GEO già usati (GSE278694, GSE200996, GSE125449, GSE144735, GSE132465, GSE131907);
- 3 dataset con TCR da GEO (GSE253723, GSE139555, GSE176021), aggiunti con criteri scritti prima
  perché fra i 20 di CELLxGENE solo uno aveva il TCR utilizzabile, e servivano almeno 5 dataset con
  TCR.

Tutti sono analizzati con le impostazioni di default e seme 0, con il codice dei Moduli A e B e
dell'audit del disegno congelato prima di iniziare. Ogni risultato registra l'hash SHA-256 dei file
di `core/` e la versione 0.10.0; l'hash è lo stesso in tutti i 29 risultati. È uno studio
descrittivo, senza criteri di successo. Tempo totale di calcolo 2,1 h; picco di memoria 18,6 GB.

**Modulo A** (target: tipo cellulare degli autori; da 5 a 44 pazienti, mediana 18).
- Il divario fra split casuale e split per paziente ha mediana +0,043 (quartili +0,016 e +0,074),
  da −0,005 a +0,145.
- Supera la soglia di +0,05 in 10 dataset su 29. Fra questi ci sono tutti i 5 dataset con al più 8
  pazienti, contro 5 su 24 sopra gli 8 pazienti.
- La macro-F1 per paziente va da 0,43 a 0,99.

**Audit del disegno.** I confronti richiesti in automatico sono 37, fra tessuto normale e malattia,
saggi, cellula e nucleo, tessuti. Di questi, 15 non sono stimabili, in 12 dataset: per esempio
saggio o tessuto coincidono con il paziente, oppure nessun donatore ha entrambi i livelli.

**Modulo B** (6 dataset con TCR; riferimento indicato per ciascuno, convenzioni di default):

| Dataset | Riferimento | Eccesso di discordanza [IC95%], pazienti | Tasso per cellula nel tessuto [IC95%] | Unità per clone in errore |
|---|---|---|---|---|
| GSE278694 (pancreas) | sangue | +0,059 [+0,020; +0,098], 11 | tumore 0,093 [0,043; 0,188] | 54 / 409 |
| GSE200996 (cavo orale) | sangue | +0,015 [−0,000; +0,030], 18 | tumore 0,006 [0,001; 0,033] | 1 / 114 |
| GSE139555 (vari tumori) | tessuto normale adiacente | +0,005 [−0,001; +0,012], 14 | tumore 0,147 [0,070; 0,285] | 50 / 405 |
| GSE176021 (polmone) | polmone normale | +0,003 [−0,001; +0,007], 11 | tumore 0,130 [0,031; 0,409] | 61 / 1.491 |
| GSE253723 (colite, non tumorale) | sangue | +0,044 [−0,157; +0,245], 8 | colon 0,085 [0,006; 0,594] | 0 / 7 |
| CELLxGENE ca140407 (stomaco) | sangue | +0,142 [+0,003; +0,281], 5 | linfonodo 0,130 [0,017; 0,561] | 2 / 22 |

L'eccesso di discordanza è sopra lo zero in 2 dataset su 6. Il tasso d'errore per cellula varia
molto fra dataset (da 0,006 a 0,147). Il riferimento non è lo stesso ovunque: 4 dataset usano il
sangue, 2 il tessuto normale.

In GEO tre file VDJ di GSE176021 hanno il suffisso scritto male (`.vdt`, `.tdj`). Lo script di
costruzione li riconosce, e la cosa è dichiarata. Dopo che il codice è stato tradotto in inglese
(solo le stringhe), due dataset (GSE125449 e GSE200996) sono stati rieseguiti: i numeri sono
identici.

![Divario del Modulo A sui 29 dataset](docs/img/fig2_divario_C2.png)

## Modulo C su dati reali

Parametri e criteri di successo scritti prima di ogni esecuzione (`analisi/criteri/B2_*`).

**Controllo positivo — GSE278694, CD4 contro CD8 contro NK** (14 pazienti, 143.895 cellule; tutti i
pazienti sopra il minimo di 200 cellule). Logistica 0,890, LightGBM 0,942: Δ +0,052, LightGBM meglio in
14 pazienti su 14, porta aperta. 40 geni stabili, 48 gene set a FDR < 0,05. Erano attesi gene set
citotossici, e se ne trovano 9 (per esempio GOBP_CELL_KILLING, q = 4,2·10⁻⁴). Erano attesi anche i
marcatori di linea, e fra i geni stabili ci sono CD8A, CD8B, GZMH, GZMK, KLRD1, NKG7 e PRF1: i due
criteri sono soddisfatti. I prodotti delle prime 10 coppie SHAP chiudono il 3% del divario: il
vantaggio di LightGBM qui non viene da interazioni fra coppie di geni, ma da come usa i singoli geni.
Tempo 3,1 h, picco di memoria 11,4 GB.

**Caso — GSE131907, tumore contro polmone sano, per tipo cellulare** (12 pazienti; 8 tipi con almeno 8
pazienti). La porta è chiusa in tutti gli 8 tipi: Δ fra +0,001 (epiteliali) e +0,027 (linfociti T).
LightGBM fa meglio in più pazienti di quanti in cui fa peggio, ma non di 0,03. Con il minimo di 200
cellule per paziente, introdotto dopo questa esecuzione, 3 tipi non avrebbero nemmeno passato il
controllo: endoteliali (3 pazienti sopra il minimo), fibroblasti (6) e mastociti (5).

**Spiegazione forzata (post hoc, dichiarata)** sui tre tipi con più cellule. In tutti e tre i geni più
importanti sono immunoglobuline (IGKC, IGHA1, IGLC2, IGHG*) e geni epiteliali del polmone (SFTPC,
SCGB1A1), che portano il 70-82% dell'importanza totale. Nei linfociti e nei mieloidi questi geni non
sono espressi dalla cellula: sono il segno di RNA ambientale o di doppietti, diversi fra tumore e
polmone sano. Togliendoli (lista fissata prima, `analisi/criteri/B2c_*`), nei linfociti T restano
50 gene set su 73. Spariscono quelli B, del complemento e dei recettori Fc. Restano quelli
infiammatori, di ipossia, di attivazione e di citotossicità:
- più alti nel tumore: CXCL13, ICOS, TNFRSF4 (OX40), TNFRSF18 (GITR), CD27, DUSP4, RGS1, LDHA, GAPDH;
- più alti nel polmone sano: GZMA, NKG7, FGFBP2, ANXA1, S100A4.

È coerente con T attivati e reattivi al tumore, con metabolismo glicolitico, contro T effettori
citotossici nel polmone sano. Ma la porta era chiusa: questi geni descrivono il modello, non un
vantaggio non lineare. Fra i geni stabili ci sono anche geni mieloidi (C1QA, TYROBP, FCGR3A). Nei
mieloidi e negli epiteliali, tolti i geni ambientali, restano 0 e 2 gene set.

![Modulo C: porta per analisi](docs/img/fig4_moduloC.png)

## Confronto con gli strumenti esistenti

Gli stessi dataset analizzati con lo strumento e con le alternative più vicine (scikit-learn 1.9.1,
scanpy 1.13.0, scirpy 0.26.1, limma con R 4.3.3, scPower 1.0.4; seme 0). Dove uno strumento
esistente fa già il lavoro di un modulo, lo diciamo.

| Funzione | genomic-audit | scikit-learn | scanpy | scirpy | limma | scPower |
|---|---|---|---|---|---|---|
| Split per paziente | sì | sì | — | — | — | — |
| Controllo negativo affiancato, con soglia dichiarata | sì | a mano | — | — | — | — |
| Preprocessing (HVG, scaler, SVD) dentro il fold | sì | a mano (Pipeline) | di solito su tutte le cellule | — | — | — |
| Definizione dei cloni TCR | TRB nt, o da `adata.obs` | — | — | sì, più definizioni | — | — |
| Coerenza CD4/CD8 entro clone fra compartimenti, con intervalli per paziente | sì | — | — | no | — | — |
| Stimabilità di un confronto | sì | — | — | — | sì, sul modello scelto dall'utente | no |
| Unità indipendenti e p-value minimo raggiungibile | sì | — | — | — | no | no |
| Potenza statistica | no | — | — | — | — | sì |
| Interazioni non lineari e pathway | sì (esplorativo) | in parte (`permutation_importance`) | — | — | — | — |

**Modulo A.** Il nucleo è scikit-learn: una pipeline scritta a mano con `StratifiedGroupKFold` e le
stesse scelte (M1) dà gli stessi numeri, fold per fold. Macro-F1 media, split per paziente / casuale /
divario (versione 0.10.0, logistica con 1 thread BLAS):

| Dataset | genomic-audit | sklearn, stessa pipeline (M1) | pratica comune scanpy: HVG e PCA su tutte le cellule (M2) |
|---|---|---|---|
| GSE125449 (8 tipi, 19 pazienti) | 0,779 / 0,895 / +0,116 | uguale (differenza massima per fold 0) | 0,677 / 0,888 / +0,211 |
| GSE144735 (40 sottotipi, 6 pazienti) | 0,727 / 0,846 / +0,119 | uguale (differenza massima per fold 0) | 0,688 / 0,828 / +0,140 |

Nella prima esecuzione (0.9.1) M1 differiva dallo strumento fino a 0,012 in un fold di GSE144735.
L'ipotesi era che lbfgs non convergesse, ma una verifica l'ha smentita: lbfgs converge in tutti i fold
(200-311 iterazioni su 1000 ammesse, stesso risultato con 10.000). La differenza veniva dal numero di
thread BLAS, che cambia il punto in cui lbfgs si ferma: nello stesso fold la macro-F1 era 0,7111 con
12 thread e 0,7186 con 1. Ora fit e predict della logistica girano sempre con 1 thread BLAS, e i
numeri non dipendono più dall'ambiente. Rispetto alla 0.9.1 la macro-F1 per paziente di GSE144735 è
passata da 0,732 a 0,727, e il divario da +0,114 a +0,119 (METODI §5).

La macro-F1 di sklearn con le impostazioni di default conta come zero le classi assenti dal fold e
scende a 0,720. Lo strumento aggiunge il controllo negativo, le regole, le classi assenti dichiarate e
il report, non un nuovo stimatore. Su GSE144735 lo strumento ha impiegato 816 s, M1 2.208 s e M2
293 s, tutti con 1 thread BLAS. Con 12 thread M2 aveva impiegato 2.375 s: i tempi dipendono molto
dall'ambiente.

**Modulo B.** Il clone dello strumento (CDR3 nucleotidico della TRB) coincide con quello di scirpy
`define_clonotypes(receptor_arms="VDJ", dual_ir="primary_only")`: indice di Rand corretto 1,000 su
GSE278694 e GSE200996. Con la definizione di default di scirpy, che usa entrambe le catene, l'indice è
0,880 e 0,895. scirpy non controlla la coerenza delle etichette entro un clone. Un controllo semplice
scritto a mano, in cui l'identità del clone viene dai marcatori di tutte le sue cellule, segnala le
stesse cellule dello strumento su quelle giudicate da entrambi (kappa 1,000: 8.293 cellule su
GSE278694, 1.117 su GSE200996). Ne giudica però 2,9 volte di più su GSE278694 e 7,6 volte di più su
GSE200996, perché usa come riferimento anche le cellule che giudica: è la circolarità che lo strumento
evita stimando il riferimento in un compartimento separato. Lo strumento ha impiegato 78 s su
GSE278694, scirpy 354 s solo per la definizione dei cloni.

**Audit del disegno** (10 confronti su 4 dataset). Con il paziente nel modello, `limma::nonEstimable`
segna come non stimabili gli stessi 4 confronti dello strumento. Segna però come non stimabili anche i
3 confronti fra pazienti su un esito (stadio, tipo di tumore), che lo strumento classifica come
stimabili con il loro numero di unità indipendenti. Senza il paziente nel modello limma li giudica
tutti stimabili, compresi i 4 confusi con il paziente: la risposta dipende dal modello, che l'utente
deve scegliere. scPower stima la potenza assumendo un disegno stimabile: per i 4 confronti non
stimabili ha restituito fra 0,30 e 0,74. Gli strumenti sono complementari, e lo strumento non stima
la potenza.

## Cosa fa

**Audit del disegno e del confondimento (solo metadati).** Legge una tabella con una riga per
campione o libreria (oppure `adata.obs`, ridotto alle combinazioni distinte dei fattori) e il
ruolo delle colonne: paziente, tessuto, fattori tecnici (libreria, batch, chimica, protocollo,
data), esiti. Riporta (1) i fatti strutturali del disegno: annidamenti, fattori coincidenti, esiti
determinati da un fattore, fattori tecnici in corrispondenza 1:1 con la coppia paziente-tessuto.
Sono controlli deterministici sulla tabella, utili come lista di verifica; l'unico elemento
inferenziale dell'audit è il Cramér V con la correzione di Bergsma, riportato per ogni coppia di
fattori («non valutabile» sotto 20 righe o con meno di 2 righe per cella in media), con allarme a
V >= 0.5; (2) per ogni confronto richiesto, il numero di unità indipendenti (pazienti) e la classe
`stimabile` / `stimabile con bassa potenza` / `non stimabile`; un livello che non compare nei dati
è segnalato come errore d'input. Funziona anche prima di sequenziare, sul foglio dei campioni.

**Modulo A — Audit del leakage per paziente.** Per un task di classificazione a scelta
dell'utente confronta una valutazione con split a 5 fold raggruppato per paziente
(`StratifiedGroupKFold`) con un controllo negativo (split casuale sulle singole cellule, che lascia
cellule dello stesso paziente sia in train sia in test). Il divario fra le due misura quanto una
pipeline che non raggruppa per paziente cambierebbe la macro-F1; sotto ±0,05 è considerato rumore
e non se ne indica la direzione. Con almeno 8 pazienti ripete la valutazione con
`LeaveOneGroupOut` su tre modelli (regressione logistica, random forest, gradient boosting),
ciascuno confrontato con la regressione logistica, fissata come riferimento prima di vedere i
dati. La scelta dei tre modelli viene dal confronto di 13 modelli nel caso studio
([progetto-ml](https://github.com/colasantoemanuele-cloud/progetto-ml), `src/11_model_zoo.py`): la
logistica è veloce, stabile e fa già emergere la fuga di informazione; random forest e gradient
boosting sono fra i migliori dove il confine fra le classi non è lineare (CD4/CD8/NK). Il confronto è **descrittivo** (differenza delle medie e pazienti in cui un modello fa
meglio o peggio): né Nadeau-Bengio né Wilcoxon sono calibrati con un paziente per fold
(sezione [Test](#test)), quindi nessun p-value è mostrato.

Motore pensato per dati reali: la matrice resta sparsa; in ogni fold, e stimati sul solo
training, si calcolano log-CPM, i 2.000 geni più variabili e (per random forest e gradient
boosting) 50 componenti SVD. Il training è limitato a circa 20.000 cellule per fold con
sottocampionamento stratificato per paziente, dichiarato. La macro-F1 è calcolata sulle sole classi
presenti nel fold di test, e le classi assenti sono dichiarate. Tempi misurati in
[`validation_esterna/REPORT.md`](validation_esterna/REPORT.md). Mostra anche la stabilità delle
spiegazioni (Jaccard fra i 50 geni principali dei fold), una misura descrittiva.

**Modulo B — Verifica dell'annotazione via TCR.** Usa il repertorio T-cell receptor come
riferimento indipendente dal clustering: se le cellule dello stesso clone T (stessa sequenza CDR3
della catena TRB) ricevono etichette di linea diverse (CD4/CD8) a seconda del compartimento,
l'eccesso di discordanza rispetto al rumore entro compartimento è compatibile con un errore di
annotazione, ma anche con le eccezioni biologiche elencate nei limiti. L'eccesso principale è
pesato per numero di cellule; poiché con compartimenti molto sbilanciati può essere negativo
anche in presenza di errori, è sempre affiancato dalla versione a pesi uguali, il cui valore
atteso è ½‖pA − pB‖² ≥ 0. Con una mappa etichetta → geni marcatori calcola anche il tasso d'errore
per compartimento usando come riferimento un solo compartimento (tipicamente il sangue), per
evitare la circolarità di stimare il riferimento sugli stessi dati che poi si giudicano. Ogni
intervallo è un intervallo t cluster-robusto sui pazienti (varianza CR2, gradi di libertà di
Bell-McCaffrey; per i tassi su scala logit), calibrato con 5-15 pazienti; sotto 5 pazienti nessun
intervallo.

Il tasso d'errore è riportato con due convenzioni affiancate (`--convention both|cell|clone`):
- *per cellula*: ogni cellula giudicata è un'unità; sono giudicate le cellule con etichetta fra
  le chiavi della mappa dei marcatori;
- *per clone*: un'unità per coppia clone-compartimento con almeno 3 cellule, etichetta di
  maggioranza. Per default conta come errore **ogni** etichetta fuori dalla mappa, anche mieloide
  o B; `--clone-error-labels NK` limita le etichette ammesse a NK, come nel caso studio. Se due o più
  etichette hanno lo stesso conteggio massimo l'unità è esclusa, come nel caso studio, e il numero di
  pareggi è riportato; `--tie-rule error|correct` li conta come errore o come corretti.

Prima di ogni calcolo il Modulo B riporta la frazione di barcode VDJ ritrovati nei metadati e
normalizza, dichiarandolo, il suffisso "-N" quando serve; sotto il 50% di match si ferma. Più
librerie per la stessa coppia paziente-compartimento richiedono la colonna libreria
(`--library-col`); chiavi duplicate sono un errore.

**Flag per cellula.** Con la mappa dei marcatori e il compartimento di riferimento, il Modulo B
scrive in una COPIA dell'AnnData (`<nome>_audited.h5ad`) e in un CSV due colonne per cellula:
`audit_reference_label`, l'identità del clone stimata nel sangue, e `audit_label_vs_reference`,
True/False se l'etichetta assegnata discorda o concorda. Il valore è `NA` dove la cellula non era
verificabile, e `NA` non significa «corretta». La media dei flag valutabili di un compartimento
coincide con la stima puntuale del tasso d'errore per cellula.

**Clone già definito ed elenco dei cloni.** Al posto dei file VDJ e del manifest si può indicare con
`--clone-col` una colonna di `adata.obs` con il clone già calcolato, per esempio il `clone_id` di
scirpy (con `receptor_arms="VDJ", dual_ir="primary_only"` coincide con il clone TRB dello strumento:
indice di Rand corretto 1,000 su GSE278694 e GSE200996). Con `--export-flags` lo strumento scrive anche
`<nome>_audit_clones.csv`, l'elenco delle unità clone-compartimento con identità di riferimento,
etichetta di maggioranza ed errore: i cloni segnalati.

**Modulo C — Interazioni non lineari e pathway (ESPLORATIVO).** `audit-sc pathways`. Con almeno 8
pazienti con almeno 200 cellule (gli altri pazienti sono esclusi e dichiarati; `--min-cells-per-patient`)
confronta, lasciando fuori un paziente alla volta, la regressione logistica del Modulo A con
LightGBM sugli stessi 2.000 geni più variabili (non su componenti SVD). Se LightGBM fa meglio di
almeno 0,03 di macro-F1 e in più pazienti di quanti in cui fa peggio (soglia fissata prima dei dati
di validazione), calcola: l'importanza per permutazione dei 2.000 geni su pazienti mai visti e i geni
stabili (fra i primi 100 in almeno 4 fold su 5); le interazioni SHAP (TreeExplainer) di un modello
sui 50 geni principali, su 1.000 cellule stratificate per classe e paziente, con tempo e memoria;
quanta parte del divario si chiude aggiungendo alla logistica i prodotti delle prime 10 coppie;
l'arricchimento dei geni stabili in Hallmark, Reactome e GO Biological Process (MSigDB v2025.1.Hs,
file distribuiti con lo strumento: funziona senza rete) con FDR per collezione e universo = i 2.000
geni. `--forza-spiegazione` calcola la spiegazione anche con la porta chiusa, per un controllo
positivo, e il report lo dichiara. Dipendenze opzionali: `lightgbm`, `shap` (extra `pathway`).
Tutto è etichettato come esplorativo: la porta può aprirsi anche per soglie non lineari su un solo
gene, non solo per interazioni, e geni e coppie descrivono il modello, non un meccanismo.

**Frazione di CD8 con l'errore propagato (SPERIMENTALE, solo CLI).** Con
`audit-sc tcr ... --sperimentale-cd8 Tumor` stampa per ogni paziente la frazione di cellule
etichettate CD8 e tre intervalli dopo l'inversione di una matrice di confusione (scenari di errore
0.5x, 1x, 2x). Non compare nell'app, nei report né nella sintesi. Sui dati reali di GSE278694 non è
utilizzabile: P(chiamata CD8 | vera CD4) = 0,45 nel tumore, gli intervalli 0.5x e 1x sono disgiunti
e lo scenario 1x è rifiutato per 7 pazienti su 13 perché la frazione osservata cade fuori
dall'intervallo invertibile o vicino al suo bordo (`validation/results/cli_tcr_real.txt`,
`validation/results/a3_summary.json`).

## Ipotesi e limiti

**Modulo B — ipotesi biologica.** Tutti i risultati assumono che le cellule dello stesso clone T
abbiano la stessa linea CD4/CD8. Eccezioni note, che il modulo non distingue da un errore di
annotazione:
- cellule CD4 che esprimono CD8αα;
- MAIT, NKT e cellule γδ, che un clonotipo definito dalla sola TRB non separa;
- doppietti T-NK;
- RNA ambientale specifico del compartimento.

Le CD4 citotossiche, che esprimono programmi tipici delle CD8, **non** sono un'eccezione: restano
della linea CD4, e una loro etichetta CD8 è un errore di linea che il modulo conta correttamente.
Nel caso studio (progetto-ml) le cellule dei cloni discordanti etichettate CD8T nel tumore di
GSE278694 esprimono CD8A più di rado dei cloni concordanti ed esprimono più GNLY, il che
suggerisce che una parte siano CD4 citotossiche: una possibile causa di una parte delle chiamate
CD8 sui cloni CD4 (0,45 nel tumore, `validation/results/a3_summary.json`).

L'eccesso di discordanza è interpretabile solo con etichette di **linea** (CD4/CD8), non di stato
(es. effettrici contro esauste). Nel caso studio (schemi «naive» e «LOCO» di progetto-ml, in cui anche
il sangue viene giudicato) l'errore è più frequente nel tumore che nel sangue; lo strumento non lo
misura, perché usa il sangue come riferimento e non lo giudica, e non è detto che valga in altri
dataset.

**Modulo B — etichette NK.** La convenzione per clone conta come errore anche le etichette NK. Su
GSE278694 la differenza fra le due convenzioni nel tumore è 0,170 − 0,093 = 0,077. Togliendo le NK
dalla convenzione per clone il tasso scende a 0,115, cioè del 72% di quella differenza
(`validation/results/b2_quota_nk.json`); aggiungendole invece alla convenzione per cellula (passo
S2 → S3 della scala in `validation/results/a1_moduleB.json`) il tasso sale da 0,093 a 0,163, cioè
di 0,070. La scomposizione non è additiva e la quota dipende dall'ordine: descrive il peso delle
etichette NK, non attribuisce una causa. Nel caso studio (README di progetto-ml, sezione sui
doppietti) due misure fisiche stimano fra le cellule NK con TCR una maggioranza di doppietti T+NK
su tutti i tessuti insieme, ma non nel tumore, con intervalli larghi e copertura non verificata:
una parte degli «errori» NK può essere fatta di doppietti, non di errori di annotazione.

**Modulo B — validazione tecnica su due dataset reali.** Su GSE278694 la riproduzione dei numeri
del caso studio verifica la fedeltà del porting, non la correttezza del metodo. Gli intervalli con 4
pazienti calcolati come nel caso studio (per esempio la differenza Tumor − Adjacent_normal, +0,059
[0,000; 0,141] su 85 cloni, `validation/results/a1_moduleB.json`, passo S5) sono riportati negli
output di verifica solo per confronto: lo strumento li rifiuta, e con 4 pazienti il bootstrap ha
solo 35 ricampionamenti distinti. Su GSE200996 (carcinoma squamoso del cavo orale, 18 pazienti,
altro laboratorio) la validazione tecnica esterna verifica esecuzione, ricalcolo indipendente,
controllo negativo e sensibilità
([`validation_esterna_B/GSE200996/REPORT.md`](validation_esterna_B/GSE200996/REPORT.md)). Nessuno
dei due dataset verifica la correttezza del metodo. Su GSE253723 le cellule segnalate sono state
confrontate con le proteine CD4/CD8 misurate nel sangue: tutte confermate, ma in soli 7 cloni, e la
proteina manca nel tessuto giudicato (colon), quindi la direzione «la cellula segnalata ha davvero
l'altra proteina» non è valutabile. Un controllo positivo con proteine nel tessuto resta da fare: una
ricerca (GEO e letteratura) di dataset con RNA, CITE-seq CD4/CD8 e TCR nel tessuto e sangue degli stessi
pazienti non ne ha trovati di eleggibili (`analisi/ricerca/D1_ricerca_proteine_tessuto.md`).

**Malignità dai CNV (non incluso).** Una prova di fattibilità di un modulo sui CNV inferiti dall'RNA
(infercnvpy, riferimento immunitario e stromale per paziente) non ha superato il criterio scritto prima:
su GSE131907 l'AUC fra cellule maligne e epiteliali normali è 0,73 (soglia 0,80), e il punteggio separa
anche le epiteliali normali dal riferimento (AUC 0,79): misura in parte il tipo cellulare, non solo i CNV
(`analisi/criteri/D0_fattibilita_CNV.md`, `analisi/script/D0_cnv.py`). Il modulo non è stato costruito.

**Modulo A.** La deviazione standard fra 5 fold non è una stima valida dell'incertezza: il loro
rapporto è descrittivo. Il divario include tutto ciò che distingue i pazienti (su GSE125449 anche
la piattaforma). La demo da riga di comando usa un'etichetta casuale a livello di paziente e
un'impronta genica per paziente: lì il divario è garantito per costruzione, e la demo lo dice.

**Audit del disegno.** La potenza del Cramér V a soglia 0,5 è stata misurata in una sola
configurazione simulata (tabella 3×3, 60 righe): 0,46 a V = 0,5, cioè un'associazione moderata
spesso non viene segnalata. La regola di valutabilità richiede in media almeno 2 righe per cella,
non un minimo per cella. «Stimabile con bassa potenza» con 5 coppie significa che nessun test
esatto può scendere sotto 0,05 (potenza nulla a quella soglia). Lo strumento non verifica che una
colonna dichiarata come esito sia davvero a livello di paziente. La scomposizione della varianza
su pseudobulk esiste in `core/design_audit.py` ma NON è esposta: la copertura del suo intervallo
per la quota del tessuto è fuori banda.

**In generale.** Con pochi pazienti la potenza è bassa: «non significativo» non significa
«equivalente». Nessuna sezione modifica le etichette originali: lo strumento segnala, non
corregge. Non è una verifica biologica indipendente (citometria, sorting).

## Sintesi dei controlli

La sintesi (`core/verdict.py`) non è un verdetto sullo studio né sul lavoro di chi lo ha prodotto.
Ogni riga descrive **un controllo** e dice che cosa i dati permettono di stimare. Non esiste un
colore complessivo. Le regole leggono classi e soglie già calcolate dai moduli, senza nuovi calcoli.

| Stato | Testo | Significato |
|---|---|---|
| verde | nessun limite rilevato dalle regole | il controllo è stato eseguito e nessuna regola segnala un limite; **non** significa che la stima sia corretta |
| giallo | stima con limiti | la stima esiste, ma va letta insieme al limite indicato |
| rosso | stima non possibile con questi dati | i dati non contengono l'informazione necessaria |
| grigio | controllo non eseguito o non valutabile | non richiesto, non valutabile o bloccato da un errore d'input |

| Sezione | Controllo | Verde | Giallo | Rosso | Grigio |
|---|---|---|---|---|---|
| Disegno | ogni confronto richiesto | «stimabile», senza fattori tecnici associati | «stimabile con bassa potenza»: meno di 5 unità indipendenti, oppure p-value minimo raggiungibile > 0.05; oppure «stimabile» con un fattore tecnico fortemente associato ai due livelli (V >= 0.5) o con quell'associazione non valutabile | «non stimabile»: nessun paziente con entrambi i livelli, oppure un fattore tecnico separa i due livelli | nessun confronto richiesto, oppure un livello che non compare nei dati (errore d'input) |
| Disegno | ogni fatto strutturale | — | annidamento, esito determinato da un fattore, unità tecnica | due fattori coincidenti (uno-a-uno) | — |
| Disegno | associazioni fra fattori (escluse le coppie con un fatto strutturale) | coppie valutabili con Cramér V < 0.5 | una riga per ogni coppia con Cramér V >= 0.5 | — | coppie con V non valutabile (meno di 20 righe o, in media, meno di 2 per cella) |
| Modulo A | valutazione con split per paziente | nessuno dei limiti a destra | classi assenti da almeno un fold di test, training sottocampionato, classificatore non convergente in almeno un fold, oppure meno di 5 pazienti | — | — |
| Modulo A | valutazione con split casuale delle cellule | divario fra −0.05 e +0.05, con almeno 5 pazienti | divario < −0.05 (direzione inattesa), oppure meno di 5 pazienti | divario > +0.05: lo split casuale non stima la prestazione su pazienti nuovi | — |
| Modulo A | confronto fra modelli | mai | eseguito (solo descrittivo: nessun test calibrato) | — | non eseguito (meno di 8 pazienti, oppure `--rapido`) |
| Modulo B | eccesso di discordanza fra compartimenti | «nessun eccesso rilevato»: gli intervalli pesato e a pesi uguali includono lo zero | un intervallo interamente sopra o interamente sotto lo zero, oppure intervallo non prodotto per variabilità nulla | meno di 5 pazienti: intervallo non prodotto | — |
| Modulo B | tasso d'errore per compartimento (per convenzione) | intervallo prodotto | stima senza intervallo per un motivo diverso dal numero di pazienti (variabilità nulla, tasso 0 o 1) | meno di 5 pazienti: intervallo non prodotto | non calcolato (mappa dei marcatori o riferimento non forniti), oppure convenzione senza unità valutabili |

La frazione di CD8 non entra nella sintesi.

## Web app locale

```bash
uv run audit-sc serve          # apre http://localhost:8501
```

L'app ascolta solo su `localhost`, con la telemetria di Streamlit disattivata: nessun dato e
nessuna statistica d'uso lasciano la macchina. I file caricati restano in memoria: l'app non ne
scrive copie su disco. È pensata per una **workstation con un solo utente**: «localhost» non
protegge da altri utenti della stessa macchina o di un server condiviso. Serve Streamlit 1.51 o
successivo (versioni precedenti, provate fino alla 1.50, non accettano `width="stretch"`:
`revisione/log/streamlit_versione_minima.txt`).

Nella barra laterale ci sono due modalità:
- **Demo immediata:** metadati reali GEO per il disegno e un sottoinsieme reale di GSE125449 per il
  Modulo A (`data/demo/`); il Modulo B usa dati sintetici dichiarati;
- **Carica studio:** percorsi locali o upload di CSV/TSV, `.h5ad`, cartelle 10x Matrix Market e
  manifest VDJ.

Le sezioni sono Disegno, Modulo A, Modulo B e «Sintesi dei controlli», esportabile in Markdown o
HTML.

## Demo da riga di comando

```bash
uv run audit-sc demo --out results/demo_report.html
```

La demo esegue l'audit del disegno su metadati sintetici con la struttura di GSE278694 e i due
moduli su dati sintetici costruiti apposta: per il Modulo A un'etichetta assegnata a caso a livello
di paziente e un'impronta genica per paziente, quindi lo split casuale supera lo split per paziente
**per costruzione** (la demo lo stampa); per il Modulo B cloni T con discordanza iniettata nel
tumore e marcatori che seguono l'identità vera del clone. In quei dati tutti i cloni sono condivisi
e i marcatori separano perfettamente le identità: è uno scenario ideale.

## Uso con dati propri

Istruzioni complete, conversione da Seurat e lettura dei risultati: [`docs/GUIDA_UTENTE.md`](docs/GUIDA_UTENTE.md).

```bash
# Audit del disegno (solo metadati: CSV/TSV con una riga per campione, oppure --h5ad)
uv run audit-sc design --meta campioni.csv --patient-col patient --tissue-col tissue \
    --technical batch=run --technical protocol=protocol \
    --compare tissue:Tumor:Adjacent_normal --out results/design_report.html

# Modulo A (--rapido: senza confronto fra modelli; --max-train-cells: limite per fold)
uv run audit-sc leakage --h5ad dati.h5ad \
    --target-col celltype --patient-col patient_id --out results/leakage_report.html

# Modulo B: manifest CSV (path,patient,compartment[,library]) per i file VDJ di Cell Ranger,
# con percorsi relativi alla cartella del manifest
uv run audit-sc tcr --h5ad dati.h5ad --vdj-manifest vdj_manifest.csv \
    --patient-col patient_id --compartment-col tissue --celltype-col celltype \
    --barcode-col barcode --marker-map markers.json --reference-compartment PBMC \
    --export-flags --out results/tcr_report.html
# --export-flags -> results/dati_audited.h5ad (copia), results/dati_audit_flags.csv, results/dati_audit_clones.csv
# in alternativa ai file VDJ: --clone-col clone_id (clone già definito, es. con scirpy)

# Modulo C (esplorativo; uv sync --extra pathway)
uv run audit-sc pathways --h5ad dati.h5ad --target-col tissue --patient-col patient_id \
    --export-tables --out results/pathway_report.html
```

## Test

```bash
uv run pytest -n auto                  # suite completa (oppure: pytest -n auto, nel venv)
uv run pytest -n auto -m "not slow"    # senza le calibrazioni lunghe
```

Esiti misurati (log in `docs/sviluppo/logs/`):

| Prova | Commit | Esito |
|---|---|---|
| clone pulito della 0.9.1 (Python 3.13), `pytest --collect-only` e `pytest -m "not slow"`, senza i dati reali | 1342eed | 213 test raccolti; suite veloce **141 passed, 3 skipped**, in 3 min 46 s (`pytest_veloce_0.9.1_clone_pulito.txt`) |
| suite completa della 0.9.1 con i dati di GSE278694, esecuzione dell'autore (log non incluso) | 0.9.1 | **206 passed, 7 xfailed** (213 test) |
| copia di lavoro della 0.10.0 (non committata), suite completa con i dati di GSE278694, `pytest -n 6` | 1342eed + modifiche | **231 passed, 7 xfailed**, 0 skipped, in 24 min |
| passi della CI (`.github/workflows/test.yml`) in locale su Linux, copia pulita, Python 3.12 e 3.13, `ruff` e `pytest -m "not slow"` | 1342eed + modifiche | ruff pulito; 3.12: 166 passed, 3 skipped; 3.13: 166 passed, 3 skipped (i 3 saltati: dati reali di GSE278694 assenti) |
| clone pulito, `uv sync --extra dev`, demo e suite completa con i dati di GSE278694 (`GSE278694_DIR`) | df4f539 | demo exit 0 in 97 s; **192 passed, 7 xfailed**, 0 skipped, in 25 min 20 s |
| copia di lavoro, `pytest -m "not slow"`, dopo le correzioni del giro di chiusura | commit finale della 0.9.0 | 133 passed |
| clone pulito, `pip install -e ".[dev]"` (Python 3.13), `pytest -m "not slow"`, senza i dati reali | 69cf239 (non ripetuta) | 115 passed, 3 skipped |
| clone pulito, Python 3.12, `pytest -m "not slow"`, senza i dati reali | 69cf239 (non ripetuta) | 115 passed, 3 skipped |

Le prove con pip e con Python 3.12 non sono state ripetute dopo le correzioni (versione pilota:
una sola installazione pulita, con uv); i 3 test saltati sono quelli sui dati reali di GSE278694,
assenti in quei cloni. I 7 xfailed sono gli stimatori fuori banda descritti qui sotto. Le
correzioni del giro di chiusura (dopo df4f539) toccano colori e testi della sintesi, la
validazione delle etichette del Modulo B e i documenti: su di esse è stata rieseguita la sola
suite veloce.

Le calibrazioni dichiarano le bande nel docstring prima dell'esecuzione; una banda non si allarga
per far passare un numero, e uno stimatore fuori banda è marcato `xfail(strict=True)` e non è
esposto (uno `xpass` fa fallire la suite). Valori misurati con il codice attuale:

- **Intervallo cluster-robusto del Modulo B** (`tests/test_stats_calibration.py`): sotto H0,
  frazione di intervalli al 95% che non contengono il valore vero fra 3,6% e 6,3% (banda 2-8%) per
  5, 8, 10 e 15 pazienti in cinque scenari, fra cui tassi binari eterogenei modellati su GSE278694;
  1000 repliche per caso (`revisione/log/a1_calibrazione.txt`). Il bootstrap percentile usato prima
  dava il 14,5% con 5 pazienti nello stesso scenario.
- **Nadeau-Bengio e Wilcoxon nel regime d'uso** (LeaveOneGroupOut, 8-20 pazienti, due classificatori
  ugualmente buoni): Nadeau-Bengio 0,5-1,8% di falsi positivi (conservativo, sotto la banda),
  Wilcoxon 8,3% a 10 pazienti (sopra la banda): entrambi `xfail(strict=True)`, nessun p-value
  esposto (`revisione/log/a2_calibrazione.txt`). I test con due `DummyClassifier` a k = 3 e k = 5
  restano come controlli fuori dal regime d'uso.
- **Audit del disegno** (`tests/test_design_audit_calibration.py`): falsi allarmi del Cramér V,
  annidamento e confondimento rilevati al 100%, caso GSE278694; la copertura dell'intervallo della
  quota del tessuto è `xfail(strict=True)`.
- **Frazione di CD8** (`tests/test_cd8_propagation_calibration.py`, `tests/test_cd8_robustness.py`):
  copertura dell'IC 95% con errore simmetrico e asimmetrico, contando i rifiuti come non coprenti;
  robustezza degli scenari 0.5x/1x/2x a un errore non rappresentativo.

`tests/test_verdict.py` fissa ogni regola della «Sintesi dei controlli» con oggetti risultato veri.
`tests/test_input_errors.py` verifica che chiavi duplicate, input malformati e scelte d'ordine
diano un errore chiaro o un risultato indipendente dall'ordine. `tests/test_real_data_gse278694.py`
gira solo se i dati di GSE278694 sono sulla macchina (variabile `GSE278694_DIR`, oppure una cartella
`pdac-ml` accanto alla repo); altrimenti i suoi 3 test vengono saltati.

## Struttura

```
core/                 motore analitico, installabile e testabile senza Streamlit
  design_audit.py     audit del disegno e del confondimento
  leakage_audit.py    Modulo A (matrice sparsa, HVG e SVD nel fold)
  tcr_validation.py   Modulo B (convenzioni del tasso d'errore, flag per cellula, match dei barcode)
  pathway_audit.py    Modulo C (esplorativo: LightGBM, SHAP, arricchimento)
  gene_sets.py        lettura dei gene set locali (GMT); data/gene_sets/: MSigDB v2025.1.Hs
  cd8_propagation.py  frazione di CD8 con propagazione dell'errore (sperimentale, solo CLI)
  stats.py            intervallo cluster-robusto, Nadeau-Bengio, Wilcoxon, Holm, bootstrap percentile
  verdict.py          «Sintesi dei controlli»: regole di visualizzazione, nessun calcolo
  io.py               lettura di CSV/TSV, cartelle 10x Matrix Market e manifest VDJ
  synthetic.py        generatori di dati sintetici (demo e test)
  report.py           report HTML autocontenuto e report Markdown
  i18n.py             lingua dei messaggi e del report (italiano di default, inglese con --lang en)
app.py                web app locale Streamlit (file sottile: tutta la logica è in core/)
cli.py                riga di comando: demo, design, leakage, tcr, pathways, serve
.streamlit/           configurazione: solo localhost, telemetria disattivata
data/demo/            dati pubblici GEO ridotti, usati dalla demo della web app
tests/                test e calibrazioni (fixtures/: riferimenti di regressione)
validation/           verifiche su GSE278694 (fedeltà del porting, diagnostiche) e results/
validation_esterna/   validazione esterna su tre dataset GEO (criteri, report, verifiche indipendenti)
revisione/            criteri, registro e risultati della revisione che ha portato alla 0.9
docs/                 guida per l'utente e metodi (anche in inglese: *.en.md); img/: figure;
                      sviluppo/: documenti interni e log delle suite
analisi/              script, criteri e riproduci.sh dell'analisi per l'articolo (calibrazione,
                      confronti, Modulo C su dati reali, 29 dataset pubblici)
LICENSE               licenza MIT
```

## Riproduzione delle analisi dell'articolo

`analisi/` contiene gli script, i criteri scritti prima di ogni esecuzione e `riproduci.sh`. Si copia
la cartella fuori dalla repo (scrive dati e risultati accanto a sé, circa 45 GB) e si lancia
`REPO=/percorso/genomic-audit-mvp ./riproduci.sh`.

## Provenienza della logica statistica

La correzione di Nadeau-Bengio, il cluster bootstrap e lo stimatore di discordanza a coppie del
Modulo B sono stati portati (generalizzati: nomi di colonna configurabili) da un progetto
precedente di ricerca su un dataset scRNA-seq + TCR-seq di adenocarcinoma duttale pancreatico.
Nella revisione che ha portato alla versione 0.9 il bootstrap percentile è stato sostituito, per gli intervalli
esposti, dall'intervallo t cluster-robusto, perché con pochi pazienti non era calibrato.

## Autore e contesto

**Emanuele Colasanto.** Il progetto nasce dal caso studio dell'autore su GSE278694
(scRNA-seq e scTCR-seq di adenocarcinoma duttale pancreatico), svolto per l'esame di Machine
Learning e pubblicato in [progetto-ml](https://github.com/colasantoemanuele-cloud/progetto-ml):
i controlli che lì erano serviti per un solo dataset sono stati generalizzati in uno strumento
riutilizzabile.

Chi usa i dati citati in questa repo deve citare gli articoli di origine, non questo progetto:

- **GSE278694** — Chen M-M et al., «Integrated single-cell and spatial transcriptomics uncover
  distinct cellular subtypes involved in neural invasion in pancreatic cancer», *Cancer Cell*
  2025;43(9):1656-1676.e10, doi:10.1016/j.ccell.2025.06.020 (SuperSeries con scRNA-seq GSE278688
  e scTCR-seq GSE300435). I dati non sono inclusi nella repo.
- **GSE125449** — Ma L. et al., «Tumor Cell Biodiversity Drives Microenvironmental Reprogramming
  in Liver Cancer», *Cancer Cell* 2019;36(4):418-430.e6.
- **GSE132465** — Lee H.-O. et al., «Lineage-dependent gene expression programs influence the
  immune landscape of colorectal cancer», *Nature Genetics* 52:594-603, 2020.
- **GSE131907** — Kim N. et al., «Single-cell RNA sequencing demonstrates the molecular and
  cellular reprogramming of metastatic lung adenocarcinoma», *Nature Communications* 11:2285, 2020.

I dati GEO in `data/demo/` sono dati pubblici ridistribuiti in forma ridotta per la demo: origine
e riduzione sono descritte in [`data/demo/README.md`](data/demo/README.md).

## Licenza

Codice distribuito con licenza [MIT](LICENSE). I dati in `data/demo/` restano dei rispettivi
autori e sono ridistribuiti alle condizioni di NCBI GEO (vedi `data/demo/README.md`).
