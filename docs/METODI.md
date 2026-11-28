# Metodi

Documento per un revisore scientifico: per ogni stimatore esposto, la formula, le ipotesi, il
riferimento, la calibrazione (banda dichiarata prima dell'esecuzione e valore misurato) e i limiti.
I valori misurati sono nei file citati; le bande sono nei docstring dei test.

> Strumento per la ricerca. Non è un dispositivo medico e non va usato per decisioni cliniche su
> singoli pazienti.

## 1. Principio comune: il paziente è l'unità

Cellule, cloni e coppie clone-compartimento dello stesso paziente non sono osservazioni
indipendenti. Ogni intervallo è quindi calcolato sui pazienti, e ogni conteggio di «unità
indipendenti» conta pazienti. Sotto 5 pazienti lo strumento non produce intervalli
(`MIN_PATIENTS_FOR_CI_DEFAULT = 5`), perché la calibrazione parte da 5.

## 2. Intervallo t cluster-robusto (Modulo B)

**Dove.** Ogni intervallo del Modulo B: eccesso di discordanza (anche a pesi uguali e per coppia di
compartimenti), tasso d'errore per compartimento in entrambe le convenzioni, differenze appaiate
fra compartimenti (`core/stats.py::cluster_t_interval`).

**Stima puntuale.** Media di tutte le osservazioni, cioè media dei pazienti pesata per numero di
osservazioni: θ̂ = Σ_g S_g / N, con S_g la somma dei valori del paziente g, n_g il numero di
osservazioni, N = Σ n_g.

**Varianza.** Varianza cluster-robusta CR2 della regressione sulla sola intercetta (Bell e
McCaffrey 2002): V̂ = Σ_g e_g² / ((1 − n_g/N) N²), con e_g = S_g − θ̂ n_g la somma dei residui del
paziente g. Il fattore 1/(1 − n_g/N) è la correzione di leva del CR2 per questo modello.

**Gradi di libertà.** Bell-McCaffrey con modello di lavoro a errori indipendenti e
omoschedastici: ν = (tr M)² / tr(M²), M = A^½ K A^½, K = diag(n) − n nᵀ/N,
A = diag(1 / ((1 − n_g/N) N²)). Con pazienti di uguale dimensione ν = G − 1; con dimensioni diverse
ν < G − 1 (Imbens e Kolesár 2016).

**Intervallo.** θ̂ ± t_{ν, 0.975} √V̂. Per i tassi (valori in [0, 1]) l'intervallo è calcolato
per logit(θ̂) con il metodo delta (errore standard √V̂ / (θ̂ (1 − θ̂))) e riportato sulla scala
originale; con θ̂ = 0 o 1, o con variabilità nulla fra pazienti, nessun intervallo.

**Ipotesi.** Pazienti indipendenti; nessuna ipotesi sulla struttura entro paziente (cloni, cellule
dello stesso clone). L'approssimazione t peggiora con distribuzioni molto asimmetriche fra
pazienti: la scala logit serve a questo per i tassi.

**Calibrazione** (`tests/test_stats_calibration.py`, banda: frazione di intervalli al 95% che non
contengono il valore vero sotto H0 fra 2% e 8%; 1000 repliche per caso; 5, 8, 10 e 15 pazienti con
dimensioni diverse). Scenari: normale (3-14 osservazioni per paziente), con eterogeneità fra
pazienti, tasso per cellula modellato su GSE278694 (40-1000 cellule, tasso per paziente con media
0,09 e d.s. 0,06, cellule raggruppate in cloni), tasso per clone (5-60 unità, media 0,18, d.s.
0,125), eccesso di discordanza (13-285 coppie, metà zeri). Misurato: 3,6%-6,3% in tutti i 20 casi
(`revisione/log/a1_calibrazione.txt`). Potenza con effetto 0,5 d.s. e 10 pazienti: 0,97.

**Perché non il bootstrap percentile.** Il cluster bootstrap percentile (Davison e Hinkley 1997),
usato prima della revisione, è troppo stretto con pochi gruppi: 14,5% di intervalli che mancano il
valore vero con 5 pazienti nello scenario normale (test di calibrazione); nelle simulazioni
esplorative che hanno guidato la scelta del metodo, 18% con 5 pazienti e 9% con 10, e BCa 17% con 5
(`revisione/REGISTRO.md`, Fase 1). Il percentile resta nel codice
(`cluster_bootstrap`) solo per riprodurre i numeri del caso studio e per la frazione di CD8
sperimentale.

## 3. Eccesso di discordanza (Modulo B)

Per ogni paziente, clone T (CDR3 nucleotidica della TRB) e coppia di compartimenti A, B con almeno
2 cellule per lato:
- D_A = 1 − Σ_k n_k (n_k − 1) / (n (n − 1)): probabilità che due cellule DISTINTE del clone in A
  abbiano etichetta diversa (senza reinserimento, non distorto);
- D(A×B) = 1 − Σ_k p_{A,k} p_{B,k}: probabilità che una cellula di A e una di B abbiano etichetta
  diversa;
- eccesso pesato (stima principale): D(A×B) − (n_A D_A + n_B D_B)/(n_A + n_B);
- eccesso a pesi uguali (sensibilità): D(A×B) − (D_A + D_B)/2.

Valori attesi. L'eccesso a pesi uguali ha valore atteso ½‖p_A − p_B‖²: zero se le proporzioni di
etichette coincidono, positivo altrimenti. L'eccesso pesato ha valore atteso
w_A‖p_A‖² + w_B‖p_B‖² − p_A·p_B, zero sotto H0 ma negativo quando le proporzioni differiscono e
n_A ≠ n_B (esempio: 3 cellule nel sangue, tutte corrette, e 60 nel tumore con il 40% di errore:
circa −0,06 se le cellule sbagliate hanno tutte la stessa etichetta, circa −0,13 se si dividono in
parti uguali fra due etichette, come nel caso simulato di `tests/test_input_errors.py`, −0,131). Un intervallo pesato interamente sotto lo zero non
indica quindi assenza di errori, e la sintesi lo mostra in giallo.

**Ipotesi biologica.** Lo stesso clone ha la stessa linea CD4/CD8. Eccezioni: CD4 con CD8αα,
MAIT, NKT e γδ, doppietti T-NK, RNA ambientale specifico del compartimento. Le CD4 citotossiche, che esprimono programmi tipici delle CD8, NON sono un'eccezione: restano della linea CD4, e una loro etichetta CD8 è un errore di linea che il modulo conta correttamente; nel caso studio (progetto-ml) sono indicate come possibile causa di una parte delle chiamate CD8 sui cloni CD4 nel tumore di GSE278694. Solo
etichette di linea, non di stato.

## 4. Tasso d'errore via marcatori (Modulo B)

**Clone.** Un clone è definito entro paziente: CDR3 nucleotidica della catena TRB (stessa sequenza
nello stesso paziente, anche se in librerie diverse dello stesso paziente). In alternativa
(`--clone-col`) il clone è il valore di una colonna di `adata.obs` già calcolata, per esempio il
`clone_id` di scirpy, sempre inteso entro paziente; le cellule senza valore sono escluse.

**Identità di riferimento del clone.** Solo dal compartimento di riferimento (di solito il sangue):
almeno 3 cellule del clone (tutte le cellule del clone in quel compartimento, qualunque sia la loro
etichetta), frazione di cellule positive ai marcatori di ciascuna etichetta. Una cellula è positiva
ai marcatori di un'etichetta se **almeno uno** dei suoi geni ha conta > 0 sui conteggi grezzi interi
(per CD8T: CD8A oppure CD8B); la positività non è esclusiva (una cellula può essere positiva a CD4 e
a CD8), salvo l'opzione `--clone-marker-priority` della convenzione per clone. Identità = etichetta
con la frazione più alta se il margine sulla seconda è almeno 0,20 (confronto con tolleranza 1e-9,
perché in virgola mobile 3/5 − 2/5 = 0,1999…); con due frazioni uguali in testa il margine è 0 e il
clone non ha riferimento.

**Convenzione per cellula.** Unità = cellula di un clone con riferimento, fuori dal compartimento di
riferimento, con etichetta fra le chiavi della mappa dei marcatori; errore se l'etichetta è diversa
dall'identità.

**Convenzione per clone** (definizione del caso studio). Unità = coppia clone-compartimento con almeno 3
cellule; errore se l'etichetta di maggioranza è diversa dall'identità; le etichette fuori mappa
ammesse (default: tutte) contano come errore; con `--clone-marker-priority` la positività è
esclusiva in quell'ordine. Pareggi della maggioranza (due o più etichette con lo stesso conteggio
massimo): l'etichetta di maggioranza non è definita e l'unità è esclusa dal tasso, come nel caso studio
(progetto-ml, `10_loco.py`); il numero di pareggi è riportato accanto a ogni tasso. Come
sensibilità, `--tie-rule error` li conta come errore e `--tie-rule correct` come corretti: le due
sensibilità usano le stesse unità più i pareggi. La regola non dipende dall'ordine delle righe.

**Scelta del contig.** Si usano solo le catene TRA e TRB (altre righe, per esempio `Multi`, sono
scartate) e, se le colonne ci sono, i contig `is_cell`, `high_confidence`, `productive` e
`full_length`. Se una cellula ha più contig della stessa catena, vince quello con più UMI, poi quello
con più reads, poi la CDR3 **nucleotidica** minore in ordine alfabetico. Il caso studio teneva il primo dopo un
ordinamento per UMI non stabile: su GSE278694 155 cellule hanno una CDR3 TRB diversa e 879 una CDR3
TRA diversa. Con la regola di esclusione dei pareggi il tasso per clone (TRB) coincide comunque con
quello del caso studio; la sola unità in più (PA12, tumore) è un pareggio
(`validation/results/a1_moduleB.json`, sezione `fedelta_S5`).

Intervalli: sezione 2, su scala logit. Calibrazione: scenari «cellula» e «clone» della sezione 2.

**Relazione con scirpy e con un controllo semplice.** La definizione di clone dello strumento
coincide con quella di scirpy 0.26 con `receptor_arms="VDJ", dual_ir="primary_only"` (indice di Rand
corretto 1,000 su GSE278694 e GSE200996); la definizione di default di scirpy (tutte le catene) dà un
indice di 0,88-0,89. scirpy definisce i cloni ma non verifica la coerenza delle etichette fra
compartimenti. Un controllo semplice (identità del clone dai marcatori su tutte le cellule del clone,
senza margine) concorda con lo strumento sulle cellule giudicate da entrambi (kappa 1,0 su
GSE278694 e GSE200996) ma giudica 2,9 volte più cellule su GSE278694, perché stima l'identità anche
dalle cellule che poi giudica: il suo tasso di unità in errore scende da 0,13 a 0,09 per
circolarità. Con l'identità dal solo sangue ma senza margine il kappa è 0,90.

**Elenco dei cloni.** Con `--export-flags` lo strumento scrive anche `<nome>_audit_clones.csv`, una
riga per unità clone-compartimento della convenzione per clone (identità di riferimento, etichetta di
maggioranza, numero di cellule, errore, pareggio): la media degli errori non mancanti di un
compartimento è la stima puntuale del tasso per clone.

**Limiti delle sezioni 3-4 su dati reali.** Le formule sono calibrate su dati simulati (sezione 2),
e su dati reali il Modulo B è stato eseguito su GSE278694 (il dataset su cui è nato: verifica di
fedeltà) e su GSE200996 (validazione tecnica esterna: un'implementazione scritta solo da queste
sezioni dà gli stessi conteggi e le stesse stime, entro 1e-15; controllo negativo e sensibilità
superati; `validation_esterna_B/GSE200996/REPORT.md`). Il controllo positivo con errori iniettati
non è stato valutabile su dati reali (su GSE200996 le unità con identità CD4 erano 3). GSE139555 non
era eleggibile (`validation_esterna_B/REPORT.md`).

**Confronto con un riferimento proteico (GSE253723).** Su GSE253723 (He et al. 2024: CITE-seq e TCR
sulle stesse cellule del sangue, scRNA-seq e TCR di biopsie di colon degli stessi 13 pazienti),
criteri scritti prima del download, il modulo è stato eseguito una volta per direzione. Con il
sangue come riferimento, le 45 cellule del colon segnalate (su 531 giudicate, 12 pazienti) erano
tutte etichettate CD4T in cloni la cui identità proteica nel sangue (anticorpi CD4 e CD8, chiamata
con una mistura gaussiana per pool) è CD8: 45/45 confermate, ma in soli 7 cloni di 7 pazienti, 37
cellule da un solo clone. Sui 93 cloni con identità sia dai trascritti sia dalle proteine l'accordo è
100% (88 CD8, 5 CD4). Nella direzione opposta (biopsia come riferimento, proteina sulla cellula
giudicata) le cellule segnalate erano 3: non valutabile. Un'implementazione indipendente scritta solo
da questa sezione dà gli stessi flag su tutte le 43.588 cellule. Limite: la proteina è misurata solo
nel sangue, quindi nel colon conferma il riferimento del clone, non la singola cellula; le etichette
del sangue degli autori usano anche le proteine.

## 5. Modulo A

**Schemi.** Split per paziente: `StratifiedGroupKFold` a min(5, pazienti) fold, con shuffle e seme
0. Split casuale (controllo negativo): `StratifiedKFold` a min(5, cellule della classe più rara)
fold. Pipeline stimata sul solo training di ogni fold: CPM a 1e4 e log1p, 2000 geni a varianza più
alta, standardizzazione senza centratura; regressione logistica (C = 1, pesi bilanciati) sui geni;
random forest e gradient boosting su 50 componenti SVD. Training sottocampionato a circa 20.000
cellule per fold, con quote proporzionali per paziente (arrotondate per difetto, minimo 1).
Macro-F1 sulle sole classi presenti nel fold di test.

**Riproducibilità numerica.** La logistica usa lbfgs con le tolleranze di default di scikit-learn
(tol 1e-4, max_iter 1000) e converge in tutti i fold provati (GSE144735, 40 classi: 200-311
iterazioni; con max_iter 10.000 il risultato non cambia). Il punto in cui si ferma dipende però
dall'ordine delle somme in virgola mobile, e quindi dal numero di thread BLAS: in un fold la
macro-F1 era 0,7111 con 12 thread e 0,7186 con 1. Con tol 1e-6 la differenza scende a 0,0011 ma il
tempo sale di 7 volte. Fit e predict di ogni fold girano quindi con 1 thread BLAS (`threadpoolctl`;
OpenMP resta libero, i fold possono girare in parallelo): i numeri sono uguali su macchine con lo
stesso BLAS, qualunque sia `OMP_NUM_THREADS` o `OPENBLAS_NUM_THREADS`. Resta una sensibilità
dell'ordine di 0,01 per fold a dettagli numerici (BLAS diverso, versione di scikit-learn): è più
piccola della soglia del divario (0,05), non delle differenze fra modelli vicini. Lo stesso vale per la
logistica del Modulo C.

**Divario.** Media dello split casuale meno media dello split per paziente. Sotto ±0,05 è
considerato rumore e non se ne indica la direzione; sopra +0,05 la sintesi lo segnala in rosso,
sotto −0,05 in giallo (direzione inattesa: variabilità fra fold, classi assenti o pochi pazienti).
Con meno di 5 pazienti nessuna riga del Modulo A è verde: la soglia è stata provata solo con 19
pazienti (GSE125449). La soglia è una scelta dichiarata, non una stima.

**Nessun intervallo per la macro-F1.** I punteggi dei fold sono correlati (training sovrapposti): la
deviazione standard fra fold non è una stima valida dell'incertezza, e il rapporto fra le due
deviazioni standard è riportato come descrittivo.

**Confronto fra modelli.** Con almeno 8 pazienti, `LeaveOneGroupOut`; ogni modello contro la
regressione logistica, fissata come riferimento prima di vedere i dati. Esposto: differenza delle
medie e numero di pazienti in cui il modello fa meglio, peggio o uguale. **Nessun p-value esposto.**

**Calibrazione dei test nel regime d'uso** (`tests/test_stats_calibration.py`; banda di falsi
positivi sotto H0 fra 2% e 8%; 400 repliche; 8, 10, 15, 20 pazienti con 15-60 cellule; due
regressioni logistiche su metà diverse e scambiabili delle feature, quindi ugualmente buone in
aspettativa e addestrate sugli stessi training):

| Test | 8 | 10 | 15 | 20 | Esito |
|---|---|---|---|---|---|
| Nadeau e Bengio (2003), rapporto fra le medie n_test/n_train | 0,018 | 0,007 | 0,007 | 0,005 | fuori banda (conservativo): `xfail(strict=True)`, non esposto |
| Wilcoxon appaiato | 0,060 | 0,083 | 0,072 | 0,045 | fuori banda a 10: `xfail(strict=True)`, non esposto |
| t appaiato non corretto (solo contrasto) | 0,065 | 0,077 | 0,080 | 0,043 | in banda, non usato |

Valori in `revisione/log/a2_calibrazione.txt`. In LeaveOneGroupOut le differenze fra fold sono
quasi scorrelate, mentre la correzione di Nadeau-Bengio assume una correlazione n_test/n_train e
quasi raddoppia la varianza. Il metodo di Wilcoxon è scelto esplicitamente (esatto senza pareggi;
permutazione esatta dei segni con pareggi fino a 13 coppie; approssimazione normale oltre).

**Stabilità delle spiegazioni.** Jaccard fra i 50 geni con coefficiente più grande nei fold:
descrittivo, senza soglia.

**Relazione con scikit-learn.** Il nucleo del Modulo A è una pipeline scikit-learn
(`StratifiedGroupKFold`, `StratifiedKFold`, `LeaveOneGroupOut`, `LogisticRegression`): riscritta a
mano in una ventina di righe dà le stesse macro-F1 su GSE125449 (differenze ≤ 0,0012 in 2 fold su
10). Lo strumento aggiunge il controllo negativo affiancato, la soglia dichiarata del divario, la
macro-F1 sulle sole classi presenti nel fold, il preprocessing dentro il fold, il confronto
descrittivo fra modelli e il report. La pratica comune di calcolare geni variabili e PCA una volta su
tutte le cellule e poi usare GroupKFold dà su GSE125449 una macro-F1 per paziente più bassa (0,678
contro 0,779) e un divario quasi doppio (+0,211 contro +0,116).

## 6. Audit del disegno

**Fatti strutturali** (deterministici): costante, identificativo di riga, annidamento (ogni livello
di A in un solo livello di B), uno-a-uno, esito determinato da un fattore, unità tecnica (fattore
tecnico 1:1 con la coppia paziente-tessuto). Sono controlli sulla tabella, non stime.

**Cramér V** con la correzione del bias di Bergsma (2013):
φ̃² = max(0, χ²/n − (k−1)(r−1)/(n−1)), r̃ = r − (r−1)²/(n−1), k̃ = k − (k−1)²/(n−1),
V = √(φ̃² / min(k̃−1, r̃−1)). Valutabile solo con almeno 20 righe e in media almeno 2 righe per cella
(n/(r c) ≥ 2); allarme a V ≥ 0,5 se la coppia non ha un fatto strutturale. La soglia di 20 righe
è il foglio più piccolo calibrato: con 10-12 righe i falsi allarmi sotto fattori indipendenti
superano il 5% (0,096 a 10 righe, 2×2, simulazione del revisore indipendente, giro 1). Un
confronto «stimabile» è segnalato in giallo se un fattore tecnico è fortemente associato ai due
livelli o se quell'associazione non è valutabile.

**Calibrazione** (`tests/test_design_audit_calibration.py`, `revisione/log/design_calibrazione.txt`):
- fattori indipendenti, 80 righe: almeno un allarme in 1/200 repliche (banda 0-5%);
- fattori indipendenti, fogli da 20, 30 e 40 righe con 2 o 3 livelli: allarmi per coppia valutabile
  0,0%-0,7% (banda 0-5%, 400 repliche per caso);
- annidamento e confondimento paziente-esito iniettati: rilevati 200/200;
- potenza (3×3, 60 righe, una sola configurazione): 0,02 a V = 0,3; 0,46 a V = 0,5; 0,98 a V = 0,7.

**Confronti.** Appaiato se almeno un paziente ha entrambi i livelli (unità = pazienti con entrambi;
p-value minimo di Wilcoxon esatto 2/2^k); altrimenti fra pazienti solo per un esito a livello di
paziente (p-value minimo di Mann-Whitney esatto 2/C(n_a+n_b, n_a)), non stimabile per tessuto e
fattori tecnici. Bassa potenza sotto 5 unità o con p-value minimo sopra 0,05 (con 5 coppie la
potenza a 0,05 è nulla). Un fattore tecnico che separa perfettamente i due livelli rende il
confronto non stimabile.

**Relazione con limma e scPower.** Per i confronti entro paziente il controllo di stimabilità
coincide con `limma::nonEstimable` sul modello ~ paziente + fattori tecnici + fattore: su quattro
dataset (10 confronti) entrambi danno «non stimabile» negli stessi 4 casi. Per gli esiti a livello di
paziente quel modello li dichiara non stimabili, mentre lo strumento li valuta fra pazienti: con
limma bisogna scegliere il modello giusto per ogni confronto. Uno strumento di potenza come scPower
(Schmid et al. 2021) stima la potenza di un disegno stimabile ma non controlla il confondimento: sugli
stessi dati dà una potenza fra 0,30 e 0,74 anche ai 4 confronti non stimabili. I due controlli sono
complementari.

**Scomposizione della varianza.** Implementata (metodo dei momenti su pseudobulk) ma non esposta:
la copertura dell'intervallo della quota del tessuto è 1,000, fuori dalla banda [0,90; 0,99]
(`xfail(strict=True)`).

## 7. Frazione di CD8 (sperimentale)

Inversione di una matrice di confusione 2×3 (vera CD4/CD8 → chiamata CD4/CD8/altro) stimata sulle
cellule con riferimento e aggregata fra pazienti; ricampionamento dei pazienti (schema del bootstrap
percentile) e Beta(n_CD8 + ½, n_CD4 + ½) per i conteggi; tre scenari di errore (0.5x, 1x, 2x).
Rifiuto se J < 0,2 o il suo intervallo include lo zero, e se la frazione osservata cade fuori
dall'intervallo invertibile [b4/(a4+b4), b8/(a8+b8)] (prima della revisione veniva troncata).
Calibrazione nella banda [0,90; 0,99] solo quando l'errore delle cellule con riferimento è
rappresentativo degli altri; con errore non rappresentativo nessuno scenario garantisce la
copertura (`tests/test_cd8_robustness.py`). Solo da riga di comando (`--sperimentale-cd8`).

## 8. Modulo C: interazioni non lineari e pathway (esplorativo)

**Domanda.** In un task di classificazione con almeno 8 pazienti, un modello non lineare fa meglio
della regressione logistica del Modulo A sugli stessi geni, valutati per paziente? Se sì, quali geni
usa, quali coppie di geni interagiscono nel modello e a quali gene set appartengono i geni stabili?
Il modulo nasce dalla domanda di dedurre pathway dalle classificazioni in cui la logistica non può
rappresentare interazioni fra geni. Tutto è esplorativo e lo dichiara in ogni output.

**Porta** (`core/pathway_audit.py`). LeaveOneGroupOut per paziente; in ogni fold, stimati sul solo
training, log-CPM (1e4), i 2.000 geni a varianza più alta e il limite di 20.000 cellule
(sottocampionamento per paziente, come il Modulo A). Riferimento: la regressione logistica del
Modulo A (C = 1, pesi bilanciati, standardizzazione senza centratura). Modello non lineare: LightGBM
(Ke et al. 2017; 300 alberi, learning rate 0,05, 31 foglie, almeno 20 cellule per foglia,
sottocampionamento 0,8 delle cellule e 0,5 dei geni, pesi bilanciati, seme 0), sugli stessi geni (non
su componenti SVD, per poterli interpretare). Macro-F1 sulle classi presenti nel paziente lasciato
fuori. Porta aperta se Δ = media(LightGBM) − media(logistica) ≥ 0,03 **e** LightGBM fa meglio in più
pazienti di quanti in cui fa peggio. Soglia e tutti i parametri della sezione fissati e scritti
prima di eseguire il modulo su dati reali. Nessun p-value: i
test sui fold di LeaveOneGroupOut non sono calibrati (sezione 5). Prima della porta sono esclusi i
pazienti con meno di 200 cellule (`MIN_CELLS_PER_PATIENT`, ricavato dalla calibrazione, sezione 8.1;
modificabile con `--min-cells-per-patient`): il risultato elenca gli esclusi e quante cellule
avevano. Se restano meno di 8 pazienti il modulo non viene eseguito.

**Che cosa misura la porta, e che cosa no.** Un Δ positivo indica un vantaggio non lineare, che può
venire da interazioni fra geni ma anche da soglie non lineari su un solo gene: su dati sintetici con
un effetto additivo debole su un solo gene LightGBM supera la logistica di circa 0,03 senza alcuna
interazione (`tests/test_pathway_audit.py`, docstring). Il controllo con i termini di interazione
(sotto) serve a distinguere i due casi. Nello studio di calibrazione (sezione 8.1) la porta si apre
senza differenze vere nel 20-30% dei casi con 50 cellule per paziente (fuori dalla banda dichiarata),
e quasi sempre con un effetto additivo senza interazioni quando le cellule di training sono poche.

**Importanza e geni stabili.** I 2.000 geni più variabili sono ricalcolati una volta su tutte le
cellule senza usare le etichette: sono l'universo dell'arricchimento. StratifiedGroupKFold a 5 fold
per paziente (seme 0); in ogni fold LightGBM sul training (limite 20.000) e importanza per
permutazione (Breiman 2001; Fisher et al. 2019) sulle cellule dei pazienti di test (al più 2.000,
stratificate per classe e paziente): aumento della log-loss pesata per bilanciare le classi, 3
permutazioni per gene. I geni mai usati dagli alberi hanno importanza 0 senza permutarli (la
predizione non cambia). Un gene è **stabile** se è fra i primi 100 per importanza, con importanza
positiva, in almeno 4 fold su 5.

**Interazioni.** LightGBM rifatto sui 50 geni con importanza media più alta, su tutte le cellule
(limite 20.000); valori di interazione SHAP (TreeExplainer, Lundberg et al. 2020) su 1.000 cellule
stratificate per classe e paziente. Punteggio di una coppia (i, j) = 2 × media sulle cellule di
|φ_ij| (sommata sulle classi se più di 2). Sui 2.000 geni il calcolo non è fattibile: la matrice
delle interazioni ha 1.000 × 2.000 × 2.000 valori per classe (32 GB in doppia precisione). Tempo e
picco di memoria del processo sono riportati.

**Controllo delle interazioni.** Regressione logistica sui 2.000 geni più, come colonne aggiunte, i
prodotti dei valori log-CPM delle prime 10 coppie (poi standardizzati con gli altri geni), con gli
stessi fold della porta. Quota del divario chiusa = (F1(logistica + interazioni) − F1(logistica)) /
(F1(LightGBM) − F1(logistica)). Le coppie sono scelte su tutti i pazienti: la quota è un limite
superiore (ottimistica).

**Arricchimento.** Test ipergeometrico unilaterale dei geni stabili contro l'universo dei 2.000 geni;
gene set Hallmark, Reactome e GO Biological Process di MSigDB v2025.1.Hs (Liberzon et al. 2015),
distribuiti con lo strumento (`core/data/gene_sets/`, licenza CC BY 4.0), quindi senza rete; solo i
set con 5-500 geni nell'universo; FDR di Benjamini e Hochberg (1995) separata per collezione;
riportati i set con FDR < 0,05. L'utente può passare i propri file GMT.

**Limiti.** Con 8-20 pazienti la porta è rumorosa; l'importanza per permutazione divide il peso fra
geni correlati e dipende dal modello; un'interazione SHAP descrive il modello addestrato, non un
meccanismo; l'arricchimento dipende dall'universo e dalla soglia di stabilità, e i geni più variabili
sono già arricchiti in alcune funzioni rispetto al genoma. Un risultato va confermato su una coorte
indipendente.

### 8.1 Calibrazione

Dati sintetici (`core/synthetic.make_interaction_dataset`, 200 geni, due classi); 8, 12 e 20
pazienti; 50 o 200 cellule per paziente; 10 repliche per cella (semi 0-9); la porta è calcolata con
le funzioni dello strumento (stessi fold, modelli e soglia), senza la spiegazione. Banda dichiarata
prima dell'esecuzione: porta aperta sotto il nullo (XOR con effetto 0) ≤ 0,10 per ogni cella con
≥ 8 pazienti. Valori misurati:

| Scenario | 50 cellule/paziente (8 / 12 / 20 pazienti) | 200 cellule/paziente (8 / 12 / 20) |
|---|---|---|
| nullo (XOR, effetto 0) | **0,3 / 0,3 / 0,2 (fuori banda)** | 0,1 / 0,0 / 0,0 |
| XOR, effetto 1 | 0,2 / 0,1 / 0,4 | 0,0 / 0,3 / 0,4 |
| XOR, effetto 2 | 0,6 / 0,9 / 1,0 | 0,9 / 1,0 / 1,0 |
| additivo, effetto 1 (nessuna interazione) | 1,0 / 1,0 / 0,9 | 1,0 / 0,5 / 0,3 |
| additivo, effetto 2 (nessuna interazione) | 1,0 / 1,0 / 0,9 | 1,0 / 0,1 / 0,0 |

Due conseguenze. (1) Con 50 cellule per paziente la macro-F1 per paziente è rumorosa (deviazione
standard di Δ sotto il nullo 0,05 con 8 pazienti, contro 0,02 con 200 cellule) e la porta si apre
per caso nel 20-30% delle repliche: la banda non è rispettata. La soglia Δ non è stata cambiata;
è stato aggiunto un minimo di cellule per paziente, ricavato e confermato con semi nuovi (sotto). (2) Senza alcuna interazione la porta si apre quasi sempre quando le cellule di
training sono poche: LightGBM sceglie i due geni informativi fra 200, la logistica con C = 1 no. La
porta misura quindi un vantaggio di LightGBM, non un'interazione; a distinguere i due casi è il
controllo con i termini di prodotto. Con la coppia vera (XOR, porta aperta, 2-3 repliche per cella)
la quota chiusa va da 0,27 a 2,12 (sopra 1: la logistica con il prodotto supera LightGBM).
Script: `analisi/script/C1_calibrazione.py`; i file (`risultati/C1/C.csv`) si rigenerano con `analisi/riproduci.sh`.

**Minimo di cellule per paziente.** Regola scritta prima delle esecuzioni (`analisi/criteri/
C1b_minimo_cellule_moduloC.md`): il minimo è la più piccola densità fra 50, 100, 150 e 200 cellule per
paziente con porta aperta sotto il nullo ≤ 0,10 a 8, 12 e 20 pazienti (semi 0-9), poi confermata con
50 repliche e semi nuovi; se la conferma fallisce si passa alla densità successiva con altri semi.

| Cellule per paziente | Derivazione, semi 0-9 (8 / 12 / 20 pazienti) | Conferma, 50 repliche (8 / 12 / 20) |
|---|---|---|
| 50 | 0,3 / 0,3 / 0,2 | — |
| 100 | 0,2 / 0,0 / 0,0 | — |
| 150 | 0,0 / 0,0 / 0,0 | semi 1000-1049: **0,12** / 0,06 / 0,00 (fallita) |
| 200 | 0,1 / 0,0 / 0,0 | semi 2000-2049: 0,08 / 0,02 / 0,00 (superata) |

Con 150 cellule la derivazione (10 repliche) sembrava sufficiente, ma la conferma con 50 repliche dava
0,12 a 8 pazienti (intervallo di Wilson al 95% 0,06-0,24): dieci repliche non bastano a distinguere 0,0
da 0,1. Con 200 cellule la conferma è nella banda (0,08, intervallo 0,03-0,19); il limite superiore
dell'intervallo resta sopra 0,10. Con un'interazione forte (XOR, effetto 2) la porta si apre in 10
repliche su 10 a ogni numerosità. Il minimo è necessario, non sufficiente: nei dati sintetici le due
classi sono bilanciate dentro ogni paziente, e con classi sbilanciate la macro-F1 per paziente è più
rumorosa.

## 9. Riferimenti

- Bell R. M., McCaffrey D. F. (2002). Bias reduction in standard errors for linear regression with
  multi-stage samples. *Survey Methodology* 28(2):169-181.
- Imbens G. W., Kolesár M. (2016). Robust standard errors in small samples: some practical advice.
  *Review of Economics and Statistics* 98(4):701-712.
- Cameron A. C., Miller D. L. (2015). A practitioner's guide to cluster-robust inference.
  *Journal of Human Resources* 50(2):317-372.
- Nadeau C., Bengio Y. (2003). Inference for the generalization error. *Machine Learning*
  52(3):239-281.
- Bergsma W. (2013). A bias-correction for Cramér's V and Tschuprow's T. *Journal of the Korean
  Statistical Society* 42(3):323-328.
- Davison A. C., Hinkley D. V. (1997). *Bootstrap Methods and their Application*. Cambridge
  University Press (bootstrap sui gruppi, intervalli percentile e BCa).
- Holm S. (1979). A simple sequentially rejective multiple test procedure. *Scandinavian Journal
  of Statistics* 6(2):65-70.
- Ke G. et al. (2017). LightGBM: a highly efficient gradient boosting decision tree. *Advances in
  Neural Information Processing Systems* 30.
- Lundberg S. M. et al. (2020). From local explanations to global understanding with explainable AI
  for trees. *Nature Machine Intelligence* 2:56-67.
- Breiman L. (2001). Random forests. *Machine Learning* 45:5-32 (importanza per permutazione).
- Fisher A., Rudin C., Dominici F. (2019). All models are wrong, but many are useful. *Journal of
  Machine Learning Research* 20(177):1-81.
- Liberzon A. et al. (2015). The Molecular Signatures Database Hallmark gene set collection. *Cell
  Systems* 1(6):417-425.
- Benjamini Y., Hochberg Y. (1995). Controlling the false discovery rate. *Journal of the Royal
  Statistical Society B* 57(1):289-300.
- Schmid K. T. et al. (2021). Design and power analysis for multi-sample single cell genomics
  experiments. *Nature Communications* 12:6625 (scPower).
- Ritchie M. E. et al. (2015). limma powers differential expression analyses for RNA-sequencing and
  microarray studies. *Nucleic Acids Research* 43(7):e47.
- Sturm G. et al. (2020). Scirpy: a Scanpy extension for analyzing single-cell T-cell receptor-
  sequencing data. *Bioinformatics* 36(18):4817-4818.
- He J. Y. et al. (2024). Dysregulation of CD4+ and CD8+ resident memory T, myeloid, and stromal cells
  in steroid-experienced, checkpoint inhibitor colitis. *Journal for ImmunoTherapy of Cancer*
  12:e008628 (GSE253723).
