"""Sintesi dei controlli: regole dichiarate, applicate ai risultati già calcolati.

La sintesi non è una nuova stima e non è un giudizio sullo studio né sul lavoro di chi lo ha
prodotto. Ogni riga descrive UN controllo con uno di quattro stati:

- verde,  «nessun limite rilevato dalle regole»: il controllo è stato eseguito e nessuna delle
  regole scritte qui sotto segnala un limite. NON significa che la stima sia corretta: le
  regole non vedono le ipotesi biologiche, la qualità delle etichette o i limiti dichiarati;
- giallo, «stima con limiti»: la stima esiste, ma va letta insieme al limite indicato
  (compresi i fatti strutturali del disegno);
- rosso,  «stima non possibile con questi dati»: i dati non contengono l'informazione che
  servirebbe per quella stima (compreso: meno pazienti del minimo per un intervallo);
- grigio, «controllo non eseguito o non valutabile»: non richiesto, non valutabile oppure
  bloccato da un errore d'input (es. un livello che non esiste).

Il verde non compare mai per un controllo con un fatto strutturale, non eseguito, non
valutabile, rifiutato o fuori dal regime calibrato. Non esiste un colore complessivo per
sezione o per studio: ogni sezione riporta solo quanti controlli sono in ciascuno stato. Le
regole sono scritte in RULES (mostrate nella web app e nel report) e non cambiano nessun
calcolo: leggono le classi e le soglie già prodotte dai moduli. La frazione di CD8, funzione
sperimentale disponibile solo da riga di comando, non entra nella sintesi.
"""

from __future__ import annotations

from dataclasses import dataclass

from core.design_audit import MIN_ROWS_FOR_V, MISSING_LEVEL_CLASS, ComparisonAssessment, DesignAuditResult
from core.i18n import tr as _t
from core.leakage_audit import GAP_ALERT, MIN_PATIENTS_FOR_MODEL_COMPARISON_DEFAULT, LeakageAuditResult
from core.pathway_audit import MIN_PATIENTS as MIN_PATIENTS_PATHWAY
from core.pathway_audit import PathwayAuditResult
from core.tcr_validation import BIOLOGICAL_ASSUMPTIONS, TcrValidationResult

VERDE, GIALLO, ROSSO, GRIGIO = "verde", "giallo", "rosso", "grigio"
# Modulo A: sotto questo numero di pazienti la soglia di rumore del divario (GAP_ALERT, provata con
# 19 pazienti su GSE125449) non è verificata: nessun verde.
MIN_PATIENTS_LEAKAGE = 5
STATES = (VERDE, GIALLO, ROSSO, GRIGIO)

STATE_LABEL = {
    VERDE: "nessun limite rilevato dalle regole",
    GIALLO: "stima con limiti",
    ROSSO: "stima non possibile con questi dati",
    GRIGIO: "controllo non eseguito o non valutabile",
}

TITLE = "Sintesi dei controlli"
STATE_LABEL_EN = {
    VERDE: "no limitation detected by the rules",
    GIALLO: "estimate with limitations",
    ROSSO: "estimate not possible with these data",
    GRIGIO: "check not run or not evaluable",
}
TITLE_EN = "Summary of checks"
SECTION_EN = {"Disegno": "Design", "Modulo A": "Module A", "Modulo B": "Module B", "Modulo C": "Module C"}

# Fatti strutturali del disegno e stato con cui entrano nella sintesi
STRUCTURAL_STATE = {"uno-a-uno": ROSSO, "annidamento": GIALLO, "esito-determinato": GIALLO,
                    "unità-tecnica": GIALLO}
STRUCTURAL_NAME = {"uno-a-uno": "Fattori coincidenti", "annidamento": "Annidamento",
                   "esito-determinato": "Esito determinato da un fattore", "unità-tecnica": "Unità tecnica"}
STRUCTURAL_NAME_EN = {"uno-a-uno": "Coinciding factors", "annidamento": "Nesting",
                      "esito-determinato": "Outcome determined by a factor", "unità-tecnica": "Technical unit"}

RULES = {
    "Disegno": (
        "Un controllo per ogni confronto richiesto: verde se il confronto è «stimabile»; giallo se è "
        "«stimabile con bassa potenza» (meno di 5 unità indipendenti, oppure p-value minimo "
        "raggiungibile sopra 0.05); rosso se è «non stimabile» (nessun paziente con entrambi i "
        "livelli, oppure un fattore tecnico che separa i due livelli); grigio se un livello non "
        "compare nei metadati (errore d'input). Nessun confronto richiesto: grigio. Un controllo per "
        "ogni fatto strutturale (controlli deterministici sulla tabella): rosso per due fattori "
        "coincidenti, giallo per annidamento, esito determinato da un fattore o unità tecnica. "
        "Associazioni fra fattori (Cramér V, l'unico elemento inferenziale), escluse le coppie già "
        "coperte da un fatto strutturale: giallo per ogni coppia con V >= 0.5; grigio per le coppie "
        f"con V non valutabile (meno di {MIN_ROWS_FOR_V} righe oppure, in media, meno di 2 righe per "
        "cella); verde per le altre. Un confronto «stimabile» è giallo invece che verde se un fattore "
        "tecnico è fortemente associato ai due livelli (V >= 0.5) o se quell'associazione non è "
        "valutabile."),
    "Modulo A": (
        "Valutazione con split per paziente: giallo se almeno un fold di test ha classi assenti, se "
        "il training è stato sottocampionato o se il classificatore non è arrivato a convergenza in "
        f"almeno un fold, oppure con meno di {MIN_PATIENTS_LEAKAGE} pazienti; altrimenti verde. "
        "Valutazione con split casuale delle cellule: rosso se la sua macro-F1 supera quella dello "
        f"split per paziente di più di {GAP_ALERT:g}; giallo se è più bassa di più di {GAP_ALERT:g} "
        f"(direzione inattesa) o con meno di {MIN_PATIENTS_LEAKAGE} pazienti; altrimenti verde. "
        "Confronto fra modelli: grigio se non è stato eseguito (meno di "
        f"{MIN_PATIENTS_FOR_MODEL_COMPARISON_DEFAULT} pazienti oppure modalità rapida); giallo se è stato "
        f"eseguito, perché è solo descrittivo (nessun test calibrato con un paziente per fold)."),
    "Modulo B": (
        "Eccesso di discordanza fra compartimenti: rosso se i pazienti sono meno del minimo per un "
        "intervallo (5); giallo se l'intervallo non è stato prodotto per un altro motivo (variabilità "
        "nulla), se l'intervallo al 95% è interamente sopra o interamente sotto lo "
        "zero, oppure se lo è l'intervallo della sensibilità a pesi uguali; verde («nessun eccesso "
        "rilevato») se entrambi gli intervalli includono lo zero. Tasso d'errore per compartimento, per "
        "ogni convenzione: rosso se l'intervallo non è stato prodotto perché i pazienti sono meno di 5; "
        "giallo se la stima esiste ma l'intervallo non è stato prodotto per un altro motivo "
        "(variabilità nulla, tasso pari a 0 o 1); verde se è stato prodotto; grigio se il tasso non è "
        "stato calcolato (mappa dei marcatori o compartimento di riferimento non forniti) o se una "
        "convenzione non ha unità valutabili."),
    "Modulo C": (
        "Modulo esplorativo: nessun suo controllo è mai verde. Confronto logistica / LightGBM: grigio se "
        f"non eseguito (meno di {MIN_PATIENTS_PATHWAY} pazienti); giallo se eseguito, perché è descrittivo "
        "(nessun p-value) e la porta può aprirsi anche per soglie non lineari su un solo gene, non solo per "
        "interazioni. Spiegazione e pathway: grigio se non calcolati (porta chiusa); giallo se calcolati, "
        "perché geni e coppie descrivono il modello e non un meccanismo biologico e vanno confermati su una "
        "coorte indipendente."),
}


RULES_EN = {
    "Disegno": (
        "One check per requested comparison: green if the comparison is \"estimable\"; yellow if it is "
        "\"estimable with low power\" (fewer than 5 independent units, or minimum attainable p-value above "
        "0.05); red if it is \"not estimable\" (no patient with both levels, or a technical factor that "
        "separates the two levels); grey if a level does not appear in the metadata (input error). No "
        "comparison requested: grey. One check per structural fact (deterministic checks on the table): "
        "red for two coinciding factors, yellow for nesting, outcome determined by a factor or technical "
        "unit. Associations between factors (Cramér's V, the only inferential element), excluding pairs "
        "already covered by a structural fact: yellow for each pair with V >= 0.5; grey for pairs with V "
        f"not evaluable (fewer than {MIN_ROWS_FOR_V} rows or, on average, fewer than 2 rows per cell); "
        "green for the others. An \"estimable\" comparison is yellow instead of green if a technical "
        "factor is strongly associated with the two levels (V >= 0.5) or if that association is not "
        "evaluable."),
    "Modulo A": (
        "Per-patient split evaluation: yellow if at least one test fold has absent classes, if the training "
        "set was subsampled or if the classifier did not converge in at least one fold, or with fewer than "
        f"{MIN_PATIENTS_LEAKAGE} patients; otherwise green. Random cell split evaluation: red if its "
        f"macro-F1 exceeds that of the per-patient split by more than {GAP_ALERT:g}; yellow if it is lower "
        f"by more than {GAP_ALERT:g} (unexpected direction) or with fewer than {MIN_PATIENTS_LEAKAGE} "
        "patients; otherwise green. Model comparison: grey if it was not run (fewer than "
        f"{MIN_PATIENTS_FOR_MODEL_COMPARISON_DEFAULT} patients or quick mode); yellow if it was run, because "
        "it is descriptive only (no calibrated test with one patient per fold)."),
    "Modulo B": (
        "Discordance excess between compartments: red if there are fewer patients than the minimum for an "
        "interval (5); yellow if the interval was not produced for another reason (zero variability), if "
        "the 95% interval is entirely above or entirely below zero, or if the equal-weight sensitivity "
        "interval is; green (\"no excess detected\") if both intervals include zero. Error rate per "
        "compartment, for each convention: red if the interval was not produced because there are fewer "
        "than 5 patients; yellow if the estimate exists but the interval was not produced for another "
        "reason (zero variability, rate equal to 0 or 1); green if it was produced; grey if the rate was "
        "not computed (marker map or reference compartment not given) or if a convention has no "
        "evaluable units."),
    "Modulo C": (
        "Exploratory module: none of its checks is ever green. Logistic / LightGBM comparison: grey if not "
        f"run (fewer than {MIN_PATIENTS_PATHWAY} patients with enough cells); yellow if run, because it is "
        "descriptive (no p-value) and the gate can open also because of non-linear thresholds on a single "
        "gene, not only because of interactions. Explanation and pathways: grey if not computed (closed "
        "gate); yellow if computed, because genes and pairs describe the model and not a biological "
        "mechanism and must be confirmed in an independent cohort."),
}


def _rule(section: str) -> str:
    return _t(RULES[section], RULES_EN[section])


def title() -> str:
    """Titolo della sintesi nella lingua attiva."""
    return _t(TITLE, TITLE_EN)


def state_label(state: str) -> str:
    """Testo dello stato nella lingua attiva."""
    return _t(STATE_LABEL[state], STATE_LABEL_EN[state])


@dataclass(frozen=True)
class Check:
    """Un controllo: che cosa è stato verificato, in quale stato e con quale descrizione."""
    name: str
    state: str
    text: str

    @property
    def label(self) -> str:
        """Testo dello stato (es. «stima con limiti»), nella lingua attiva."""
        return state_label(self.state)


@dataclass(frozen=True)
class SectionSummary:
    """Controlli di una sezione, con la regola che li produce."""
    section: str
    checks: list[Check]
    rule: str

    @property
    def title(self) -> str:
        """Nome della sezione nella lingua attiva."""
        return _t(self.section, SECTION_EN.get(self.section, self.section))

    @property
    def counts(self) -> dict[str, int]:
        """Numero di controlli per stato (solo gli stati presenti, nell'ordine di STATES)."""
        return {s: n for s in STATES if (n := sum(c.state == s for c in self.checks))}

    @property
    def counts_text(self) -> str:
        """Conteggi per stato in una riga di testo."""
        return "; ".join(f"{n} × {state_label(s)}" for s, n in self.counts.items())


def _coppie(n: int) -> str:
    """«1 coppia» oppure «n coppie» (nella lingua dell'interfaccia)."""
    if n == 1:
        return _t("1 coppia", "1 pair")
    return _t(f"{n} coppie", f"{n} pairs")


def _is_structural(p) -> bool:
    """True se la coppia di fattori è annidata o coincidente (relazione strutturale)."""
    return bool(p.a_nested_in_b or p.b_nested_in_a or p.one_to_one)


def comparison_check(c: ComparisonAssessment) -> Check:
    """Controllo di un confronto richiesto. Unica fonte del suo stato: la sintesi, la tabella dei
    confronti del report HTML e quella dell'app usano tutte questa funzione."""
    name = _t(f"Confronto {c.factor}: {c.level_a} vs {c.level_b}", f"Comparison {c.factor}: {c.level_a} vs {c.level_b}")
    limits = [_t(f"'{f}' fortemente associato al confronto (Cramér V = {v:.2f})",
                 f"'{f}' strongly associated with the comparison (Cramér's V = {v:.2f})")
              for f, v in c.partial_confounders]
    if c.unassessed_technical:
        who = ", ".join(repr(f) for f in c.unassessed_technical)
        limits.append(_t(f"associazione con {who} non valutabile (tabella troppo piccola)",
                         f"association with {who} not evaluable (table too small)"))
    lim = ("; " + "; ".join(limits)) if limits else ""
    if c.classification == "stimabile":
        return Check(name, GIALLO if limits else VERDE,
                     _t(f"stimabile con {c.n_units} unità indipendenti", f"estimable with {c.n_units} independent units")
                     + lim)
    if c.classification == "stimabile con bassa potenza":
        return Check(name, GIALLO, _t(f"stimabile con bassa potenza: {c.n_units} unità indipendenti",
                                      f"estimable with low power: {c.n_units} independent units") + lim)
    if c.classification == MISSING_LEVEL_CLASS:
        return Check(name, GRIGIO, _t("errore d'input: ", "input error: ") + c.sentence.split(": ", 1)[1])
    return Check(name, ROSSO, _t("non stimabile: i due livelli non sono separabili dal paziente "
                                 "o da un fattore tecnico in questo disegno",
                                 "not estimable: the two levels cannot be separated from the patient "
                                 "or from a technical factor in this design"))


def design_summary(r: DesignAuditResult) -> SectionSummary:
    """Controlli dell'audit del disegno: confronti richiesti, fatti strutturali, associazioni."""
    checks = [comparison_check(c) for c in r.comparisons]
    if not r.comparisons:
        checks.append(Check(_t("Confronti", "Comparisons"), GRIGIO,
                            _t("nessun confronto richiesto: controllo non eseguito",
                               "no comparison requested: check not run")))
    for f in r.findings:
        if f.kind in STRUCTURAL_STATE:
            checks.append(Check(f"{_t(STRUCTURAL_NAME[f.kind], STRUCTURAL_NAME_EN[f.kind])}: {' / '.join(f.factors)}",
                                STRUCTURAL_STATE[f.kind], f.sentence))
    pairs = [p for p in r.pairs if not _is_structural(p)]
    strong = [p for p in pairs if p.v_alarm]
    not_evaluable = [p for p in pairs if p.cramer_v is None]
    evaluable = [p for p in pairs if p.cramer_v is not None and not p.v_alarm]
    for p in strong:
        checks.append(Check(_t(f"Associazione {p.factor_a} × {p.factor_b}", f"Association {p.factor_a} × {p.factor_b}"),
                            GIALLO,
                            _t(f"Cramér V = {p.cramer_v:.2f}, sopra la soglia di 0.5: l'effetto di un fattore "
                               f"è separabile dall'altro solo in parte",
                               f"Cramér's V = {p.cramer_v:.2f}, above the 0.5 threshold: the effect of one factor "
                               f"can be separated from the other only in part")))
    if evaluable:
        checks.append(Check(_t("Associazioni fra fattori", "Associations between factors"), VERDE,
                            _t(f"Cramér V sotto la soglia di 0.5 per {_coppie(len(evaluable))} "
                               f"fra quelle valutabili (non significa disegno bilanciato)",
                               f"Cramér's V below the 0.5 threshold for {_coppie(len(evaluable))} "
                               f"among the evaluable ones (it does not mean a balanced design)")))
    if not_evaluable:
        checks.append(Check(_t("Associazioni fra fattori", "Associations between factors"), GRIGIO,
                            _t(f"Cramér V non valutabile per {_coppie(len(not_evaluable))} (tabelle troppo "
                               f"piccole)",
                               f"Cramér's V not evaluable for {_coppie(len(not_evaluable))} (tables too small)")))
    return SectionSummary("Disegno", checks, _rule("Disegno"))


def leakage_summary(r: LeakageAuditResult) -> SectionSummary:
    """Controlli del Modulo A."""
    checks = []
    limits = []
    if r.grouped.n_folds_with_absent_classes:
        n = r.grouped.n_folds_with_absent_classes
        limits.append(_t(f"classi assenti in {n} fold di test", f"absent classes in {n} test folds"))
    if r.grouped.capped or r.random.capped:
        limits.append(_t("training sottocampionato per paziente", "training set subsampled by patient"))
    nc = r.grouped.n_not_converged + r.random.n_not_converged
    if nc:
        limits.append(_t(f"classificatore non convergente in {nc} fold", f"classifier not converged in {nc} folds"))
    few = r.n_patients < MIN_PATIENTS_LEAKAGE
    few_txt = _t(f"solo {r.n_patients} pazienti: con meno di {MIN_PATIENTS_LEAKAGE} la soglia di rumore "
                 f"di {GAP_ALERT:g} non è verificata",
                 f"only {r.n_patients} patients: with fewer than {MIN_PATIENTS_LEAKAGE} the noise threshold "
                 f"of {GAP_ALERT:g} is not verified")
    if few:
        limits.append(few_txt)
    base = _t(f"macro-F1 = {r.grouped.mean:.3f} ± {r.grouped.std:.3f} su {len(r.grouped.fold_scores)} fold",
              f"macro-F1 = {r.grouped.mean:.3f} ± {r.grouped.std:.3f} over {len(r.grouped.fold_scores)} folds")
    name_g = _t("Valutazione con split per paziente", "Per-patient split evaluation")
    name_r = _t("Valutazione con split casuale delle cellule", "Random cell split evaluation")
    checks.append(Check(name_g, GIALLO if limits else VERDE, base + ("; " + "; ".join(limits) if limits else "")))
    if r.gap > GAP_ALERT:
        checks.append(Check(name_r, ROSSO,
                            _t(f"su questi dati lo split casuale dà una macro-F1 più alta di {r.gap:+.3f} "
                               f"rispetto allo split per paziente: non stima la prestazione su pazienti nuovi",
                               f"on these data the random split gives a macro-F1 higher by {r.gap:+.3f} "
                               f"than the per-patient split: it does not estimate performance on new patients")))
    elif r.gap < -GAP_ALERT:
        checks.append(Check(name_r, GIALLO,
                            _t(f"su questi dati lo split casuale dà una macro-F1 più bassa di {-r.gap:.3f} "
                               f"rispetto allo split per paziente, oltre la soglia di {GAP_ALERT:g}: direzione "
                               f"inattesa (variabilità fra fold, classi assenti o pochi pazienti); il divario "
                               f"non dice nulla sul leakage",
                               f"on these data the random split gives a macro-F1 lower by {-r.gap:.3f} than the "
                               f"per-patient split, beyond the {GAP_ALERT:g} threshold: unexpected direction "
                               f"(variability between folds, absent classes or few patients); the gap says "
                               f"nothing about leakage")))
    elif few:
        checks.append(Check(name_r, GIALLO,
                            _t(f"divario rispetto allo split per paziente {r.gap:+.3f}; ",
                               f"gap relative to the per-patient split {r.gap:+.3f}; ") + few_txt))
    else:
        checks.append(Check(name_r, VERDE,
                            _t(f"divario rispetto allo split per paziente {r.gap:+.3f}, entro la soglia di "
                               f"±{GAP_ALERT:g}",
                               f"gap relative to the per-patient split {r.gap:+.3f}, within the threshold of "
                               f"±{GAP_ALERT:g}")))
    name_m = _t("Confronto fra modelli", "Model comparison")
    if r.model_comparison is None:
        checks.append(Check(name_m, GRIGIO,
                            _t(f"non eseguito (meno di {MIN_PATIENTS_FOR_MODEL_COMPARISON_DEFAULT} pazienti "
                               f"oppure modalità rapida)",
                               f"not run (fewer than {MIN_PATIENTS_FOR_MODEL_COMPARISON_DEFAULT} patients "
                               f"or quick mode)")))
    else:
        mc = r.model_comparison
        checks.append(Check(name_m, GIALLO,
                            _t(f"eseguito con un paziente alla volta fuori, ogni modello contro "
                               f"{mc.reference_model} (riferimento fissato prima); solo descrittivo: nessun "
                               f"test è calibrato in questo regime",
                               f"run leaving one patient out at a time, each model against "
                               f"{mc.reference_model} (reference fixed in advance); descriptive only: no test "
                               f"is calibrated in this regime")))
    return SectionSummary("Modulo A", checks, _rule("Modulo A"))


def tcr_summary(r: TcrValidationResult) -> SectionSummary:
    """Controlli del Modulo B."""
    d = r.discordance
    e = d.equal_weights
    name = _t("Eccesso di discordanza fra compartimenti", "Discordance excess between compartments")
    n_min = r.min_patients_for_ci
    if not d.sufficient and d.n_patients < n_min:
        checks = [Check(name, ROSSO, _t(f"intervallo non prodotto: {d.n_patients} pazienti, ne servono almeno {n_min}",
                                        f"interval not produced: {d.n_patients} patients, at least {n_min} needed"))]
    elif not d.sufficient:
        checks = [Check(name, GIALLO, _t(f"stima {d.mean_excess:+.3f}, intervallo non prodotto: {d.reason}",
                                         f"estimate {d.mean_excess:+.3f}, interval not produced: {d.reason}"))]
    else:
        txt = f"{d.mean_excess:+.3f} [{d.ci_low:+.3f}, {d.ci_high:+.3f}]"
        eq_txt = (_t(f"; pesi uguali {e.mean:+.3f} [{e.ci_low:+.3f}, {e.ci_high:+.3f}]",
                     f"; equal weights {e.mean:+.3f} [{e.ci_low:+.3f}, {e.ci_high:+.3f}]")
                  if e is not None and e.sufficient else "")
        if d.ci_low > 0:
            checks = [Check(name, GIALLO, txt + eq_txt + _t(
                ": entro lo stesso clone le etichette differiscono fra compartimenti oltre il rumore entro "
                "compartimento; le quantità calcolate da queste etichette vanno lette insieme al tasso d'errore "
                "stimato",
                ": within the same clone the labels differ between compartments beyond the within-compartment "
                "noise; quantities computed from these labels must be read together with the estimated error "
                "rate"))]
        elif d.ci_high < 0:
            checks = [Check(name, GIALLO, txt + eq_txt + _t(
                ": intervallo interamente sotto lo zero; con compartimenti di dimensioni diverse lo stimatore "
                "pesato può essere negativo anche in presenza di errori, quindi non indica assenza di errori",
                ": interval entirely below zero; with compartments of different sizes the weighted estimator "
                "can be negative even when there are errors, so it does not indicate an absence of errors"))]
        elif e is not None and e.sufficient and (e.ci_low > 0 or e.ci_high < 0):
            checks = [Check(name, GIALLO, txt + eq_txt + _t(
                ": l'intervallo pesato include lo zero, quello a pesi uguali no",
                ": the weighted interval includes zero, the equal-weight one does not"))]
        else:
            checks = [Check(name, VERDE, txt + eq_txt + _t(
                ": nessun eccesso rilevato (l'intervallo include lo zero; non dimostra l'assenza di errori)",
                ": no excess detected (the interval includes zero; it does not prove the absence of errors)"))]
    if not r.conventions:
        checks.append(Check(_t("Tasso d'errore per compartimento", "Error rate per compartment"), GRIGIO,
                            _t("non calcolato: mappa dei marcatori o compartimento di riferimento non forniti",
                               "not computed: marker map or reference compartment not given")))
    else:
        for c in r.conventions.values():
            if not c.by_compartment:
                checks.append(Check(_t(f"Tasso d'errore [{c.name}]", f"Error rate [{c.name}]"), GRIGIO,
                                    _t("nessuna unità valutabile: nessun clone ha un'identità di riferimento "
                                       "oppure nessuna cellula giudicata fuori dal compartimento di riferimento",
                                       "no evaluable unit: no clone has a reference identity, or no cell is "
                                       "judged outside the reference compartment")))
            for comp, b in c.by_compartment.items():
                n = _t(f"Tasso d'errore [{c.name}] in {comp}", f"Error rate [{c.name}] in {comp}")
                if b.sufficient:
                    checks.append(Check(n, VERDE, _t(f"{b.mean:.3f} [{b.ci_low:.3f}, {b.ci_high:.3f}], "
                                                     f"{b.n_groups} pazienti",
                                                     f"{b.mean:.3f} [{b.ci_low:.3f}, {b.ci_high:.3f}], "
                                                     f"{b.n_groups} patients")))
                elif b.n_groups < n_min:
                    checks.append(Check(n, ROSSO, _t(f"stima {b.mean:.3f}, intervallo non prodotto: {b.reason}",
                                                     f"estimate {b.mean:.3f}, interval not produced: {b.reason}")))
                else:
                    checks.append(Check(n, GIALLO, _t(f"stima {b.mean:.3f} su {b.n_groups} pazienti, intervallo "
                                                      f"non prodotto: {b.reason}",
                                                      f"estimate {b.mean:.3f} over {b.n_groups} patients, "
                                                      f"interval not produced: {b.reason}")))
    return SectionSummary("Modulo B", checks, _rule("Modulo B"))


def pathway_summary(r: PathwayAuditResult) -> SectionSummary:
    """Controlli del Modulo C (esplorativo: mai verde)."""
    name = _t("Confronto logistica / LightGBM", "Logistic / LightGBM comparison")
    name_x = _t("Geni, interazioni e pathway", "Genes, interactions and pathways")
    if not r.executed:
        checks = [Check(name, GRIGIO, r.reason)]
        return SectionSummary("Modulo C", checks, _rule("Modulo C"))
    g = r.gate
    porta = _t("aperta" if g.is_open else "chiusa", "open" if g.is_open else "closed")
    checks = [Check(name, GIALLO,
                    _t(f"Δ macro-F1 = {g.delta:+.3f} (LightGBM meglio in {g.n_better} pazienti, peggio in "
                       f"{g.n_worse}); porta {porta}; descrittivo, nessun p-value",
                       f"Δ macro-F1 = {g.delta:+.3f} (LightGBM better in {g.n_better} patients, worse in "
                       f"{g.n_worse}); gate {porta}; descriptive, no p-value"))]
    if r.explain is None:
        checks.append(Check(name_x, GRIGIO, _t("non calcolati: porta chiusa", "not computed: closed gate")))
    else:
        ex = r.explain
        n_sig = int((ex.enrichment["q"] < 0.05).sum()) if len(ex.enrichment) else 0
        forced = (_t("calcolati su richiesta con la porta chiusa; ", "computed on request with a closed gate; ")
                  if ex.forced else "")
        checks.append(Check(name_x, GIALLO,
                            _t(f"{forced}{len(ex.stable_genes)} geni stabili, {n_sig} gene set con FDR < 0.05: "
                               f"esplorativo, descrive il modello e non un meccanismo",
                               f"{forced}{len(ex.stable_genes)} stable genes, {n_sig} gene sets with FDR < 0.05: "
                               f"exploratory, it describes the model and not a mechanism")))
    return SectionSummary("Modulo C", checks, _rule("Modulo C"))


def summarize(design: DesignAuditResult | None = None, leakage: LeakageAuditResult | None = None,
              tcr: TcrValidationResult | None = None,
              pathway: PathwayAuditResult | None = None) -> list[SectionSummary]:
    """Sintesi delle sole sezioni eseguite, nell'ordine dell'interfaccia."""
    out = []
    if design is not None:
        out.append(design_summary(design))
    if leakage is not None:
        out.append(leakage_summary(leakage))
    if tcr is not None:
        out.append(tcr_summary(tcr))
    if pathway is not None:
        out.append(pathway_summary(pathway))
    return out


USE_WARNING = ("Strumento per la ricerca. Non è un dispositivo medico e non va usato per decisioni "
               "cliniche su singoli pazienti.")
USE_WARNING_EN = ("Research tool. It is not a medical device and must not be used for clinical decisions "
                  "about individual patients.")


def use_warning() -> str:
    """Avvertenza d'uso nella lingua attiva."""
    return _t(USE_WARNING, USE_WARNING_EN)


def standing_limits() -> list[str]:
    """Limiti dichiarati formalmente, sempre riportati insieme alla sintesi."""
    if _t("it", "en") == "en":
        return _standing_limits_en()
    return [
        USE_WARNING,
        "Il verde significa che nessuna delle regole scritte segnala un limite, non che la stima sia "
        "corretta. I colori descrivono i singoli controlli: non valutano lo studio e non sostituiscono la "
        "lettura dei numeri e delle definizioni di ciascuna sezione.",
        "Il Modulo B ha su dati reali una verifica di fedeltà del porting (GSE278694, il dataset su cui è "
        "nato), una validazione tecnica esterna (GSE200996) e un confronto con le proteine CD4/CD8 misurate "
        "nel sangue (GSE253723: concordanza su pochi cloni e pazienti). Non è una verifica biologica "
        "indipendente di ogni etichetta segnalata.",
        "Il Modulo C è esplorativo: il confronto fra modelli è descrittivo e geni, coppie e pathway "
        "descrivono il modello addestrato, non un meccanismo biologico.",
        BIOLOGICAL_ASSUMPTIONS,
        "I fatti strutturali del disegno sono controlli deterministici sulla tabella dei metadati; "
        "l'unico elemento inferenziale dell'audit del disegno è il Cramér V.",
        "Con pochi pazienti la potenza statistica è bassa: «non significativo» non significa "
        "«equivalente».",
        "Nessuna sezione modifica le etichette originali: lo strumento segnala, non corregge.",
    ]


def _standing_limits_en() -> list[str]:
    from core.tcr_validation import biological_assumptions
    return [
        USE_WARNING_EN,
        "Green means that none of the written rules flags a limitation, not that the estimate is correct. "
        "The colours describe single checks: they do not grade the study and do not replace reading the "
        "numbers and definitions of each section.",
        "On real data Module B has a fidelity check of the port (GSE278694, the dataset it was built on), an "
        "external technical validation (GSE200996) and a comparison with CD4/CD8 proteins measured in blood "
        "(GSE253723: agreement on few clones and patients). It is not an independent biological verification "
        "of every flagged label.",
        "Module C is exploratory: the model comparison is descriptive, and genes, pairs and pathways describe "
        "the trained model, not a biological mechanism.",
        biological_assumptions(),
        "The structural facts of the design are deterministic checks on the metadata table; the only "
        "inferential element of the design audit is Cramér's V.",
        "With few patients statistical power is low: \"not significant\" does not mean \"equivalent\".",
        "No section modifies the original labels: the tool flags, it does not correct.",
    ]
