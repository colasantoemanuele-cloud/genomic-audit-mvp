"""Report HTML autocontenuto (grafici inline come data URI, nessuna dipendenza esterna
al momento dell'apertura del file) e report Markdown, per un ricercatore clinico non tecnico:
ogni numero è accompagnato da una frase che ne spiega il significato pratico. La frazione di CD8
sperimentale non compare nei report (revisione, A7).
"""

from __future__ import annotations

import base64
import html
import io
from datetime import UTC, datetime
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from core.design_audit import DesignAuditResult
from core.i18n import language
from core.i18n import tr as _t
from core.leakage_audit import GAP_ALERT, LeakageAuditResult, ModelComparisonResult
from core.pathway_audit import FDR_ALPHA, PathwayAuditResult, exploratory_note
from core.tcr_validation import MarkerErrorResult, TcrValidationResult, biological_assumptions
from core.verdict import (
    GIALLO,
    GRIGIO,
    ROSSO,
    SectionSummary,
    comparison_check,
    design_summary,
    leakage_summary,
    pathway_summary,
    standing_limits,
    summarize,
    tcr_summary,
    title,
    use_warning,
)

_CSS = """
body { font-family: -apple-system, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
       max-width: 900px; margin: 2rem auto; padding: 0 1.5rem; color: #1a1a1a; line-height: 1.5; }
h1 { font-size: 1.6rem; border-bottom: 3px solid #1b9e77; padding-bottom: .4rem; }
h2 { font-size: 1.25rem; margin-top: 2.5rem; color: #1b6e5c; }
h3 { font-size: 1.05rem; margin-top: 1.5rem; }
.card { background: #f7f9f9; border: 1px solid #dde5e3; border-radius: 8px; padding: 1rem 1.3rem; margin: 1rem 0; }
.verdict-yes { border-left: 5px solid #1b9e77; }
.verdict-no { border-left: 5px solid #999; }
.verdict-warn { border-left: 5px solid #d95f02; }
table { border-collapse: collapse; width: 100%; margin: .8rem 0; font-size: .92rem; }
th, td { text-align: left; padding: .35rem .6rem; border-bottom: 1px solid #e2e8e6; }
th { background: #eef3f2; }
.narrative { font-size: .97rem; color: #333; }
img { max-width: 100%; height: auto; display: block; margin: .8rem 0; }
.tag { display: inline-block; padding: .1rem .5rem; border-radius: 4px; font-size: .8rem;
       font-weight: 600; }
.tag-ok { background: #dff3ec; color: #0f6848; }
.tag-warn { background: #fdecdc; color: #a34c05; }
.tag-verde { background: #dff3ec; color: #0f6848; }
.tag-giallo { background: #fbf0cf; color: #7a5a00; }
.tag-rosso { background: #fbe0dd; color: #96261c; }
.tag-grigio { background: #e8ebee; color: #48525e; }
.footer { margin-top: 3rem; padding-top: 1rem; border-top: 1px solid #ddd; font-size: .85rem; color: #666; }
.warning { background: #fff4e5; border: 1px solid #f0c27b; border-radius: 8px; padding: .7rem 1rem; font-weight: 600; }
"""


def _QTY_HEAD() -> str:  # noqa: N802
    return _t("<table><tr><th>Quantità</th><th>Valore</th><th>Cosa significa</th></tr>",
              "<table><tr><th>Quantity</th><th>Value</th><th>What it means</th></tr>")


def _fig_to_data_uri(fig) -> str:
    """Converte la figura in PNG incorporato come data URI e la chiude."""
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=140, bbox_inches="tight")
    plt.close(fig)
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode("ascii")


# --------------------------------------------------------------------------- #
# Audit del disegno
# --------------------------------------------------------------------------- #
def _card_class(summary: SectionSummary) -> str:
    """Colore del bordo della scheda: verde solo se TUTTI i controlli della sezione sono verdi;
    grigio se qualcuno non è stato eseguito o non è valutabile; arancione negli altri casi."""
    states = {c.state for c in summary.checks}
    if states & {ROSSO, GIALLO}:
        return "verdict-warn"
    return "verdict-no" if GRIGIO in states else "verdict-yes"


def _limits_section() -> str:
    """Sezione HTML dei limiti dichiarati."""
    items = "".join(f"<li>{html.escape(x)}</li>" for x in standing_limits())
    return (f'<h2>{_t("Limiti dichiarati", "Declared limitations")}</h2>'
            f'<div class="card verdict-no"><ul class="narrative">{items}</ul></div>')


def _summary_section(sections: list[SectionSummary]) -> str:
    """Sezione HTML della sintesi dei controlli: una riga per controllo e le regole di ogni sezione."""
    rows = "".join(
        f"<tr><td>{html.escape(s.title)}</td><td>{html.escape(c.name)}</td>"
        f'<td><span class="tag tag-{c.state}">{html.escape(c.label)}</span></td>'
        f"<td>{html.escape(c.text)}</td></tr>" for s in sections for c in s.checks)
    rules = "".join(f"<li><b>{html.escape(s.title)}</b>: {html.escape(s.rule)}</li>" for s in sections)
    intro = _t("Ogni riga descrive un controllo e dice che cosa i dati permettono di stimare. Non è un giudizio "
               "sullo studio né sul lavoro di chi lo ha prodotto, e non esiste un colore complessivo.",
               "Each row describes one check and says what the data allow to estimate. It is not a judgement on "
               "the study or on the work of those who produced it, and there is no overall colour.")
    head = _t("<th>Sezione</th><th>Controllo</th><th>Stato</th><th>Descrizione</th>",
              "<th>Section</th><th>Check</th><th>State</th><th>Description</th>")
    return (f"<h2>{title()}</h2>"
            f'<div class="card verdict-no"><p class="narrative">{intro}</p>'
            f"<table><tr>{head}</tr>{rows}</table>"
            f'<p class="narrative">{_t("Regole:", "Rules:")}</p><ul class="narrative">{rules}</ul></div>')


_KIND_LABEL = {
    "annidamento": "annidamento", "uno-a-uno": "fattori coincidenti",
    "esito-determinato": "esito determinato da un fattore", "unità-tecnica": "unità tecnica",
    "costante": "fattore costante", "identificatore": "identificativo di campione",
}
_KIND_LABEL_EN = {
    "annidamento": "nesting", "uno-a-uno": "coinciding factors",
    "esito-determinato": "outcome determined by a factor", "unità-tecnica": "technical unit",
    "costante": "constant factor", "identificatore": "sample identifier",
}
_CLASS_EN = {"stimabile": "estimable", "stimabile con bassa potenza": "estimable with low power",
             "non stimabile": "not estimable", "livello assente": "level absent"}
_DESIGN_EN = {"appaiato (entro paziente)": "paired (within patient)", "fra pazienti": "between patients"}


def _cls(c: str) -> str:
    return _t(c, _CLASS_EN.get(c, c))


def _design_section(result: DesignAuditResult) -> str:
    """Sezione HTML dell'audit del disegno: confronti richiesti, fatti strutturali, Cramér V e note."""
    structural = [f for f in result.findings
                  if f.kind in ("annidamento", "uno-a-uno", "esito-determinato", "unità-tecnica")]
    verdict_cls = "verdict-warn" if structural else _card_class(design_summary(result))
    roles = ", ".join(f"{html.escape(c)} ({html.escape(r)})" for c, r in result.roles.items())
    parts = [
        _t("<h2>Audit del disegno e del confondimento</h2>", "<h2>Audit of design and confounding</h2>"),
        f'<div class="card {verdict_cls}">',
        '<p class="narrative">' + _t(
            f"Unità analizzate: {result.n_rows} righe dei metadati. Fattori: {roles}. "
            "Questo controllo guarda solo la struttura del disegno (chi è stato misurato come, "
            "quando, in quale tessuto): non usa l'espressione genica e non giudica il lavoro di "
            "chi ha disegnato lo studio. Rende espliciti i limiti che il disegno pone alle "
            "conclusioni.",
            f"Units analysed: {result.n_rows} metadata rows. Factors: {roles}. This check only looks at the "
            "structure of the design (who was measured how, when, in which tissue): it does not use gene "
            "expression and does not judge the work of those who designed the study. It makes explicit the "
            "limits that the design places on the conclusions.") + "</p>",
    ]
    if result.comparisons:
        parts.append(_t("<h3>Confronti richiesti</h3>", "<h3>Requested comparisons</h3>"))
        parts.append(_t("<table><tr><th>Confronto</th><th>Classe</th><th>Disegno</th>"
                        "<th>Unità indipendenti</th><th>Cosa significa</th></tr>",
                        "<table><tr><th>Comparison</th><th>Class</th><th>Design</th>"
                        "<th>Independent units</th><th>What it means</th></tr>"))
        for c in result.comparisons:
            tag = f"tag-{comparison_check(c).state}"  # stesso stato della riga nella sintesi
            parts.append(
                f"<tr><td>{html.escape(c.factor)}: {html.escape(c.level_a)} vs {html.escape(c.level_b)}</td>"
                f'<td><span class="tag {tag}">{html.escape(_cls(c.classification))}</span></td>'
                f"<td>{html.escape(_t(c.design, _DESIGN_EN.get(c.design, c.design)))}</td><td>{c.n_units}</td>"
                f"<td>{html.escape(c.sentence)}</td></tr>")
        parts.append("</table>")
    parts.append(_t("<h3>Fatti strutturali del disegno</h3>", "<h3>Structural facts of the design</h3>"))
    parts.append('<p class="narrative">' + _t(
        "Controlli deterministici sulla tabella dei metadati, utili come lista di verifica: non sono stime. "
        "L'unico elemento inferenziale di questa sezione è il Cramér V.",
        "Deterministic checks on the metadata table, useful as a checklist: they are not estimates. The only "
        "inferential element of this section is Cramér's V.") + "</p>")
    if structural:
        parts.append("<ul>" + "".join(
            f"<li><b>{html.escape(_t(_KIND_LABEL[f.kind], _KIND_LABEL_EN[f.kind]))}</b>: {html.escape(f.sentence)}</li>"
            for f in structural) + "</ul>")
    else:
        parts.append('<p class="narrative">' + _t(
            "Nessun annidamento, coincidenza o esito determinato da un singolo fattore.",
            "No nesting, coincidence or outcome determined by a single factor.") + "</p>")
    other = [f for f in result.findings if f.kind in ("costante", "identificatore")]
    if other:
        parts.append('<p class="narrative">' + " ".join(html.escape(f.sentence) for f in other) + "</p>")
    if result.pairs:
        parts.append(_t("<h3>Associazione fra coppie di fattori (Cramér V corretto di Bergsma)</h3>",
                        "<h3>Association between pairs of factors (Bergsma-corrected Cramér's V)</h3>"))
        parts.append(_t("<table><tr><th>Coppia</th><th>V</th><th>Cosa significa</th></tr>",
                        "<table><tr><th>Pair</th><th>V</th><th>What it means</th></tr>"))
        for pr in result.pairs:
            v = _t("non valutabile", "not evaluable") if pr.cramer_v is None else f"{pr.cramer_v:.2f}"
            parts.append(f"<tr><td>{html.escape(pr.factor_a)} × {html.escape(pr.factor_b)}</td>"
                         f"<td>{v}</td><td>{html.escape(pr.sentence)}</td></tr>")
        parts.append("</table>")
    for note in result.notes:
        parts.append(f'<p class="narrative"><i>{html.escape(note)}</i></p>')
    parts.append("</div>")
    return "".join(parts)


# --------------------------------------------------------------------------- #
# Modulo A
# --------------------------------------------------------------------------- #
def _leakage_chart(result: LeakageAuditResult) -> str:
    """Grafico a barre della macro-F1 media ± dev. std dei due split, come data URI."""
    fig, ax = plt.subplots(figsize=(5, 3.5))
    labels = [_t("Split per paziente", "Per-patient split"),
              _t("Split casuale\n(controllo negativo)", "Random split\n(negative control)")]
    means = [result.grouped.mean, result.random.mean]
    stds = [result.grouped.std, result.random.std]
    ax.bar(labels, means, yerr=stds, capsize=6, color=["#1b9e77", "#d95f02"], alpha=0.85)
    ax.set_ylabel("macro-F1")
    ax.set_ylim(0, min(1.05, max(means) + max(stds) + 0.15))
    ax.set_title(_t("Modulo A", "Module A") + f" — {html.escape(result.task)}")
    fig.tight_layout()
    return _fig_to_data_uri(fig)


def _model_comparison_chart(mc: ModelComparisonResult) -> str:
    """Grafico a barre orizzontali della macro-F1 media ± dev. std per modello, come data URI."""
    names = list(mc.scores)
    means = np.array([mc.scores[n].mean for n in names])
    stds = np.array([mc.scores[n].std for n in names])
    order = np.argsort(means)
    fig, ax = plt.subplots(figsize=(5.5, 0.6 * len(names) + 1.3))
    ax.barh(np.array(names)[order], means[order], xerr=stds[order], capsize=4,
            color="#7570b3", alpha=0.85)
    ax.set_xlabel(_t("macro-F1 (LeaveOneGroupOut, un paziente alla volta)",
                     "macro-F1 (LeaveOneGroupOut, one patient at a time)"))
    fig.tight_layout()
    return _fig_to_data_uri(fig)


def _leakage_section(result: LeakageAuditResult) -> str:
    """Sezione HTML del Modulo A: numeri con il loro significato, grafico e confronto fra modelli (o il
    motivo per cui non è eseguito)."""
    verdict_cls = _card_class(leakage_summary(result))
    tag = ('<span class="tag tag-warn">' + _t(f"divario oltre la soglia di ±{GAP_ALERT:g}",
                                              f"gap beyond the ±{GAP_ALERT:g} threshold") + "</span>"
           if abs(result.gap) > GAP_ALERT else
           '<span class="tag tag-ok">' + _t(f"divario entro la soglia di ±{GAP_ALERT:g}",
                                            f"gap within the ±{GAP_ALERT:g} threshold") + "</span>")
    html_parts = [
        _t("<h2>Modulo A — Audit del leakage per paziente</h2>", "<h2>Module A — Patient-level leakage audit</h2>"),
        f'<div class="card {verdict_cls}">',
        f"<p>{tag}</p>",
        f'<p class="narrative">{html.escape(result.narrative)}</p>',
        _QTY_HEAD(),
        _t(f"<tr><td>Cellule totali</td><td>{result.n_cells:,}</td>"
           f"<td>Numero di cellule usate per questo task, dopo aver escluso quelle senza etichetta.</td></tr>",
           f"<tr><td>Total cells</td><td>{result.n_cells:,}</td>"
           f"<td>Number of cells used for this task, after excluding those without a label.</td></tr>"),
        _t(f"<tr><td>Pazienti</td><td>{result.n_patients}</td>"
           f"<td>Unità statistica indipendente: con più pazienti la stima è meno variabile.</td></tr>",
           f"<tr><td>Patients</td><td>{result.n_patients}</td>"
           f"<td>Independent statistical unit: with more patients the estimate is less variable.</td></tr>"),
        _t(f"<tr><td>Classi</td><td>{result.n_classes}</td><td>Categorie del task di classificazione.</td></tr>",
           f"<tr><td>Classes</td><td>{result.n_classes}</td><td>Categories of the classification task.</td></tr>"),
        _t(f"<tr><td>Divario sulla media</td><td>{result.gap:+.3f}</td>"
           f"<td>macro-F1 dello split casuale (non valido) meno quella dello split per paziente. Entro "
           f"±{GAP_ALERT:g} è considerato rumore e non se ne indica la direzione.</td></tr>",
           f"<tr><td>Gap of the means</td><td>{result.gap:+.3f}</td>"
           f"<td>macro-F1 of the random split (not valid) minus that of the per-patient split. Within "
           f"±{GAP_ALERT:g} it is considered noise and its direction is not given.</td></tr>"),
        _t(f"<tr><td>Rapporto delle deviazioni standard fra fold</td><td>{result.std_ratio:.2f}</td>"
           f"<td>Descrittivo: con pochi fold correlati la deviazione standard fra fold non è una stima "
           f"valida dell'incertezza sulla prestazione.</td></tr>",
           f"<tr><td>Ratio of standard deviations between folds</td><td>{result.std_ratio:.2f}</td>"
           f"<td>Descriptive: with few correlated folds the standard deviation between folds is not a valid "
           f"estimate of the uncertainty on performance.</td></tr>"),
        "</table>",
        f'<img src="{_leakage_chart(result)}" alt="{_t("Confronto macro-F1 fra split", "macro-F1 by split")}">',
        "</div>",
    ]
    if result.model_comparison is not None:
        mc = result.model_comparison
        html_parts.append(_t("<h3>Confronto fra modelli (LeaveOneGroupOut)</h3>",
                             "<h3>Model comparison (LeaveOneGroupOut)</h3>"))
        threshold = (getattr(result, "settings", {}) or {}).get("min_patients_for_model_comparison", 8)
        rm, bm = html.escape(mc.reference_model), html.escape(mc.best_model)
        html_parts.append('<p class="narrative">' + _t(
            f"Con almeno {threshold} pazienti (questo dataset ne ha "
            f"{result.n_patients}), il confronto fra modelli lascia fuori un paziente alla volta. Ogni "
            f"modello è confrontato con <b>{rm}</b>, il riferimento fissato "
            f"prima di vedere i dati. Il confronto è <b>descrittivo</b>: nessun p-value, perché i test "
            f"disponibili (Nadeau-Bengio, Wilcoxon) non sono calibrati con un paziente per fold e 8-20 "
            f"pazienti (vedi docs/METODI.md). Macro-F1 media più alta: "
            f"<b>{bm}</b> ({mc.scores[mc.best_model].mean:.3f}).",
            f"With at least {threshold} patients (this dataset has {result.n_patients}), the model comparison "
            f"leaves one patient out at a time. Each model is compared with <b>{rm}</b>, the reference fixed "
            f"before seeing the data. The comparison is <b>descriptive</b>: no p-value, because the available "
            f"tests (Nadeau-Bengio, Wilcoxon) are not calibrated with one patient per fold and 8-20 patients "
            f"(see docs/METHODS.en.md). Highest mean macro-F1: <b>{bm}</b> "
            f"({mc.scores[mc.best_model].mean:.3f}).") + "</p>")
        html_parts.append(f'<img src="{_model_comparison_chart(mc)}" alt="{_t("Confronto fra modelli", "Model comparison")}">')
        ref = mc.scores[mc.reference_model]
        html_parts.append(_t(
            f"<table><tr><th>Modello</th><th>macro-F1</th><th>Δ vs {rm}</th>"
            "<th>Pazienti in cui fa meglio / peggio / uguale</th></tr>"
            f"<tr><td>{rm} (riferimento)</td><td>{ref.mean:.3f}</td><td>—</td><td>—</td></tr>",
            f"<table><tr><th>Model</th><th>macro-F1</th><th>Δ vs {rm}</th>"
            "<th>Patients where it does better / worse / equal</th></tr>"
            f"<tr><td>{rm} (reference)</td><td>{ref.mean:.3f}</td><td>—</td><td>—</td></tr>"))
        for comp in mc.comparisons:
            html_parts.append(
                f"<tr><td>{html.escape(comp.model)}</td><td>{comp.mean_macro_f1:.3f}</td>"
                f"<td>{comp.delta_vs_reference:+.3f}</td><td>{comp.n_better} / {comp.n_worse} / "
                f"{comp.n_ties}</td></tr>"
            )
        html_parts.append("</table>")
    else:
        settings = getattr(result, "settings", {}) or {}
        if settings.get("min_patients_for_model_comparison", 8) <= result.n_patients:
            why = _t("escluso su richiesta (opzione --rapido).", "excluded on request (option --rapido).")
        else:
            k = settings.get("min_patients_for_model_comparison", 8)
            why = _t(f"servono almeno {k} pazienti, questo dataset ne ha {result.n_patients}.",
                     f"at least {k} patients are needed, this dataset has {result.n_patients}.")
        html_parts.append('<p class="narrative">' + _t("Confronto fra modelli non eseguito: ",
                                                       "Model comparison not run: ") + f"{why}</p>")
    return "".join(html_parts)


# --------------------------------------------------------------------------- #
# Modulo B
# --------------------------------------------------------------------------- #
def _discordance_chart(result: TcrValidationResult) -> str | None:
    """Eccesso di discordanza con IC95% per coppia di compartimenti, come data URI; None se non ci sono
    coppie."""
    d = result.discordance
    if d.by_compartment_pair.empty:
        return None
    rows = d.by_compartment_pair
    labels = [f"{a} ↔ {b}" for a, b in zip(rows.comp_a, rows.comp_b)]
    excess = rows.excess.values
    lo, hi = rows.ci_low.values, rows.ci_high.values
    y = np.arange(len(labels))
    fig, ax = plt.subplots(figsize=(6.2, 0.55 * len(labels) + 1.3))
    xerr = np.vstack([np.nan_to_num(excess - lo, nan=0), np.nan_to_num(hi - excess, nan=0)])
    ax.errorbar(excess, y, xerr=xerr, fmt="o", capsize=4, color="#d95f02")
    ax.axvline(0, ls="--", c="k", lw=0.8)
    ax.set_yticks(y, labels)
    ax.set_xlabel(_t("eccesso di discordanza (IC95%, intervallo t cluster-robusto sui pazienti)",
                     "discordance excess (95% CI, cluster-robust t interval over patients)"))
    fig.tight_layout()
    return _fig_to_data_uri(fig)


def _marker_error_chart(m: MarkerErrorResult) -> str | None:
    """Tasso d'errore per compartimento con IC95% (solo compartimenti con IC prodotto), come data URI; None
    se non ce n'è nessuno."""
    comps = [c for c, r in m.by_compartment.items() if r.sufficient]
    if not comps:
        return None
    means = [m.by_compartment[c].mean for c in comps]
    lo = [m.by_compartment[c].ci_low for c in comps]
    hi = [m.by_compartment[c].ci_high for c in comps]
    yerr = [[max(0, mm - ll) for mm, ll in zip(means, lo)], [max(0, hh - mm) for mm, hh in zip(means, hi)]]
    fig, ax = plt.subplots(figsize=(5, 3.5))
    ax.bar(comps, means, yerr=yerr, capsize=5, color="#d95f02", alpha=0.85)
    ax.set_ylabel(_t("tasso d'errore dell'etichetta", "label error rate"))
    ax.set_title(_t("riferimento: ", "reference: ") + html.escape(m.reference_compartment))
    fig.tight_layout()
    return _fig_to_data_uri(fig)


def _units(n: int) -> str:
    return _t(f"{n} unità", f"{n} units")


def _tcr_section(result: TcrValidationResult) -> str:
    """Sezione HTML del Modulo B: discordanza, tassi d'errore per convenzione e copertura dei flag per
    cellula."""
    d = result.discordance
    if not d.sufficient:
        tag = ('<span class="tag tag-warn">' + _t("intervallo non prodotto: ", "interval not produced: ")
               + f"{html.escape(d.reason)}</span>")
    elif d.ci_low > 0:
        tag = '<span class="tag tag-warn">' + _t("eccesso di discordanza sopra lo zero",
                                                 "discordance excess above zero") + "</span>"
    elif d.ci_high < 0:
        tag = '<span class="tag tag-warn">' + _t("intervallo interamente sotto lo zero",
                                                 "interval entirely below zero") + "</span>"
    else:
        tag = '<span class="tag tag-ok">' + _t("nessun eccesso rilevato", "no excess detected") + "</span>"
    # bordo verde solo se ogni controllo della sezione è verde
    verdict_cls = _card_class(tcr_summary(result))

    html_parts = [
        _t("<h2>Modulo B — Verifica dell'annotazione via TCR</h2>", "<h2>Module B — Annotation check via TCR</h2>"),
        f'<div class="card {verdict_cls}">',
        f"<p>{tag}</p>",
        f'<p class="narrative"><i>{html.escape(biological_assumptions())}</i></p>',
        _QTY_HEAD(),
        ((_t("<tr><td>Match dei barcode VDJ</td>", "<tr><td>VDJ barcode match</td>")
          + f"<td>{result.barcode_match.fraction:.1%}</td><td>{html.escape(result.barcode_match.sentence)}</td></tr>")
         if result.barcode_match else ""),
        _t(f"<tr><td>Cellule con TCR</td><td>{result.n_cells_with_tcr:,}</td>"
           f"<td>Cellule per cui è stato ricostruito un clonotipo (catena TRB rilevata).</td></tr>",
           f"<tr><td>Cells with TCR</td><td>{result.n_cells_with_tcr:,}</td>"
           f"<td>Cells for which a clonotype was reconstructed (TRB chain detected).</td></tr>"),
        _t(f"<tr><td>Coppie clone-compartimenti confrontabili</td><td>{d.n_pairs:,}</td>"
           f"<td>Ogni riga confronta lo stesso clone T in due compartimenti diversi.</td></tr>",
           f"<tr><td>Comparable clone-compartment pairs</td><td>{d.n_pairs:,}</td>"
           f"<td>Each row compares the same T-cell clone in two different compartments.</td></tr>"),
        _t(f"<tr><td>Pazienti che contribuiscono</td><td>{d.n_patients}</td>"
           f"<td>L'unità statistica indipendente è il paziente, non il clone: i cloni di uno stesso "
           f"paziente non sono osservazioni indipendenti.</td></tr>",
           f"<tr><td>Contributing patients</td><td>{d.n_patients}</td>"
           f"<td>The independent statistical unit is the patient, not the clone: clones of the same patient "
           f"are not independent observations.</td></tr>"),
    ]
    if d.sufficient:
        val = f"{d.mean_excess:+.3f} [{d.ci_low:+.3f}, {d.ci_high:+.3f}]"
        html_parts.append(_t(
            f"<tr><td>Eccesso di discordanza</td><td>{val}</td>"
            f"<td>Quanto più spesso le cellule dello stesso clone T ricevono etichette diverse fra "
            f"compartimenti rispetto al rumore entro un compartimento. Zero nell'intervallo = nessun "
            f"eccesso rilevato. Con compartimenti di dimensioni molto diverse può essere negativo anche "
            f"in presenza di errori: vedi la riga sotto.</td></tr>",
            f"<tr><td>Discordance excess</td><td>{val}</td>"
            f"<td>How much more often cells of the same T-cell clone receive different labels across "
            f"compartments than the noise within a compartment. Zero in the interval = no excess detected. "
            f"With compartments of very different sizes it can be negative even when there are errors: see "
            f"the row below.</td></tr>"))
        e = d.equal_weights
        if e is not None:
            val = (f"{e.mean:+.3f} [{e.ci_low:+.3f}, {e.ci_high:+.3f}]" if e.sufficient
                   else f"{e.mean:+.3f} " + _t("(intervallo non prodotto)", "(interval not produced)"))
            html_parts.append(_t(
                f"<tr><td>Sensibilità a pesi uguali</td><td>{val}</td><td>Stessa misura con i due "
                f"compartimenti pesati allo stesso modo: il valore atteso è ½‖pA − pB‖², zero solo se le "
                f"proporzioni di etichette coincidono e mai negativo.</td></tr>",
                f"<tr><td>Equal-weight sensitivity</td><td>{val}</td><td>Same measure with the two "
                f"compartments weighted equally: the expected value is ½‖pA − pB‖², zero only if the label "
                f"proportions coincide and never negative.</td></tr>"))
    html_parts.append("</table>")
    html_parts.append(f'<p class="narrative">{html.escape(result.narrative)}</p>')

    chart = _discordance_chart(result)
    if chart:
        alt = _t("Eccesso di discordanza per coppia di compartimenti", "Discordance excess per compartment pair")
        html_parts.append(f'<img src="{chart}" alt="{alt}">')
        html_parts.append(_t(
            "<table><tr><th>Coppia di compartimenti</th><th>Coppie clone-comp.</th><th>Pazienti</th>"
            "<th>Eccesso [IC95%]</th></tr>",
            "<table><tr><th>Compartment pair</th><th>Clone-comp. pairs</th><th>Patients</th>"
            "<th>Excess [95% CI]</th></tr>"))
        for r in d.by_compartment_pair.itertuples():
            if r.sufficient:
                val = f"{r.excess:+.3f} [{r.ci_low:+.3f}, {r.ci_high:+.3f}]"
            else:
                val = f"{r.excess:+.3f}, " + _t("intervallo non prodotto", "interval not produced")
            html_parts.append(
                f"<tr><td>{html.escape(r.comp_a)} ↔ {html.escape(r.comp_b)}</td>"
                f"<td>{r.n_pairs}</td><td>{r.n_patients}</td><td>{val}</td></tr>"
            )
        html_parts.append("</table>")

    if result.conventions:
        html_parts.append(_t("<h3>Tasso d'errore per compartimento (marcatori canonici)</h3>",
                             "<h3>Error rate per compartment (canonical markers)</h3>"))
        ref = html.escape(result.marker_error.reference_compartment if result.marker_error else "")
        html_parts.append(
            '<p class="narrative">' + _t(
                f"Identità di riferimento del clone stimata SOLO dal compartimento '{ref}', confrontata con "
                f"l'etichetta assegnata negli altri compartimenti. Lo stesso confronto può essere contato in "
                f"modi diversi: ogni numero è riportato con la sua convenzione, e le convenzioni sono affiancate.",
                f"Reference identity of the clone estimated ONLY from compartment '{ref}', compared with the "
                f"label assigned in the other compartments. The same comparison can be counted in different ways: "
                f"each number is reported with its convention, and the conventions are shown side by side.")
            + "</p><ul>"
            + "".join(f"<li><b>{html.escape(c.name)}</b>: {html.escape(c.definition)}</li>"
                      for c in result.conventions.values()) + "</ul>")
        if result.marker_error is not None:
            chart2 = _marker_error_chart(result.marker_error)
            if chart2 and "cell" in result.conventions:
                alt = _t("Tasso d'errore per compartimento (per cellula)", "Error rate per compartment (per cell)")
                html_parts.append(f'<img src="{chart2}" alt="{html.escape(alt)}">')
        names = list(result.conventions)
        comps = sorted({c for conv in result.conventions.values() for c in conv.by_compartment})

        def fmt(res, ties=None):
            """Cella di testo: media con IC, pazienti e unità, o il motivo per cui l'IC non è prodotto; «—» se
            ``res`` è None."""
            if res is None:
                return "—"
            units = _units(res.n_obs) + (_t(f"; unità in pareggio: {ties}", f"; tied units: {ties}")
                                         if ties is not None else "")
            if not res.sufficient:
                return f"{res.mean:.3f} (" + _t("IC non prodotto", "CI not produced") + f": {html.escape(res.reason)}; {units})"
            return (f"{res.mean:.3f} [{res.ci_low:.3f}, {res.ci_high:.3f}], {res.n_groups} "
                    + _t("pazienti", "patients") + f", {units}")
        html_parts.append("<table><tr><th>" + _t("Compartimento", "Compartment") + "</th>" + "".join(
            "<th>" + _t("convenzione", "convention") + f" {html.escape(n)}</th>" for n in names) + "</tr>")
        for comp in comps:
            html_parts.append(f"<tr><td>{html.escape(comp)}</td>" + "".join(
                f"<td>{fmt(result.conventions[n].by_compartment.get(comp), (result.conventions[n].n_ties or {}).get(comp))}</td>"
                for n in names) + "</tr>")
        pairs = sorted({p for conv in result.conventions.values() for p in conv.paired_differences})
        for a, b in pairs:
            cells_txt = []
            for n in names:
                v = result.conventions[n].paired_differences.get((a, b))
                cells_txt.append("—" if v is None else
                                 fmt(v[0]).replace(f"{v[0].mean:.3f}", f"{v[0].mean:+.3f}", 1)
                                 .replace(_units(v[0].n_obs), _t(f"{v[1]} cloni", f"{v[1]} clones")))
            html_parts.append("<tr><td>" + _t("differenza", "difference")
                              + f" {html.escape(a)} − {html.escape(b)} " + _t("(stessi cloni)", "(same clones)") + "</td>"
                              + "".join(f"<td>{t}</td>" for t in cells_txt) + "</tr>")
        html_parts.append("</table>")

    if result.cell_flags is not None:
        f = result.cell_flags
        n = len(f)
        n_ref = int(f["audit_reference_label"].notna().sum())
        n_eval = int(f["audit_label_vs_reference"].notna().sum())
        n_disc = int(f["audit_label_vs_reference"].fillna(False).astype(bool).sum())
        html_parts.append(_t("<h3>Flag per cellula</h3>", "<h3>Per-cell flags</h3>"))
        html_parts.append('<p class="narrative">' + _t(
            f"Il controllo produce due colonne per cellula, esportabili in una "
            f"copia dell'AnnData (<code>*_audited.h5ad</code>) e in un CSV: "
            f"<code>audit_reference_label</code> (identità del clone stimata nel sangue) e "
            f"<code>audit_label_vs_reference</code> (l'etichetta assegnata discorda da quell'identità). "
            f"Le etichette originali non vengono modificate. Copertura: {n_ref:,} cellule su {n:,} "
            f"({n_ref / n:.1%}) hanno un'identità di riferimento; {n_eval:,} ({result.flag_coverage:.1%}) "
            f"sono valutabili, e di queste {n_disc:,} sono discordanti. Tutte le altre sono NA: "
            f"lo strumento non poteva verificarle (nessun TCR, clone senza cellule sufficienti nel "
            f"riferimento, etichetta fuori dalla marker_map, o cellula del compartimento di "
            f"riferimento). NA non significa \"corretta\".",
            f"The check produces two columns per cell, exportable in a copy of the AnnData "
            f"(<code>*_audited.h5ad</code>) and in a CSV: <code>audit_reference_label</code> (clone identity "
            f"estimated in blood) and <code>audit_label_vs_reference</code> (the assigned label disagrees with "
            f"that identity). The original labels are not modified. Coverage: {n_ref:,} cells out of {n:,} "
            f"({n_ref / n:.1%}) have a reference identity; {n_eval:,} ({result.flag_coverage:.1%}) are "
            f"evaluable, and of these {n_disc:,} are discordant. All the others are NA: the tool could not "
            f"check them (no TCR, clone without enough cells in the reference, label outside the marker_map, "
            f"or cell of the reference compartment). NA does not mean \"correct\".") + "</p>")

    html_parts.append("</div>")
    return "".join(html_parts)


# --------------------------------------------------------------------------- #
# Modulo C
# --------------------------------------------------------------------------- #
def _gate_chart(r: PathwayAuditResult) -> str:
    g = r.gate
    fig, ax = plt.subplots(figsize=(6.5, 3.2))
    x = np.arange(len(g.patients))
    ax.plot(x, g.lr_scores, "o", color="#7570b3", label=_t("regressione logistica", "logistic regression"))
    ax.plot(x, g.nl_scores, "s", color="#d95f02", label="LightGBM")
    for i in x:
        ax.plot([i, i], [g.lr_scores[i], g.nl_scores[i]], color="#bbb", lw=1, zorder=0)
    ax.set_xticks(x, g.patients, rotation=60, fontsize=7)
    ax.set_ylabel(_t("macro-F1 (paziente lasciato fuori)", "macro-F1 (left-out patient)"))
    ax.set_ylim(0, 1.02)
    ax.legend(fontsize=8, loc="lower right")
    ax.set_title(_t("Δ medio", "mean Δ") + f" = {g.delta:+.3f}", fontsize=10)
    return _fig_to_data_uri(fig)


def _df_table(df, cols: dict[str, str], fmt: dict[str, str] | None = None, n: int = 15) -> str:
    fmt = fmt or {}
    head = "".join(f"<th>{html.escape(v)}</th>" for v in cols.values())
    rows = []
    for _, row in df.head(n).iterrows():
        cells = []
        for c in cols:
            v = row[c]
            cells.append(f"<td>{html.escape(format(v, fmt[c]) if c in fmt else str(v))}</td>")
        rows.append("<tr>" + "".join(cells) + "</tr>")
    return f"<table><tr>{head}</tr>{''.join(rows)}</table>"


def _pathway_section(r: PathwayAuditResult) -> str:
    cls = _card_class(pathway_summary(r))
    parts = [_t("<h2>Modulo C — Interazioni non lineari e pathway (esplorativo)</h2>",
                "<h2>Module C — Non-linear interactions and pathways (exploratory)</h2>"),
             f'<div class="card {cls}"><p><span class="tag tag-giallo">' + _t("esplorativo", "exploratory")
             + "</span></p>",
             f'<p class="narrative">{html.escape(r.narrative)}</p>']
    if not r.executed:
        parts.append("</div>")
        return "".join(parts)
    g = r.gate
    lr_m, nl_m = np.mean(g.lr_scores), np.mean(g.nl_scores)
    parts.append(_QTY_HEAD() + _t(
        f"<tr><td>Cellule / pazienti / classi</td><td>{r.n_cells:,} / {r.n_patients} / {len(r.classes)}</td>"
        "<td>Il paziente è l'unità: ogni fold lascia fuori un paziente.</td></tr>"
        f"<tr><td>macro-F1 logistica / LightGBM</td><td>{lr_m:.3f} / {nl_m:.3f}</td>"
        "<td>Media sui pazienti lasciati fuori; stessi geni (i 2.000 più variabili del training).</td></tr>"
        f"<tr><td>Δ (LightGBM − logistica)</td><td>{g.delta:+.3f}</td><td>Porta aperta se Δ ≥ {g.threshold:g} e "
        f"LightGBM fa meglio in più pazienti che peggio ({g.n_better} contro {g.n_worse}). Descrittivo.</td></tr>",
        f"<tr><td>Cells / patients / classes</td><td>{r.n_cells:,} / {r.n_patients} / {len(r.classes)}</td>"
        "<td>The patient is the unit: each fold leaves one patient out.</td></tr>"
        f"<tr><td>macro-F1 logistic / LightGBM</td><td>{lr_m:.3f} / {nl_m:.3f}</td>"
        "<td>Mean over the left-out patients; same genes (the 2,000 most variable of the training set).</td></tr>"
        f"<tr><td>Δ (LightGBM − logistic)</td><td>{g.delta:+.3f}</td><td>Gate open if Δ ≥ {g.threshold:g} and "
        f"LightGBM does better in more patients than worse ({g.n_better} vs {g.n_worse}). Descriptive.</td></tr>")
        + "</table>")
    parts.append(f'<img src="{_gate_chart(r)}" alt="{_t("macro-F1 per paziente", "macro-F1 per patient")}">')
    ex = r.explain
    if ex is None:
        parts.append(f'<p class="narrative">{html.escape(exploratory_note())}</p></div>')
        return "".join(parts)
    if ex.forced:
        parts.append('<p class="warning">' + _t(
            "Spiegazione calcolata su richiesta esplicita con la porta chiusa (uso previsto: controllo positivo). "
            "Non indica un vantaggio del modello non lineare.",
            "Explanation computed on explicit request with a closed gate (intended use: positive control). It "
            "does not indicate an advantage of the non-linear model.") + "</p>")
    parts.append(_t(f"<h3>Geni stabili ({len(ex.stable_genes)})</h3>", f"<h3>Stable genes ({len(ex.stable_genes)})</h3>")
                 + '<p class="narrative">' + _t(
                     "Importanza per permutazione di LightGBM (aumento della log-loss) sui pazienti lasciati fuori, "
                     "5 fold per paziente; stabile = fra i primi 100 in almeno 4 fold su 5. «Più alto in»: classe "
                     "con la media log-CPM più alta.",
                     "LightGBM permutation importance (increase of the log-loss) on the left-out patients, 5 folds by "
                     "patient; stable = among the top 100 in at least 4 folds out of 5. \"Higher in\": class with the "
                     "highest mean log-CPM.") + "</p>")
    parts.append(_df_table(ex.stable_genes, {"gene": "Gene", "n_folds_top": _t("Fold fra i primi 100", "Folds in top 100"),
                                             "mean_importance": _t("Importanza media", "Mean importance"),
                                             "higher_in": _t("Più alto in", "Higher in")},
                           {"mean_importance": ".4f"}, n=25))
    if ex.interactions is not None and len(ex.interactions.pairs):
        it = ex.interactions
        parts.append(_t("<h3>Coppie di geni con l'interazione più forte</h3>",
                        "<h3>Gene pairs with the strongest interaction</h3>") + '<p class="narrative">' + _t(
            f"Valori di interazione SHAP (TreeExplainer) di un LightGBM sui {len(it.genes)} geni più importanti, "
            f"su {it.n_cells} cellule stratificate per classe e paziente; {it.seconds:.0f} s, picco di "
            f"memoria del processo {it.peak_rss_mb:,.0f} MB. Descrivono il modello, non un meccanismo.",
            f"SHAP interaction values (TreeExplainer) of a LightGBM on the {len(it.genes)} most important genes, "
            f"on {it.n_cells} cells stratified by class and patient; {it.seconds:.0f} s, peak process memory "
            f"{it.peak_rss_mb:,.0f} MB. They describe the model, not a mechanism.") + "</p>")
        parts.append(_df_table(it.pairs, {"gene_a": "Gene A", "gene_b": "Gene B",
                                          "score": _t("|interazione| media", "mean |interaction|")},
                               {"score": ".4f"}, n=10))
        c = ex.closure
        if c.get("lr_inter") is not None:
            cl = _t("non definita", "undefined") if c["closure"] is None else f"{c['closure']:.0%}"
            parts.append('<p class="narrative">' + _t(
                f'Controllo: logistica con i prodotti delle {c["n_pairs"]} coppie = {c["lr_inter"]:.3f} '
                f'(logistica {c["lr"]:.3f}, LightGBM {c["nl"]:.3f}); quota del divario chiusa: {cl} (limite '
                f"superiore: coppie scelte su tutti i pazienti).",
                f'Control: logistic with the products of the {c["n_pairs"]} pairs = {c["lr_inter"]:.3f} '
                f'(logistic {c["lr"]:.3f}, LightGBM {c["nl"]:.3f}); share of the gap closed: {cl} (upper bound: '
                f"pairs chosen on all patients).") + "</p>")
    sig = ex.enrichment[ex.enrichment["q"] < FDR_ALPHA]
    src = html.escape(ex.gene_set_source)
    parts.append(_t(f"<h3>Gene set arricchiti fra i geni stabili ({len(sig)} con FDR &lt; {FDR_ALPHA:g})</h3>",
                    f"<h3>Gene sets enriched among the stable genes ({len(sig)} with FDR &lt; {FDR_ALPHA:g})</h3>")
                 + '<p class="narrative">' + _t(
                     f"Test ipergeometrico, universo = {len(ex.universe)} geni più variabili, FDR di "
                     f"Benjamini-Hochberg per collezione; fonte: {src}.",
                     f"Hypergeometric test, universe = {len(ex.universe)} most variable genes, Benjamini-Hochberg "
                     f"FDR per collection; source: {src}.") + "</p>")
    if len(sig):
        parts.append(_df_table(sig, {"collection": _t("Collezione", "Collection"), "gene_set": "Gene set",
                                     "k": "k", "K": "K", "q": "FDR", "genes": _t("Geni", "Genes")}, {"q": ".2g"}, n=20))
    parts.append(f'<p class="narrative">{html.escape(exploratory_note())}</p></div>')
    return "".join(parts)


# --------------------------------------------------------------------------- #
def render_report(
    leakage_result: LeakageAuditResult | None = None,
    tcr_result: TcrValidationResult | None = None,
    dataset_name: str = "dataset caricato",
    design_result: DesignAuditResult | None = None,
    pathway_result: PathwayAuditResult | None = None,
) -> str:
    """Ritorna una stringa HTML autocontenuta: nessun asset esterno, i grafici sono
    immagini PNG incorporate come data URI. Contiene la sintesi dei controlli, le sezioni
    eseguite e i limiti dichiarati."""
    now = datetime.now(UTC).strftime("%Y-%m-%d %H:%M UTC")
    heading = _t("Report di audit", "Audit report") + f" — {html.escape(dataset_name)}"
    body = [
        f"<h1>{heading}</h1>",
        f'<p class="warning">{html.escape(use_warning())}</p>',
        '<p class="footer" style="margin-top:0;border-top:none;padding-top:0;">' + _t(
            f"Generato il {now}. Strumento di controllo per la ricerca: non è una certificazione, è un supporto "
            f"per chi analizza i dati.",
            f"Generated on {now}. A checking tool for research: it is not a certification, it is a support for "
            f"those who analyse the data.") + "</p>",
    ]
    sections = summarize(design_result, leakage_result, tcr_result, pathway_result)
    if sections:
        body.append(_summary_section(sections))
    if design_result is not None:
        body.append(_design_section(design_result))
    if leakage_result is not None:
        body.append(_leakage_section(leakage_result))
    if tcr_result is not None:
        body.append(_tcr_section(tcr_result))
    if pathway_result is not None:
        body.append(_pathway_section(pathway_result))
    if leakage_result is None and tcr_result is None and design_result is None and pathway_result is None:
        body.append("<p>" + _t("Nessun risultato da mostrare: esegui almeno una sezione.",
                               "No result to show: run at least one section.") + "</p>")
    body.append(_limits_section())
    body.append('<div class="footer">' + _t(
        "Report generato da genomic-audit. Le sezioni possibili sono cinque: la "
        "sintesi dei controlli, l'audit del disegno (legge solo i metadati e segnala quali confronti la "
        "struttura dello studio permette), il Modulo A (quanto una valutazione che non raggruppa per "
        "paziente cambia la macro-F1 rispetto a una che lo fa) e il Modulo B (quanto l'annotazione di "
        "tipo cellulare è coerente per uno stesso clone T attraverso i compartimenti, con le ipotesi "
        "biologiche dichiarate); il Modulo C, esplorativo, confronta un modello non lineare con la regressione "
        "logistica e, se lo supera, ne descrive geni, interazioni e pathway. Nessuna sezione sostituisce una "
        "verifica biologica indipendente.",
        "Report generated by genomic-audit. There are five possible sections: the summary of checks, the design "
        "audit (it reads only the metadata and reports which comparisons the structure of the study allows), "
        "Module A (how much an evaluation that does not group by patient changes the macro-F1 compared with one "
        "that does) and Module B (how consistent the cell-type annotation is for the same T-cell clone across "
        "compartments, with the declared biological assumptions); Module C, exploratory, compares a non-linear "
        "model with logistic regression and, if it beats it, describes its genes, interactions and pathways. "
        "No section replaces an independent biological verification.") + "</div>")
    return f"<!doctype html><html lang=\"{language()}\"><head><meta charset=\"utf-8\">" \
           f"<title>{heading}</title>" \
           f"<style>{_CSS}</style></head><body>{''.join(body)}</body></html>"


def save_report(
    out_path: str | Path,
    leakage_result: LeakageAuditResult | None = None,
    tcr_result: TcrValidationResult | None = None,
    dataset_name: str = "dataset caricato",
    design_result: DesignAuditResult | None = None,
    pathway_result: PathwayAuditResult | None = None,
) -> Path:
    """Scrive il report HTML in ``out_path`` (crea la cartella se serve) e ne ritorna il percorso."""
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(render_report(leakage_result, tcr_result, dataset_name, design_result, pathway_result),
                        encoding="utf-8")
    return out_path


# --------------------------------------------------------------------------- #
# Report Markdown (export della web app e della CLI)
# --------------------------------------------------------------------------- #
def render_markdown_report(
    design_result: DesignAuditResult | None = None,
    leakage_result: LeakageAuditResult | None = None,
    tcr_result: TcrValidationResult | None = None,
    dataset_name: str = "dataset",
    pathway_result: PathwayAuditResult | None = None,
) -> str:
    """Report in Markdown: sintesi dei controlli con le regole che la producono, numeri con la
    loro definizione e limiti dichiarati. Stesse frasi del report HTML."""

    now = datetime.now(UTC).strftime("%Y-%m-%d %H:%M UTC")
    md = [_t("# Report di audit", "# Audit report") + f" — {dataset_name}", "", f"**{use_warning()}**", "",
          _t(f"Generato il {now}. Strumento di controllo per la ricerca, eseguito in locale: non è una certificazione.",
             f"Generated on {now}. A checking tool for research, run locally: it is not a certification."), ""]
    sections = summarize(design_result, leakage_result, tcr_result, pathway_result)
    if sections:
        md += [f"## {title()}", "",
               _t("Ogni riga descrive un controllo e dice che cosa i dati permettono di stimare. Non è un "
                  "giudizio sullo studio, e non esiste un colore complessivo. Il verde significa che nessuna "
                  "regola segnala un limite, non che la stima sia corretta.",
                  "Each row describes one check and says what the data allow to estimate. It is not a judgement "
                  "on the study, and there is no overall colour. Green means that no rule flags a limitation, not "
                  "that the estimate is correct."), "",
               _t("| Sezione | Controllo | Stato | Descrizione |", "| Section | Check | State | Description |"),
               "|---|---|---|---|"]
        md += [f"| {s.title} | {c.name} | {c.state}: {c.label} | {c.text} |" for s in sections for c in s.checks]
        md += [""] + [_t(f"- *Regola {s.title}*: {s.rule}", f"- *Rule {s.title}*: {s.rule}") for s in sections] + [""]
    if design_result is not None:
        md += [_t("## Audit del disegno", "## Design audit"), "", design_result.narrative, ""]
        if design_result.comparisons:
            md += [_t("| Confronto | Classe | Unità | p-value minimo |", "| Comparison | Class | Units | Minimum p-value |"),
                   "|---|---|---|---|"]
            for c in design_result.comparisons:
                mp = "—" if c.min_pvalue is None else f"{c.min_pvalue:.3f}"
                md.append(f"| {c.factor}: {c.level_a} vs {c.level_b} | {_cls(c.classification)} | {c.n_units} | {mp} |")
            md.append("")
        md += [f"> {n}" for n in design_result.notes] + [""]
    if leakage_result is not None:
        r = leakage_result
        md += [_t("## Modulo A — Leakage per paziente", "## Module A — Patient-level leakage"), "", r.narrative, "",
               _t("| Schema | macro-F1 media | dev. std | fold |", "| Scheme | mean macro-F1 | std. dev. | folds |"),
               "|---|---|---|---|",
               _t("| split per paziente", "| per-patient split")
               + f" | {r.grouped.mean:.3f} | {r.grouped.std:.3f} | {len(r.grouped.fold_scores)} |",
               _t("| split casuale (controllo negativo)", "| random split (negative control)")
               + f" | {r.random.mean:.3f} | {r.random.std:.3f} | {len(r.random.fold_scores)} |",
               "", _t("Definizione: macro-F1 calcolata sulle sole classi presenti nel fold di test; "
                      "le classi assenti sono dichiarate. Nessun intervallo di confidenza: i punteggi dei "
                      "fold sono correlati e un intervallo non sarebbe calibrato.",
                      "Definition: macro-F1 computed on the classes present in the test fold only; absent classes "
                      "are declared. No confidence interval: fold scores are correlated and an interval would not "
                      "be calibrated."), ""]
        if r.xai is not None:
            md += [_t(f"Stabilità delle spiegazioni (descrittiva): Jaccard medio fra i {r.xai.k} geni "
                      f"principali dei fold = {r.xai.grouped_mean:.3f} con split per paziente, "
                      f"{r.xai.random_mean:.3f} con split casuale.",
                      f"Stability of explanations (descriptive): mean Jaccard between the {r.xai.k} top genes of "
                      f"the folds = {r.xai.grouped_mean:.3f} with the per-patient split, {r.xai.random_mean:.3f} "
                      f"with the random split."), ""]
        if r.model_comparison is not None:
            mc = r.model_comparison
            md += [_t(f"Ogni modello contro {mc.reference_model} (riferimento fissato prima di vedere i dati), "
                      "LeaveOneGroupOut. Confronto descrittivo: nessun p-value, perché Nadeau-Bengio e Wilcoxon "
                      "non sono calibrati in questo regime.",
                      f"Each model against {mc.reference_model} (reference fixed before seeing the data), "
                      "LeaveOneGroupOut. Descriptive comparison: no p-value, because Nadeau-Bengio and Wilcoxon "
                      "are not calibrated in this regime."), "",
                   _t(f"| Modello | macro-F1 | Δ vs {mc.reference_model} | pazienti meglio / peggio / uguale |",
                      f"| Model | macro-F1 | Δ vs {mc.reference_model} | patients better / worse / equal |"),
                   "|---|---|---|---|"]
            md += [f"| {mc.reference_model} " + _t("(riferimento)", "(reference)")
                   + f" | {mc.scores[mc.reference_model].mean:.3f} | — | — |"]
            md += [f"| {c.model} | {c.mean_macro_f1:.3f} | {c.delta_vs_reference:+.3f} | "
                   f"{c.n_better} / {c.n_worse} / {c.n_ties} |" for c in mc.comparisons]
            md.append("")
            ref = mc.scores[mc.reference_model]
            if ref.n_folds_with_absent_classes:
                listed = "; ".join(f"fold {i + 1}: {', '.join(a)}" for i, a in enumerate(ref.absent_classes) if a)
                md += [_t(f"Classi assenti dal paziente lasciato fuori in {ref.n_folds_with_absent_classes} fold su "
                          f"{len(ref.fold_scores)} (macro-F1 calcolata sulle classi presenti): ",
                          f"Classes absent from the left-out patient in {ref.n_folds_with_absent_classes} folds out of "
                          f"{len(ref.fold_scores)} (macro-F1 computed on the classes present): ") + listed, ""]
    if tcr_result is not None:
        md += [_t("## Modulo B — Verifica dell'annotazione via TCR", "## Module B — Annotation check via TCR"), "",
               f"*{biological_assumptions()}*", ""]
        if tcr_result.barcode_match is not None:
            md += [tcr_result.barcode_match.sentence, ""]
        md += [tcr_result.narrative, ""]
    if pathway_result is not None:
        md += [_t("## Modulo C — Interazioni non lineari e pathway (esplorativo)",
                  "## Module C — Non-linear interactions and pathways (exploratory)"), "", pathway_result.narrative, ""]
        ex = pathway_result.explain
        if ex is not None:
            sig = ex.enrichment[ex.enrichment["q"] < FDR_ALPHA]
            md += [_t("| Collezione | Gene set | k / K | FDR |", "| Collection | Gene set | k / K | FDR |"), "|---|---|---|---|"]
            md += [f"| {r.collection} | {r.gene_set} | {r.k} / {r.K} | {r.q:.2g} |" for r in sig.head(20).itertuples()]
            md.append("")
    md += [_t("## Limiti dichiarati", "## Declared limitations"), ""] + [f"- {x}" for x in standing_limits()] + [""]
    return "\n".join(md)
