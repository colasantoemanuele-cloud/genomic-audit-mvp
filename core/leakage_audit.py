"""Modulo A -- Audit del leakage per paziente.

Confronta una valutazione onesta (split raggruppato per paziente) con un controllo
negativo (split casuale sulle singole cellule, che ignora il paziente e quindi mette
cellule dello stesso paziente sia in train sia in test). Il divario fra le due indica quanto
la prestazione riportata da una pipeline che non raggruppa per paziente può essere più alta
della prestazione su pazienti non visti; include tutto ciò che distingue i pazienti (anche
piattaforma o lotto, se coincidono con il paziente).

Motore pensato per dati reali (decine di migliaia di cellule, ~20-30k geni):
- la matrice resta SPARSA (CSR) dall'inizio alla fine: nessuna conversione globale in denso;
- dentro ogni fold, e stimati SOLO sul training: log-CPM (per cellula), selezione dei 2000
  geni a varianza più alta (HVG), standardizzazione senza centratura e, per i modelli
  non lineari, TruncatedSVD a 50 componenti (come pdac-ml/src/11_model_zoo.py);
- training limitato a ``max_train_cells`` cellule per fold con sottocampionamento
  stratificato per paziente (seme fisso, dichiarato nell'output);
- macro-F1 calcolata sulle sole classi presenti nel fold di test; le classi assenti sono
  registrate e dichiarate (prima venivano contate come F1 = 0: un fold perfetto valeva 0.667).

Logica di preprocessing e correzione statistica portate da pdac-ml/src/scpipe.py e
pdac-ml/src/11_model_zoo.py.
"""

from __future__ import annotations

import time
import warnings
from collections.abc import Callable
from dataclasses import dataclass, field

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from sklearn.base import BaseEstimator, TransformerMixin, clone
from sklearn.decomposition import TruncatedSVD
from sklearn.ensemble import HistGradientBoostingClassifier, RandomForestClassifier
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score
from sklearn.model_selection import LeaveOneGroupOut, StratifiedGroupKFold, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from threadpoolctl import threadpool_limits

from core.i18n import tr as _t
from core.stats import NadeauBengioResult, holm_adjust, nadeau_bengio_test, wilcoxon_min_pvalue, wilcoxon_test

ALPHA = 0.05
N_HVG_DEFAULT = 2000
N_SVD_DEFAULT = 50
MAX_TRAIN_CELLS_DEFAULT = 20_000
N_TOP_GENES_XAI = 50
MIN_PATIENTS_FOR_MODEL_COMPARISON_DEFAULT = 8
# soglia del divario: sopra +GAP_ALERT la sintesi lo segnala in rosso, sotto -GAP_ALERT in giallo
# (direzione inattesa); entro ±GAP_ALERT è considerato rumore e non se ne indica la direzione
GAP_ALERT = 0.05
# modello di riferimento del confronto fra modelli, fissato prima di vedere i dati (A3)
REFERENCE_MODEL = "logreg"
# thread BLAS durante fit e predict di ogni fold. lbfgs converge (tol 1e-4) ma il punto d'arresto
# dipende dall'ordine delle somme in virgola mobile, che cambia col numero di thread BLAS: su GSE144735
# (40 classi) un fold dava macro-F1 0,7111 con 12 thread e 0,7186 con 1. Con tol 1e-6 la differenza
# scende a 0,0011 ma il tempo sale di 7 volte. Fissare 1 thread rende i numeri uguali su ogni macchina
# con lo stesso BLAS, a qualunque valore di OMP_NUM_THREADS/OPENBLAS_NUM_THREADS. OpenMP (gradient
# boosting, LightGBM) resta libero; i fold possono comunque girare in parallelo (n_jobs).
BLAS_THREADS = 1

Progress = Callable[[str], None]


# --------------------------------------------------------------------------- #
# Trasformatori (tutti sparsi)
# --------------------------------------------------------------------------- #
class LogCPM(BaseEstimator, TransformerMixin):
    """CPM + log1p per cellula. Stateless (non guarda le altre cellule): non può
    causare leakage, ma resta in Pipeline per garantire l'ordine delle operazioni."""

    def __init__(self, target_sum: float = 1e4):
        """``target_sum``: totale a cui è riscalata ogni cellula prima del log1p."""
        self.target_sum = target_sum

    def fit(self, X, y=None):  # noqa: ARG002
        """Nessun parametro da stimare: ritorna il trasformatore."""
        return self

    def transform(self, X):
        """Applica la trasformazione alla matrice (sparsa)."""
        X = sp.csr_matrix(X, dtype=np.float64)
        counts = np.asarray(X.sum(axis=1)).ravel()
        counts[counts == 0] = 1.0
        X = sp.csr_matrix(sp.diags(self.target_sum / counts) @ X)
        X.data = np.log1p(X.data)
        return X


class HVGSelector(BaseEstimator, TransformerMixin):
    """Seleziona gli ``n_top`` geni con varianza più alta (sui valori log-CPM), stimata SOLO
    sulle cellule passate a ``fit`` (il training del fold): nessuna informazione del test
    entra nella scelta. In caso di parità vince l'indice di gene più basso (deterministico).
    Lavora sulla matrice sparsa, senza densificarla."""

    def __init__(self, n_top: int = N_HVG_DEFAULT):
        """``n_top``: numero di geni da selezionare."""
        self.n_top = n_top

    def fit(self, X, y=None):  # noqa: ARG002
        """Nessun parametro da stimare: ritorna il trasformatore."""
        X = sp.csr_matrix(X)
        mean = np.asarray(X.mean(axis=0)).ravel()
        sq = np.asarray(X.multiply(X).mean(axis=0)).ravel()
        var = sq - mean ** 2
        k = min(self.n_top, X.shape[1])
        order = np.argsort(-var, kind="stable")
        self.genes_ = np.sort(order[:k])
        return self

    def transform(self, X):
        """Applica la trasformazione alla matrice (sparsa)."""
        return sp.csr_matrix(X)[:, self.genes_]


def _pipeline(estimator: BaseEstimator, reduce: bool, n_hvg: int, n_svd: int, seed: int) -> Pipeline:
    """Pipeline di un fold: log-CPM, HVG, standardizzazione senza centratura, SVD se ``reduce`` e
    classificatore."""
    steps = [("logcpm", LogCPM()), ("hvg", HVGSelector(n_top=n_hvg)),
             ("scale", StandardScaler(with_mean=False))]
    if reduce:
        steps.append(("svd", TruncatedSVD(n_components=n_svd, random_state=seed)))
    steps.append(("clf", estimator))
    return Pipeline(steps)


def _reference_model(seed: int) -> LogisticRegression:
    """Classificatore di riferimento: regressione logistica con pesi bilanciati per classe."""
    return LogisticRegression(C=1.0, class_weight="balanced", max_iter=1000, random_state=seed)


def _model_registry(seed: int) -> dict[str, tuple[BaseEstimator, bool]]:
    """Modello -> (istanza, usa la riduzione SVD). La regressione logistica lavora sui geni
    HVG (sparsi, interpretabili); random forest e gradient boosting sulle componenti SVD."""
    return {
        "logreg": (_reference_model(seed), False),
        "random_forest": (RandomForestClassifier(
            n_estimators=300, class_weight="balanced_subsample", n_jobs=-1, random_state=seed), True),
        "hist_gb": (HistGradientBoostingClassifier(class_weight="balanced", random_state=seed), True),
    }


# --------------------------------------------------------------------------- #
# Metrica e sottocampionamento
# --------------------------------------------------------------------------- #
def fold_macro_f1(y_true: np.ndarray, y_pred: np.ndarray,
                  all_classes: np.ndarray) -> tuple[float, list[str]]:
    """Macro-F1 sulle sole classi presenti nel fold di test (``y_true``). Una classe del
    dataset assente dal fold non entra nella media (non vale F1 = 0) ed è restituita nella
    lista delle classi assenti, da dichiarare. Le predizioni di una classe assente restano
    errori: abbassano il recall delle classi presenti."""
    present = np.unique(y_true)
    score = float(f1_score(y_true, y_pred, average="macro", labels=present, zero_division=0))
    absent = sorted(set(map(str, all_classes)) - set(map(str, present)))
    return score, absent


def cap_training(tr: np.ndarray, groups: np.ndarray, max_cells: int, seed: int) -> np.ndarray:
    """Se il training supera ``max_cells`` cellule, ne estrae circa ``max_cells`` con allocazione
    proporzionale per paziente, con seme fisso. La quota di ogni paziente è arrotondata per
    difetto ma vale almeno 1 cellula: il totale può quindi essere qualche cellula sotto
    ``max_cells`` (arrotondamento per difetto) o, con molti pazienti piccoli, qualche cellula
    sopra (minimo di 1 per paziente)."""
    if max_cells is None or len(tr) <= max_cells:
        return tr
    rng = np.random.default_rng(seed)
    g = groups[tr]
    pats, counts = np.unique(g, return_counts=True)
    quota = np.maximum(1, np.floor(counts / counts.sum() * max_cells).astype(int))
    keep = []
    for p, q in zip(pats, quota):
        idx = tr[g == p]
        keep.append(rng.choice(idx, size=min(q, len(idx)), replace=False))
    return np.sort(np.concatenate(keep))


# --------------------------------------------------------------------------- #
# Schemi di valutazione
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class SchemeSummary:
    """Punteggi fold per fold di uno schema di valutazione, con dimensioni dei training e dei test,
    classi assenti, sottocampionamento e convergenza."""
    scheme: str
    fold_scores: list[float]
    n_train: list[int]
    n_test: list[int]
    absent_classes: list[list[str]] = field(default_factory=list)
    n_train_before_cap: list[int] = field(default_factory=list)
    top_genes: list[list[str]] = field(default_factory=list)
    not_converged: list[bool] = field(default_factory=list)

    @property
    def mean(self) -> float:
        """Media dei punteggi dei fold."""
        return float(np.mean(self.fold_scores))

    @property
    def std(self) -> float:
        """Deviazione standard dei punteggi fra fold (ddof=1); 0 con un solo fold."""
        return float(np.std(self.fold_scores, ddof=1)) if len(self.fold_scores) > 1 else 0.0

    @property
    def n_folds_with_absent_classes(self) -> int:
        """Numero di fold di test in cui manca almeno una classe del dataset."""
        return sum(bool(a) for a in self.absent_classes)

    @property
    def n_not_converged(self) -> int:
        """Numero di fold in cui il classificatore non è arrivato a convergenza."""
        return sum(self.not_converged)

    @property
    def capped(self) -> bool:
        """True se in almeno un fold il training è stato sottocampionato."""
        return any(b > a for a, b in zip(self.n_train, self.n_train_before_cap))


class _Clock:
    """Avanzamento: numero di addestramenti fatti/previsti, tempo trascorso e stima."""

    def __init__(self, total: int, progress: Progress | None):
        """``total``: addestramenti previsti; ``progress``: funzione che riceve i messaggi, o None."""
        self.total, self.done, self.t0, self.progress = total, 0, time.time(), progress

    def step(self, what: str) -> None:
        """Registra un addestramento concluso e, se richiesto, ne stampa l'avanzamento."""
        self.done += 1
        if self.progress is None:
            return
        el = time.time() - self.t0
        eta = el / self.done * (self.total - self.done)
        self.progress(_t(f"[{self.done}/{self.total}] {what} -- trascorsi {el:.0f} s, stima residua {eta:.0f} s",
                         f"[{self.done}/{self.total}] {what} -- elapsed {el:.0f} s, estimated remaining {eta:.0f} s"))


def _top_genes(pipe: Pipeline, gene_names: np.ndarray, k: int) -> list[str]:
    """I ``k`` geni HVG con coefficiente assoluto più grande (massimo fra le classi) nel classificatore
    lineare della pipeline."""
    clf = pipe.named_steps["clf"]
    coef = np.abs(np.atleast_2d(clf.coef_)).max(axis=0)
    hvg = pipe.named_steps["hvg"].genes_
    order = np.argsort(-coef, kind="stable")[:k]
    return [str(gene_names[hvg[i]]) for i in order]


def _fit_fold(X, y, groups, tr, te, i, classes, make_pipe, max_train, seed, gene_names):
    """Un fold: sottocampionamento del training, fit, macro-F1, geni principali. Funzione pura
    (stessi argomenti -> stesso risultato), quindi eseguibile in parallelo senza cambiare i numeri."""
    n_before = len(tr)
    tr = cap_training(tr, groups, max_train, seed + i)
    present = np.unique(y[tr])
    if len(present) < 2:
        raise ValueError(_t(
            f"nel fold {i + 1} il training contiene una sola classe ('{present[0]}'): lasciando fuori "
            f"i pazienti del test non resta nessuna cellula delle altre classi. Succede quando una "
            f"classe compare in un solo paziente: servono almeno 2 pazienti per classe.",
            f"in fold {i + 1} the training set contains a single class ('{present[0]}'): leaving out the "
            f"test patients, no cell of the other classes remains. This happens when a class appears in a "
            f"single patient: at least 2 patients per class are needed."))
    pipe = make_pipe()
    with threadpool_limits(limits=BLAS_THREADS, user_api="blas"):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", ConvergenceWarning)
            pipe.fit(X[tr], y[tr])
        pred = pipe.predict(X[te])
    not_converged = any(issubclass(w.category, ConvergenceWarning) for w in caught)
    s, a = fold_macro_f1(y[te], pred, classes)
    top = _top_genes(pipe, gene_names, N_TOP_GENES_XAI) if gene_names is not None else None
    return s, a, len(tr), len(te), n_before, top, not_converged


def _run_folds(X, y, groups, splits, classes, make_pipe, label: str, clock: _Clock,
               max_train: int, seed: int, gene_names: np.ndarray | None,
               n_jobs: int = 1) -> SchemeSummary:
    """Esegue i fold, in parallelo se ``n_jobs`` > 1 (stessi risultati: ogni fold è
    deterministico e indipendente dagli altri). L'avanzamento segue l'ordine dei fold."""
    args = [(X, y, groups, tr, te, i, classes, make_pipe, max_train, seed, gene_names)
            for i, (tr, te) in enumerate(splits)]
    if n_jobs > 1 and len(splits) > 1:
        from joblib import Parallel, delayed
        results = Parallel(n_jobs=min(n_jobs, len(splits)), return_as="generator")(
            delayed(_fit_fold)(*a) for a in args)
    else:
        results = (_fit_fold(*a) for a in args)
    scores, n_train, n_test, absent, before, tops, nc = [], [], [], [], [], [], []
    for i, (s, a, ntr, nte, nb, top, not_conv) in enumerate(results):
        nc.append(bool(not_conv))
        scores.append(s)
        absent.append(a)
        n_train.append(ntr)
        n_test.append(nte)
        before.append(nb)
        if top is not None:
            tops.append(top)
        clock.step(f"{label}, fold {i + 1}/{len(splits)}")
    return SchemeSummary(scheme=label, fold_scores=scores, n_train=n_train, n_test=n_test,
                         absent_classes=absent, n_train_before_cap=before, top_genes=tops,
                         not_converged=nc)


@dataclass(frozen=True)
class PairwiseComparison:
    """Confronto di un modello con il modello di riferimento (fold appaiati di LeaveOneGroupOut).

    Esposti (CLI, app, report): ``mean_macro_f1``, ``delta_vs_reference`` e i conteggi dei pazienti
    lasciati fuori in cui il modello fa meglio, peggio o uguale al riferimento. I p-value (Nadeau-
    Bengio e Wilcoxon, anche corretti con Holm) restano nell'oggetto per chi fa ricerca sul metodo ma
    NON sono mostrati: in LeaveOneGroupOut con 8-20 pazienti nessuno dei due è calibrato
    (tests/test_stats_calibration.py, revisione A2)."""
    model: str
    mean_macro_f1: float
    delta_vs_reference: float
    n_better: int
    n_worse: int
    n_ties: int
    p_nadeau_bengio: float
    p_nadeau_bengio_holm: float
    p_wilcoxon: float
    p_wilcoxon_holm: float
    wilcoxon_method: str
    wilcoxon_floor: float
    divergent: bool
    note: str


@dataclass(frozen=True)
class ModelComparisonResult:
    """Confronto fra modelli: ogni modello contro ``reference_model`` (fissato prima di vedere i
    dati), con correzione di Holm. ``best_model`` è solo descrittivo (media più alta)."""
    scheme: str
    reference_model: str
    best_model: str
    scores: dict[str, SchemeSummary]
    comparisons: list[PairwiseComparison]


def _compare(scores: dict[str, SchemeSummary], reference: str = REFERENCE_MODEL) -> ModelComparisonResult:
    """Confronta ogni modello con il modello di riferimento ``reference`` (la regressione
    logistica, fissata prima di vedere i dati), fold per fold. Il confronto esposto è descrittivo:
    differenza delle medie e numero di pazienti in cui il modello fa meglio o peggio. I p-value di
    Nadeau-Bengio e Wilcoxon (corretti con Holm sui confronti fatti) sono calcolati ma non
    esposti, perché non calibrati in questo regime (vedi ``PairwiseComparison``). Il modello con
    la media più alta è solo un'informazione descrittiva: non è scelto e poi testato."""
    if reference not in scores:
        raise ValueError(_t(f"modello di riferimento '{reference}' assente dal confronto",
                            f"reference model '{reference}' missing from the comparison"))
    ref = scores[reference]
    others = [m for m in scores if m != reference]
    raw = []
    for name in others:
        other = scores[name]
        nb: NadeauBengioResult = nadeau_bengio_test(other.fold_scores, ref.fold_scores, ref.n_train, ref.n_test)
        p_w, method = wilcoxon_test(other.fold_scores, ref.fold_scores)
        d = np.array(other.fold_scores) - np.array(ref.fold_scores)
        raw.append((name, nb.p_value, p_w, method, wilcoxon_min_pvalue(int(np.sum(~np.isclose(d, 0))))))
    nb_holm = holm_adjust([r[1] for r in raw])
    w_holm = holm_adjust([r[2] for r in raw])
    comparisons = []
    for (name, p_nb, p_w, method, floor), p_nbh, p_wh in zip(raw, nb_holm, w_holm):
        sig_nb = p_nbh < ALPHA
        sig_w = (not np.isnan(p_wh)) and p_wh < ALPHA
        divergent = sig_nb != sig_w
        note = ""
        if divergent:
            if sig_nb and not sig_w and method != "approssimazione normale" and floor > ALPHA:
                note = (f"Nadeau-Bengio trova una differenza significativa, Wilcoxon no: con le coppie "
                        f"non nulle disponibili il p-value minimo raggiungibile da Wilcoxon esatto è "
                        f"{floor:.3f} > 0.05, quindi non può essere significativo qualunque sia "
                        f"l'effetto.")
            else:
                note = "Le due conclusioni (dopo la correzione di Holm) divergono a soglia 0.05: da riportare."
        d = np.array(scores[name].fold_scores) - np.array(ref.fold_scores)
        tie = np.isclose(d, 0)
        comparisons.append(PairwiseComparison(
            model=name, mean_macro_f1=scores[name].mean, delta_vs_reference=scores[name].mean - ref.mean,
            n_better=int(np.sum((d > 0) & ~tie)), n_worse=int(np.sum((d < 0) & ~tie)), n_ties=int(tie.sum()),
            p_nadeau_bengio=p_nb, p_nadeau_bengio_holm=p_nbh, p_wilcoxon=p_w, p_wilcoxon_holm=p_wh,
            wilcoxon_method=method, wilcoxon_floor=floor, divergent=divergent, note=note))
    best_model = max(scores, key=lambda m: scores[m].mean)
    return ModelComparisonResult(scheme="fold_lopo", reference_model=reference, best_model=best_model,
                                 scores=scores, comparisons=comparisons)


# --------------------------------------------------------------------------- #
# Stabilità delle spiegazioni (descrittiva)
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class XaiStability:
    """Jaccard fra i ``k`` geni con coefficiente più grande della regressione logistica nei
    diversi fold, con split per paziente e con split casuale. Misura DESCRITTIVA: non ha una
    distribuzione di riferimento né una soglia, e non va letta come prova di una struttura per
    paziente."""
    k: int
    grouped_matrix: np.ndarray
    random_matrix: np.ndarray
    grouped_mean: float
    random_mean: float


def _jaccard_matrix(sets: list[list[str]]) -> np.ndarray:
    """Matrice simmetrica dei Jaccard fra le liste di geni dei fold: 1 sulla diagonale, NaN se due liste
    sono entrambe vuote."""
    n = len(sets)
    m = np.ones((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            a, b = set(sets[i]), set(sets[j])
            m[i, j] = m[j, i] = len(a & b) / len(a | b) if a | b else float("nan")
    return m


def _off_diag_mean(m: np.ndarray) -> float:
    """Media dei valori fuori diagonale; NaN con meno di due fold."""
    n = m.shape[0]
    return float(m[~np.eye(n, dtype=bool)].mean()) if n > 1 else float("nan")


# --------------------------------------------------------------------------- #
# Risultato e narrativa
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class LeakageAuditResult:
    """Risultato completo del Modulo A."""
    task: str
    n_cells: int
    n_patients: int
    n_classes: int
    n_folds_used: int
    grouped: SchemeSummary
    random: SchemeSummary
    gap: float
    std_ratio: float
    narrative: str
    model_comparison: ModelComparisonResult | None = field(default=None)
    xai: XaiStability | None = field(default=None)
    settings: dict = field(default_factory=dict)
    elapsed_seconds: float = 0.0


def _narrative(grouped: SchemeSummary, random_: SchemeSummary, gap: float, std_ratio: float) -> str:
    """Testo del Modulo A: macro-F1 dei due schemi, divario rispetto alla soglia di rumore e avvertenze
    (classi assenti, mancata convergenza, sottocampionamento)."""
    if abs(gap) <= GAP_ALERT:
        gap_txt = _t(f"Divario sulla media: {gap:+.3f}, entro la soglia di rumore dichiarata (±{GAP_ALERT:g}): "
                     f"nessuna direzione indicata.",
                     f"Gap of the means: {gap:+.3f}, within the declared noise threshold (±{GAP_ALERT:g}): "
                     f"no direction given.")
    else:
        direzione = _t("più alta" if gap > 0 else "più bassa", "higher" if gap > 0 else "lower")
        gap_txt = _t(f"Divario sulla media: {gap:+.3f} -- lo split casuale dà una macro-F1 {direzione} di "
                     f"{abs(gap):.3f} punti rispetto allo split per paziente, oltre la soglia di rumore "
                     f"dichiarata (±{GAP_ALERT:g}).",
                     f"Gap of the means: {gap:+.3f} -- the random split gives a macro-F1 {direzione} by "
                     f"{abs(gap):.3f} points than the per-patient split, beyond the declared noise threshold "
                     f"(±{GAP_ALERT:g}).")
    parts = [
        _t(f"Split per paziente (stima della prestazione su pazienti non visti): macro-F1 = "
           f"{grouped.mean:.3f} ± {grouped.std:.3f} su {len(grouped.fold_scores)} fold.",
           f"Per-patient split (estimate of performance on unseen patients): macro-F1 = "
           f"{grouped.mean:.3f} ± {grouped.std:.3f} over {len(grouped.fold_scores)} folds."),
        _t(f"Split casuale sulle cellule (controllo negativo, NON una valutazione valida perché "
           f"mette cellule dello stesso paziente sia in train sia in test): macro-F1 = "
           f"{random_.mean:.3f} ± {random_.std:.3f}.",
           f"Random split of cells (negative control, NOT a valid evaluation because it puts cells of the "
           f"same patient in both training and test): macro-F1 = {random_.mean:.3f} ± {random_.std:.3f}."),
        gap_txt,
    ]
    if std_ratio > 0 and np.isfinite(std_ratio):
        parts.append(_t(
            f"Rapporto fra le deviazioni standard fra fold (per paziente / casuale): {std_ratio:.1f}. "
            f"È descrittivo: con pochi fold, correlati fra loro, la deviazione standard fra fold non "
            f"è una stima valida dell'incertezza sulla prestazione.",
            f"Ratio of the standard deviations between folds (per patient / random): {std_ratio:.1f}. "
            f"It is descriptive: with few, mutually correlated folds the standard deviation between folds "
            f"is not a valid estimate of the uncertainty on performance."))
    if grouped.n_folds_with_absent_classes:
        n, k = grouped.n_folds_with_absent_classes, len(grouped.fold_scores)
        parts.append(_t(
            f"In {n} fold su {k} dello split per paziente alcune classi non compaiono nel test: la macro-F1 "
            f"di quei fold è calcolata sulle sole classi presenti (le classi assenti sono elencate nel report).",
            f"In {n} of {k} folds of the per-patient split some classes do not appear in the test set: the "
            f"macro-F1 of those folds is computed on the classes present only (absent classes are listed in "
            f"the report)."))
    nc = grouped.n_not_converged + random_.n_not_converged
    if nc:
        k = len(grouped.fold_scores) + len(random_.fold_scores)
        parts.append(_t(
            f"In {nc} fold su {k} il classificatore non ha raggiunto la convergenza entro il numero massimo "
            f"di iterazioni: i punteggi di quei fold vanno letti con cautela (succede tipicamente quando il "
            f"segnale è debole o assente).",
            f"In {nc} of {k} folds the classifier did not converge within the maximum number of iterations: "
            f"the scores of those folds must be read with caution (it typically happens when the signal is "
            f"weak or absent)."))
    if grouped.capped or random_.capped:
        n = max(grouped.n_train + random_.n_train)
        parts.append(_t(
            f"Il training è stato limitato a circa {n:,} cellule per fold con un sottocampionamento "
            f"stratificato per paziente (seme fisso).",
            f"The training set was limited to about {n:,} cells per fold with subsampling stratified by "
            f"patient (fixed seed)."))
    return " ".join(parts)


def run_leakage_audit(
    adata: ad.AnnData,
    target_col: str,
    patient_col: str,
    n_folds: int = 5,
    min_patients_for_model_comparison: int = MIN_PATIENTS_FOR_MODEL_COMPARISON_DEFAULT,
    seed: int = 0,
    benchmark: bool = True,
    max_train_cells: int | None = MAX_TRAIN_CELLS_DEFAULT,
    n_hvg: int = N_HVG_DEFAULT,
    n_svd: int = N_SVD_DEFAULT,
    progress: Progress | None = None,
    n_jobs: int = -1,
) -> LeakageAuditResult:
    """Esegue il Modulo A su un task di classificazione a scelta dell'utente.

    ``benchmark=False`` (flag ``--rapido`` della CLI) salta il confronto fra modelli e usa solo
    il classificatore di riferimento. ``n_jobs``: processi per i fold della regressione
    logistica (-1 = tutti i core meno uno); non cambia i risultati. Le cellule con target o
    paziente mancante sono escluse.
    """
    t0 = time.time()
    if n_jobs is None or n_jobs < 1:
        import os
        n_jobs = max(1, (os.cpu_count() or 1) - 1)
    obs = adata.obs
    if target_col not in obs.columns:
        raise ValueError(_t(f"colonna target '{target_col}' non trovata in adata.obs",
                            f"target column '{target_col}' not found in adata.obs"))
    if patient_col not in obs.columns:
        raise ValueError(_t(f"colonna paziente '{patient_col}' non trovata in adata.obs",
                            f"patient column '{patient_col}' not found in adata.obs"))

    mask = obs[target_col].notna().values & obs[patient_col].notna().values
    y = obs[target_col].astype(str).values[mask]
    groups = obs[patient_col].astype(str).values[mask]
    X = sp.csr_matrix(adata.X[mask] if mask.sum() < len(obs) else adata.X)
    if X.nnz and (X.data < 0).any():
        raise ValueError(_t("la matrice contiene valori negativi: il Modulo A richiede conteggi grezzi",
                            "the matrix contains negative values: Module A requires raw counts"))
    sample = X.data[: min(X.nnz, 1_000_000)]
    if sample.size and not np.allclose(sample, np.round(sample)):
        raise ValueError(_t(
            "la matrice non contiene conteggi interi (sembra già normalizzata o log-trasformata): "
            "il Modulo A applica la propria normalizzazione e richiede conteggi grezzi. Usa il layer "
            "dei conteggi (es. adata.layers['counts']) come adata.X.",
            "the matrix does not contain integer counts (it looks already normalised or log-transformed): "
            "Module A applies its own normalisation and requires raw counts. Use the counts layer (e.g. "
            "adata.layers['counts']) as adata.X."))
    gene_names = np.asarray(adata.var_names.astype(str))
    n_patients = len(np.unique(groups))
    classes = np.array(sorted(np.unique(y)))
    if len(classes) < 2:
        raise ValueError(_t(f"servono almeno 2 classi in '{target_col}', trovate {len(classes)}",
                            f"at least 2 classes are needed in '{target_col}', found {len(classes)}"))
    if n_patients < 2:
        raise ValueError(_t(f"servono almeno 2 pazienti in '{patient_col}', trovati {n_patients}",
                            f"at least 2 patients are needed in '{patient_col}', found {n_patients}"))
    min_class = int(pd.Series(y).value_counts().min())
    if min_class < 2:
        raise ValueError(_t("almeno una classe ha una sola cellula: lo split casuale stratificato non è definito",
                            "at least one class has a single cell: the stratified random split is undefined"))

    # la SVD non può avere più componenti dei geni selezionati
    n_svd = max(1, min(n_svd, min(n_hvg, X.shape[1]) - 1))
    n_grouped = min(n_folds, n_patients)
    n_random = min(n_folds, min_class)
    do_benchmark = benchmark and n_patients >= min_patients_for_model_comparison
    n_models = len(_model_registry(seed))
    clock = _Clock(n_grouped + n_random + (n_models * n_patients if do_benchmark else 0), progress)
    if progress:
        progress(_t(f"Modulo A: {len(y):,} cellule, {X.shape[1]:,} geni, {n_patients} pazienti, "
                    f"{len(classes)} classi. Addestramenti previsti: {clock.total}"
                    + ("" if do_benchmark else " (confronto fra modelli escluso)") + ".",
                    f"Module A: {len(y):,} cells, {X.shape[1]:,} genes, {n_patients} patients, "
                    f"{len(classes)} classes. Planned fits: {clock.total}"
                    + ("" if do_benchmark else " (model comparison excluded)") + "."))

    ref = lambda: _pipeline(_reference_model(seed), False, n_hvg, n_svd, seed)  # noqa: E731
    sgkf = StratifiedGroupKFold(n_splits=n_grouped, shuffle=True, random_state=seed)
    grouped = _run_folds(X, y, groups, list(sgkf.split(X, y, groups=groups)), classes, ref,
                         _t("split per paziente", "per-patient split"), clock, max_train_cells, seed, gene_names, n_jobs)
    skf = StratifiedKFold(n_splits=n_random, shuffle=True, random_state=seed)
    random_ = _run_folds(X, y, groups, list(skf.split(X, y)), classes, ref,
                         _t("split casuale", "random split"), clock, max_train_cells, seed, gene_names, n_jobs)

    gap = random_.mean - grouped.mean
    std_ratio = (grouped.std / random_.std) if random_.std > 0 else float("inf")

    gm, rm = _jaccard_matrix(grouped.top_genes), _jaccard_matrix(random_.top_genes)
    xai = XaiStability(k=N_TOP_GENES_XAI, grouped_matrix=gm, random_matrix=rm,
                       grouped_mean=_off_diag_mean(gm), random_mean=_off_diag_mean(rm))

    model_comparison = None
    if do_benchmark:
        logo = list(LeaveOneGroupOut().split(X, y, groups=groups))
        scores = {}
        for name, (est, reduce) in _model_registry(seed).items():
            make = lambda est=est, reduce=reduce: _pipeline(clone(est), reduce, n_hvg, n_svd, seed)  # noqa: E731
            # random forest e gradient boosting usano già tutti i core al loro interno
            scores[name] = _run_folds(X, y, groups, logo, classes, make, _t(f"confronto modelli: {name}", f"model comparison: {name}"),
                                      clock, max_train_cells, seed, None,
                                      n_jobs if name == "logreg" else 1)
        model_comparison = _compare(scores)

    return LeakageAuditResult(
        task=target_col, n_cells=int(len(y)), n_patients=n_patients, n_classes=len(classes),
        n_folds_used=len(grouped.fold_scores), grouped=grouped, random=random_,
        gap=gap, std_ratio=std_ratio, narrative=_narrative(grouped, random_, gap, std_ratio),
        model_comparison=model_comparison, xai=xai,
        settings={"n_hvg": n_hvg, "n_svd": n_svd, "max_train_cells": max_train_cells,
                  "benchmark": bool(do_benchmark), "seed": seed, "n_jobs": n_jobs,
                  "min_patients_for_model_comparison": min_patients_for_model_comparison},
        elapsed_seconds=time.time() - t0,
    )
