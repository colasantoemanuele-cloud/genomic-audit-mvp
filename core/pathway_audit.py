"""Modulo C -- Interazioni non lineari e pathway (ESPLORATIVO).

Domanda: in un task di classificazione per cui il disegno lo permette (almeno 8 pazienti), un
modello non lineare (LightGBM) fa meglio della regressione logistica del Modulo A, valutati
lasciando fuori un paziente alla volta? Se sì (porta aperta), quali geni usa il modello, quali coppie
di geni interagiscono e a quali gene set (pathway) appartengono i geni stabili?

Passi (parametri in costanti qui sotto, fissati prima di vedere i dati di validazione):
1. Porta: LeaveOneGroupOut; in ogni fold log-CPM, 2.000 geni più variabili (HVG) e training
   limitato stimati sul solo training, come il Modulo A. Riferimento: la regressione logistica del
   Modulo A. Porta aperta se Δ = media(LightGBM) − media(logistica) ≥ ``DELTA_GATE`` e LightGBM fa
   meglio in più pazienti di quanti in cui fa peggio. Descrittiva: nessun p-value.
2. Spiegazione (porta aperta, oppure ``force_explain=True`` dichiarato): 2.000 HVG calcolati una
   volta su tutte le cellule senza usare le etichette (universo dell'arricchimento);
   StratifiedGroupKFold a 5 fold per paziente; importanza per permutazione sul test (aumento della
   log-loss bilanciata); geni stabili = fra i primi ``TOP_K_FOLD`` in almeno ``STABILITY_QUOTA``
   dei fold.
3. Interazioni: LightGBM sui ``N_INTERACTION_GENES`` geni più importanti; valori di interazione
   SHAP (TreeExplainer, Lundberg et al. 2020) su ``N_SHAP_CELLS`` cellule stratificate per classe e
   paziente; tempo e memoria misurati. Sui 2.000 geni il calcolo non è fattibile (matrice
   n × 2000 × 2000 per classe).
4. Controllo: logistica sui 2.000 geni più i prodotti delle prime ``N_TOP_PAIRS`` coppie, stessi
   fold della porta; quota del divario chiusa. Le coppie sono scelte su tutti i pazienti: la quota
   è un limite superiore.
5. Arricchimento: ipergeometrico unilaterale dei geni stabili contro l'universo, FDR di
   Benjamini-Hochberg per collezione (Hallmark, Reactome, GO BP locali: ``core.gene_sets``).

Limiti: con 8-20 pazienti la porta è rumorosa (la sua frequenza di falsi positivi è misurata nello
studio di calibrazione, non garantita); l'importanza per permutazione divide l'importanza fra geni
correlati; un'interazione SHAP descrive il modello, non un meccanismo biologico; l'arricchimento
dipende dall'universo (2.000 HVG) e dalla soglia di stabilità.

Dipendenze opzionali: ``lightgbm`` e ``shap`` (``pip install genomic-audit[pathway]``).
"""

from __future__ import annotations

import resource
import time
import warnings
from collections.abc import Callable
from dataclasses import dataclass, field

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import hypergeom
from sklearn.base import BaseEstimator, TransformerMixin
from sklearn.exceptions import ConvergenceWarning
from sklearn.metrics import log_loss
from sklearn.model_selection import LeaveOneGroupOut, StratifiedGroupKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.utils.class_weight import compute_sample_weight
from threadpoolctl import threadpool_limits

from core.i18n import tr as _t
from core.leakage_audit import (
    BLAS_THREADS,
    MAX_TRAIN_CELLS_DEFAULT,
    N_HVG_DEFAULT,
    HVGSelector,
    LogCPM,
    _reference_model,
    cap_training,
    fold_macro_f1,
)

MIN_PATIENTS = 8
# minimo di cellule per paziente: i pazienti sotto la soglia sono esclusi (e dichiarati) prima della
# porta. Ricavato dallo studio di calibrazione C1b (dati sintetici, nessuna interazione vera): con 50
# cellule per paziente la porta si apriva per caso nel 20-30% delle repliche; il valore è la più
# piccola densità con porta aperta sotto il nullo ≤ 10% a 8, 12 e 20 pazienti, confermata con semi
# nuovi (METODI §8.1). È un minimo necessario, non sufficiente: nei dati sintetici le classi sono
# bilanciate dentro ogni paziente.
MIN_CELLS_PER_PATIENT = 200
DELTA_GATE = 0.03
N_FOLDS_EXPLAIN = 5
TOP_K_FOLD = 100
STABILITY_QUOTA = 0.8
PERM_MAX_CELLS = 2000
PERM_REPEATS = 3
N_INTERACTION_GENES = 50
N_SHAP_CELLS = 1000
N_TOP_PAIRS = 10
FDR_ALPHA = 0.05
GENE_SET_MIN, GENE_SET_MAX = 5, 500
LGBM_PARAMS = dict(n_estimators=300, learning_rate=0.05, num_leaves=31, min_child_samples=20,
                   subsample=0.8, subsample_freq=1, colsample_bytree=0.5, class_weight="balanced")

EXPLORATORY_NOTE = (
    "Analisi ESPLORATIVA. Il confronto fra modelli è descrittivo (nessun p-value), i geni e le coppie "
    "descrivono il modello e non un meccanismo biologico, e con pochi pazienti tutto va confermato su una "
    "coorte indipendente.")
EXPLORATORY_NOTE_EN = (
    "EXPLORATORY analysis. The model comparison is descriptive (no p-value), genes and pairs describe the "
    "model and not a biological mechanism, and with few patients everything must be confirmed in an "
    "independent cohort.")


def exploratory_note() -> str:
    """Avvertenza del Modulo C nella lingua attiva."""
    return _t(EXPLORATORY_NOTE, EXPLORATORY_NOTE_EN)

Progress = Callable[[str], None]


def _require_optional():
    try:
        import lightgbm  # noqa: F401
        import shap  # noqa: F401
    except ImportError as e:  # pragma: no cover - dipende dall'ambiente
        raise ImportError(_t(
            "il Modulo C richiede le dipendenze opzionali lightgbm e shap: "
            "pip install 'genomic-audit[pathway]' (oppure uv sync --extra pathway)",
            "Module C requires the optional dependencies lightgbm and shap: "
            "pip install 'genomic-audit[pathway]' (or uv sync --extra pathway)")) from e


def _lgbm(seed: int, n_jobs: int):
    from lightgbm import LGBMClassifier
    return LGBMClassifier(**LGBM_PARAMS, random_state=seed, n_jobs=n_jobs, verbose=-1)


# --------------------------------------------------------------------------- #
# Trasformatori
# --------------------------------------------------------------------------- #
class PairProducts(BaseEstimator, TransformerMixin):
    """Dopo log-CPM: tiene i geni HVG stimati sul training e aggiunge come colonne i prodotti
    delle coppie di geni ``pairs`` (indici nella matrice completa). Le colonne aggiunte non
    dipendono dall'HVG del fold."""

    def __init__(self, pairs: tuple[tuple[int, int], ...] = (), n_top: int = N_HVG_DEFAULT):
        self.pairs = pairs
        self.n_top = n_top

    def fit(self, X, y=None):  # noqa: ARG002
        """Stima i geni HVG sul training."""
        self.hvg_ = HVGSelector(self.n_top).fit(X)
        return self

    def transform(self, X):
        """Geni HVG del training più i prodotti delle coppie."""
        X = sp.csr_matrix(X)
        base = self.hvg_.transform(X)
        if not self.pairs:
            return base
        prods = [sp.csr_matrix(X[:, i].multiply(X[:, j])) for i, j in self.pairs]
        return sp.hstack([base] + prods, format="csr")


def _lr_pipe(seed, n_hvg, pairs=()):
    steps = [("logcpm", LogCPM())]
    steps.append(("feat", PairProducts(tuple(pairs), n_hvg)) if pairs else ("hvg", HVGSelector(n_hvg)))
    steps += [("scale", StandardScaler(with_mean=False)), ("clf", _reference_model(seed))]
    return Pipeline(steps)


def _nl_pipe(seed, n_hvg, n_jobs):
    return Pipeline([("logcpm", LogCPM()), ("hvg", HVGSelector(n_hvg)), ("clf", _lgbm(seed, n_jobs))])


# --------------------------------------------------------------------------- #
# Risultati
# --------------------------------------------------------------------------- #
@dataclass(frozen=True)
class GateResult:
    """Confronto logistica / LightGBM con un paziente lasciato fuori per fold."""
    patients: list[str]
    lr_scores: list[float]
    nl_scores: list[float]
    delta: float
    n_better: int
    n_worse: int
    n_ties: int
    is_open: bool
    threshold: float
    sentence: str
    n_absent_folds: int = 0
    n_not_converged: int = 0


@dataclass(frozen=True)
class InteractionPairs:
    """Coppie di geni con l'interazione SHAP media più grande (modello sui geni principali)."""
    pairs: pd.DataFrame  # gene_a, gene_b, score
    genes: list[str]
    n_cells: int
    seconds: float
    peak_rss_mb: float
    model_macro_f1_train: float


@dataclass(frozen=True)
class ExplainResult:
    """Spiegazione del modello non lineare: importanza, geni stabili, interazioni, controllo e
    arricchimento."""
    forced: bool
    universe: list[str]
    importance: pd.DataFrame  # gene x fold (aumento della log-loss), più colonne mean e n_top
    stable_genes: pd.DataFrame  # gene, n_folds_top, mean_importance, higher_in
    interactions: InteractionPairs | None
    closure: dict
    enrichment: pd.DataFrame  # collection, gene_set, k, K, n, N, p, q, genes
    enrichment_pairs: pd.DataFrame
    gene_set_source: str
    seconds_importance: float


@dataclass(frozen=True)
class PathwayAuditResult:
    """Risultato completo del Modulo C."""
    task: str
    n_cells: int
    n_patients: int
    classes: list[str]
    executed: bool
    reason: str
    gate: GateResult | None
    explain: ExplainResult | None
    narrative: str
    settings: dict = field(default_factory=dict)
    elapsed_seconds: float = 0.0


# --------------------------------------------------------------------------- #
# Passi
# --------------------------------------------------------------------------- #
def _fit_predict(pipe, X, y, groups, tr, te, i, classes, max_train, seed):
    tr = cap_training(tr, groups, max_train, seed + i)
    # stesso limite BLAS del Modulo A: la logistica dà gli stessi numeri a qualunque numero di thread
    with threadpool_limits(limits=BLAS_THREADS, user_api="blas"):
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", ConvergenceWarning)
            warnings.filterwarnings("ignore", message=".*feature names.*")
            pipe.fit(X[tr], y[tr])
        pred = pipe.predict(X[te])
    nc = any(issubclass(w.category, ConvergenceWarning) for w in caught)
    s, absent = fold_macro_f1(y[te], pred, classes)
    return s, bool(absent), nc


def _logo_scores(make_pipe, X, y, groups, folds, classes, max_train, seed, progress, label):
    scores, absent, nc = [], 0, 0
    for i, (tr, te) in enumerate(folds):
        s, a, c = _fit_predict(make_pipe(), X, y, groups, tr, te, i, classes, max_train, seed)
        scores.append(s)
        absent += a
        nc += c
        if progress:
            progress(_t(f"[{label}] paziente {i + 1}/{len(folds)}", f"[{label}] patient {i + 1}/{len(folds)}"))
    return scores, absent, nc


def _gate(lr, nl, patients, threshold, absent, nc) -> GateResult:
    d = np.array(nl) - np.array(lr)
    tie = np.isclose(d, 0)
    nb, nw = int(np.sum((d > 0) & ~tie)), int(np.sum((d < 0) & ~tie))
    delta = float(np.mean(nl) - np.mean(lr))
    is_open = bool(delta >= threshold and nb > nw)
    verb = _t("aperta" if is_open else "chiusa", "open" if is_open else "closed")
    sentence = _t(f"Lasciando fuori un paziente alla volta ({len(patients)} pazienti), macro-F1 media: "
                  f"regressione logistica {np.mean(lr):.3f}, LightGBM {np.mean(nl):.3f}; Δ = {delta:+.3f}; "
                  f"LightGBM fa meglio in {nb} pazienti, peggio in {nw}, uguale in {int(tie.sum())}. "
                  f"Porta {verb} (soglia fissata prima: Δ ≥ {threshold:g} e più pazienti in cui fa meglio "
                  f"che peggio). Descrittivo: nessun p-value.",
                  f"Leaving one patient out at a time ({len(patients)} patients), mean macro-F1: logistic "
                  f"regression {np.mean(lr):.3f}, LightGBM {np.mean(nl):.3f}; Δ = {delta:+.3f}; LightGBM does "
                  f"better in {nb} patients, worse in {nw}, equal in {int(tie.sum())}. Gate {verb} (threshold "
                  f"fixed in advance: Δ ≥ {threshold:g} and more patients where it does better than worse). "
                  f"Descriptive: no p-value.")
    return GateResult(patients=list(patients), lr_scores=list(map(float, lr)), nl_scores=list(map(float, nl)),
                      delta=delta, n_better=nb, n_worse=nw, n_ties=int(tie.sum()), is_open=is_open,
                      threshold=threshold, sentence=sentence, n_absent_folds=int(absent), n_not_converged=int(nc))


def _stratified_subsample(y, groups, n, seed) -> np.ndarray:
    """Al più ``n`` indici, con quote proporzionali per (classe, paziente), almeno 1 per strato."""
    if len(y) <= n:
        return np.arange(len(y))
    rng = np.random.default_rng(seed)
    df = pd.DataFrame({"y": y, "g": groups, "i": np.arange(len(y))})
    out = []
    for _, s in df.groupby(["y", "g"], sort=True):
        q = max(1, int(round(n * len(s) / len(df))))
        out.append(rng.choice(s["i"].values, size=min(q, len(s)), replace=False))
    idx = np.concatenate(out)
    if len(idx) > n:
        idx = rng.choice(idx, size=n, replace=False)
    return np.sort(idx)


def permutation_importance_logloss(model, X: np.ndarray, y: np.ndarray, classes: np.ndarray,
                                   candidates: np.ndarray, repeats: int, seed: int) -> np.ndarray:
    """Aumento medio della log-loss (pesata per bilanciare le classi) quando la colonna è permutata.
    Solo le colonne ``candidates`` sono permutate: per le altre (mai usate dagli alberi) la predizione
    non cambia e l'importanza è 0 per costruzione."""
    rng = np.random.default_rng(seed)
    w = compute_sample_weight("balanced", y)
    base = log_loss(y, model.predict_proba(X), sample_weight=w, labels=classes)
    imp = np.zeros(X.shape[1])
    Xp = X.copy()
    for j in candidates:
        orig = Xp[:, j].copy()
        losses = []
        for _ in range(repeats):
            Xp[:, j] = orig[rng.permutation(len(orig))]
            losses.append(log_loss(y, model.predict_proba(Xp), sample_weight=w, labels=classes))
        Xp[:, j] = orig
        imp[j] = float(np.mean(losses) - base)
    return imp


def _hvg_all(Xl, n_hvg) -> np.ndarray:
    return HVGSelector(n_hvg).fit(Xl).genes_


def _importance(Xl, y, groups, classes, genes, max_train, seed, n_jobs, progress):
    """Importanza per permutazione in StratifiedGroupKFold (Xl: log-CPM ristretto all'universo)."""
    n_folds = min(N_FOLDS_EXPLAIN, len(np.unique(groups)))
    sgkf = StratifiedGroupKFold(n_splits=n_folds, shuffle=True, random_state=seed)
    cols = {}
    for i, (tr, te) in enumerate(sgkf.split(Xl, y, groups)):
        tr = cap_training(tr, groups, max_train, seed + i)
        model = _lgbm(seed, n_jobs)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message=".*feature names.*")
            model.fit(Xl[tr], y[tr])
            sub = te[_stratified_subsample(y[te], groups[te], PERM_MAX_CELLS, seed + i)]
            Xte = Xl[sub].toarray().astype(np.float64)
            used = np.flatnonzero(model.booster_.feature_importance(importance_type="split") > 0)
            cols[f"fold_{i + 1}"] = permutation_importance_logloss(model, Xte, y[sub], model.classes_, used,
                                                                    PERM_REPEATS, seed + i)
        if progress:
            progress(_t(f"[importanza] fold {i + 1}/{n_folds}: {len(used)} geni usati dagli alberi",
                        f"[importance] fold {i + 1}/{n_folds}: {len(used)} genes used by the trees"))
    imp = pd.DataFrame(cols, index=pd.Index(genes, name="gene"))
    ranks = imp.rank(ascending=False, method="first")
    in_top = (ranks <= TOP_K_FOLD) & (imp > 0)
    imp["n_top"] = in_top.sum(axis=1)
    imp["mean"] = imp[list(cols)].mean(axis=1)
    return imp.sort_values("mean", ascending=False), n_folds


def _interactions(Xl, y, groups, gene_idx, genes, max_train, seed, n_jobs,
                  n_shap_cells: int = N_SHAP_CELLS) -> InteractionPairs:
    import shap
    t0 = time.perf_counter()
    rss0 = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    tr = cap_training(np.arange(len(y)), groups, max_train, seed)
    Xg = Xl[:, gene_idx].toarray().astype(np.float64)
    model = _lgbm(seed, n_jobs)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message=".*feature names.*")
        model.fit(Xg[tr], y[tr])
        f1_train, _ = fold_macro_f1(y[tr], model.predict(Xg[tr]), model.classes_)
    sub = _stratified_subsample(y, groups, n_shap_cells, seed)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        iv = shap.TreeExplainer(model).shap_interaction_values(Xg[sub])
    iv = np.asarray(iv)
    # forme possibili: (n, f, f) binario; (k, n, f, f) o (n, f, f, k) multiclasse
    f = len(gene_idx)
    if iv.ndim == 4:
        cls_axis = 0 if iv.shape[0] != len(sub) else 3
        score = np.abs(iv).mean(axis=1 if cls_axis == 0 else 0).sum(axis=0 if cls_axis == 0 else -1)
    else:
        score = np.abs(iv).mean(axis=0)
    score = np.asarray(score).reshape(f, f)
    iu = np.triu_indices(f, k=1)
    s = 2 * score[iu]  # l'interazione è divisa a metà fra (i, j) e (j, i)
    order = np.argsort(-s, kind="stable")[:N_TOP_PAIRS]
    pairs = pd.DataFrame({"gene_a": [genes[gene_idx[iu[0][o]]] for o in order],
                          "gene_b": [genes[gene_idx[iu[1][o]]] for o in order],
                          "score": s[order]})
    rss1 = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return InteractionPairs(pairs=pairs, genes=[genes[i] for i in gene_idx], n_cells=len(sub),
                            seconds=time.perf_counter() - t0, peak_rss_mb=max(rss1, rss0) / 1024.0,
                            model_macro_f1_train=float(f1_train))


def enrichment(selected: list[str], universe: list[str], gene_sets: dict[str, dict[str, frozenset[str]]],
               min_size: int = GENE_SET_MIN, max_size: int = GENE_SET_MAX) -> pd.DataFrame:
    """Test ipergeometrico unilaterale (sovrarappresentazione) dei geni ``selected`` in ogni gene
    set, con universo ``universe``; FDR di Benjamini-Hochberg separata per collezione. Solo set con
    ``min_size``-``max_size`` geni nell'universo. Una riga per set testato, ordinate per p."""
    uni = set(universe)
    sel = set(selected) & uni
    N, n = len(uni), len(sel)
    rows = []
    for coll, sets in gene_sets.items():
        part = []
        for name, gs in sets.items():
            inter = gs & uni
            K = len(inter)
            if K < min_size or K > max_size:
                continue
            hit = sel & inter
            k = len(hit)
            p = float(hypergeom.sf(k - 1, N, K, n)) if n else 1.0
            part.append({"collection": coll, "gene_set": name, "k": k, "K": K, "n": n, "N": N, "p": p,
                         "genes": ",".join(sorted(hit))})
        if part:
            df = pd.DataFrame(part)
            df["q"] = _bh(df["p"].values)
            rows.append(df)
    if not rows:
        return pd.DataFrame(columns=["collection", "gene_set", "k", "K", "n", "N", "p", "q", "genes"])
    return pd.concat(rows, ignore_index=True).sort_values(["p", "collection", "gene_set"]).reset_index(drop=True)


def _bh(p: np.ndarray) -> np.ndarray:
    m = len(p)
    order = np.argsort(p, kind="stable")
    ranked = p[order] * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(q, 1.0)
    return out


def _higher_in(Xl_col: np.ndarray, y: np.ndarray, classes: np.ndarray) -> str:
    means = [float(Xl_col[y == c].mean()) for c in classes]
    return str(classes[int(np.argmax(means))])


# --------------------------------------------------------------------------- #
# Orchestratore
# --------------------------------------------------------------------------- #
def run_pathway_audit(
    adata: ad.AnnData,
    target_col: str,
    patient_col: str,
    gene_sets: dict[str, dict[str, frozenset[str]]] | None = None,
    gene_set_source: str = "",
    force_explain: bool = False,
    seed: int = 0,
    max_train_cells: int | None = MAX_TRAIN_CELLS_DEFAULT,
    n_hvg: int = N_HVG_DEFAULT,
    min_patients: int = MIN_PATIENTS,
    min_cells_per_patient: int = MIN_CELLS_PER_PATIENT,
    delta_gate: float = DELTA_GATE,
    n_interaction_genes: int = N_INTERACTION_GENES,
    n_shap_cells: int = N_SHAP_CELLS,
    n_jobs: int = -1,
    progress: Progress | None = None,
) -> PathwayAuditResult:
    """Esegue il Modulo C. I pazienti con meno di ``min_cells_per_patient`` cellule sono esclusi (il
    risultato li elenca); con meno di ``min_patients`` pazienti rimasti non esegue nulla e lo dichiara.
    ``gene_sets=None``: le collezioni locali di ``core.gene_sets``. ``force_explain=True`` esegue la
    spiegazione anche con la porta chiusa (per un controllo positivo), e il risultato lo dichiara.
    ``n_interaction_genes`` e ``n_shap_cells`` riducono il calcolo delle interazioni (test, studi di
    calibrazione); i default sono quelli dichiarati in METODI."""
    _require_optional()
    t0 = time.time()
    if n_jobs is None or n_jobs < 1:
        import os
        n_jobs = max(1, (os.cpu_count() or 1) - 1)
    obs = adata.obs
    for c in (target_col, patient_col):
        if c not in obs.columns:
            raise ValueError(_t(f"colonna '{c}' non trovata in adata.obs", f"column '{c}' not found in adata.obs"))
    mask = obs[target_col].notna().values & obs[patient_col].notna().values
    y = obs[target_col].astype(str).values[mask]
    groups = obs[patient_col].astype(str).values[mask]
    X = sp.csr_matrix(adata.X[mask] if mask.sum() < len(obs) else adata.X)
    if X.nnz and ((X.data < 0).any() or not np.allclose(X.data[:1_000_000], np.round(X.data[:1_000_000]))):
        raise ValueError(_t("il Modulo C richiede conteggi grezzi interi non negativi in adata.X",
                            "Module C requires non-negative integer raw counts in adata.X"))
    genes = np.asarray(adata.var_names.astype(str))
    counts = pd.Series(groups).value_counts()
    few = counts[counts < min_cells_per_patient]
    excluded = {str(k): int(v) for k, v in sorted(few.items())}
    if excluded:
        keep = ~np.isin(groups, list(excluded))
        X, y, groups = X[keep], y[keep], groups[keep]
    classes = np.array(sorted(np.unique(y)))
    patients = np.unique(groups)
    settings = {"seed": seed, "n_hvg": n_hvg, "max_train_cells": max_train_cells, "min_patients": min_patients,
                "min_cells_per_patient": min_cells_per_patient, "excluded_patients": excluded,
                "delta_gate": delta_gate, "lgbm": LGBM_PARAMS, "n_folds_explain": N_FOLDS_EXPLAIN,
                "top_k_fold": TOP_K_FOLD, "stability_quota": STABILITY_QUOTA, "perm_repeats": PERM_REPEATS,
                "perm_max_cells": PERM_MAX_CELLS, "n_interaction_genes": n_interaction_genes,
                "n_shap_cells": n_shap_cells, "n_top_pairs": N_TOP_PAIRS, "fdr": FDR_ALPHA,
                "gene_set_size": [GENE_SET_MIN, GENE_SET_MAX], "force_explain": force_explain}
    base = dict(task=target_col, n_cells=int(len(y)), n_patients=int(len(patients)), classes=list(classes),
                settings=settings)
    if len(patients) < min_patients:
        why_few = ""
        if excluded:
            n = len(excluded)
            who = _t("1 paziente escluso" if n == 1 else f"{n} pazienti esclusi",
                     "1 patient excluded" if n == 1 else f"{n} patients excluded")
            why_few = _t(f" ({who} perché con meno di {min_cells_per_patient} cellule: {_list_excluded(excluded)})",
                         f" ({who} because with fewer than {min_cells_per_patient} cells: "
                         f"{_list_excluded(excluded)})")
        reason = _t(f"Modulo C non eseguito: servono almeno {min_patients} pazienti con almeno "
                    f"{min_cells_per_patient} cellule, ce ne sono {len(patients)}{why_few}. Con meno pazienti, o "
                    f"con poche cellule per paziente, il confronto fra modelli lasciando fuori un paziente alla "
                    f"volta è troppo instabile per decidere se un modello non lineare aggiunge qualcosa: nello "
                    f"studio di calibrazione la porta si apriva per caso fino al 30% delle volte.",
                    f"Module C not run: at least {min_patients} patients with at least {min_cells_per_patient} "
                    f"cells are needed, there are {len(patients)}{why_few}. With fewer patients, or with few "
                    f"cells per patient, the model comparison leaving one patient out at a time is too unstable "
                    f"to decide whether a non-linear model adds anything: in the calibration study the gate "
                    f"opened by chance up to 30% of the time.")
        return PathwayAuditResult(**base, executed=False, reason=reason, gate=None, explain=None,
                                  narrative=reason, elapsed_seconds=time.time() - t0)
    if len(classes) < 2:
        raise ValueError(_t(f"servono almeno 2 classi in '{target_col}'", f"at least 2 classes are needed in '{target_col}'"))
    excl_note = ""
    if excluded:
        n = len(excluded)
        who = _t("Escluso 1 paziente" if n == 1 else f"Esclusi {n} pazienti",
                 "Excluded 1 patient" if n == 1 else f"Excluded {n} patients")
        excl_note = _t(f"{who} con meno di {min_cells_per_patient} cellule "
                       f"({_list_excluded(excluded)}); analisi su {len(patients)} pazienti. ",
                       f"{who} with fewer than {min_cells_per_patient} cells "
                       f"({_list_excluded(excluded)}); analysis on {len(patients)} patients. ")
    per_class = pd.Series(groups).groupby(y).nunique()
    if (per_class < 2).any():
        raise ValueError(_t("ogni classe deve comparire in almeno 2 pazienti: ",
                            "each class must appear in at least 2 patients: ")
                         + ", ".join(f"{c} in {n}" for c, n in per_class.items() if n < 2))

    # 1. porta
    logo = list(LeaveOneGroupOut().split(X, y, groups))
    pat_order = [str(groups[te][0]) for _, te in logo]
    lr, a1, nc1 = _logo_scores(lambda: _lr_pipe(seed, n_hvg), X, y, groups, logo, classes,
                               max_train_cells, seed, progress, _t("logistica", "logistic"))
    nl, a2, _ = _logo_scores(lambda: _nl_pipe(seed, n_hvg, n_jobs), X, y, groups, logo, classes,
                             max_train_cells, seed, progress, "LightGBM")
    gate = _gate(lr, nl, pat_order, delta_gate, a1, nc1)
    if not gate.is_open and not force_explain:
        narrative = (excl_note + gate.sentence
                     + _t(" Spiegazione e pathway non calcolati (porta chiusa). ",
                          " Explanation and pathways not computed (closed gate). ")
                     + exploratory_note())
        return PathwayAuditResult(**base, executed=True, reason=_t("porta chiusa", "closed gate"), gate=gate, explain=None,
                                  narrative=narrative, elapsed_seconds=time.time() - t0)

    # 2. importanza e geni stabili sull'universo fisso
    t1 = time.time()
    Xl_full = LogCPM().transform(X)
    uni_idx = _hvg_all(Xl_full, n_hvg)
    universe = [str(g) for g in genes[uni_idx]]
    Xl = sp.csr_matrix(Xl_full[:, uni_idx])
    imp, n_folds = _importance(Xl, y, groups, classes, universe, max_train_cells, seed, n_jobs, progress)
    need = int(np.ceil(STABILITY_QUOTA * n_folds - 1e-9))
    stable = imp[imp["n_top"] >= need]
    pos = {g: i for i, g in enumerate(universe)}
    stable_df = pd.DataFrame({
        "gene": stable.index, "n_folds_top": stable["n_top"].values, "mean_importance": stable["mean"].values,
        "higher_in": [_higher_in(Xl[:, pos[g]].toarray().ravel(), y, classes) for g in stable.index]})
    secs_imp = time.time() - t1

    # 3. interazioni
    top = [g for g in imp.index[:n_interaction_genes] if imp.loc[g, "mean"] > 0]
    inter = None
    if len(top) >= 2:
        inter = _interactions(Xl, y, groups, np.array([pos[g] for g in top]), universe, max_train_cells,
                              seed, n_jobs, n_shap_cells)

    # 4. controllo con i termini di interazione (indici nella matrice completa)
    closure = {"lr": float(np.mean(lr)), "nl": float(np.mean(nl)), "lr_inter": None, "closure": None,
               "n_pairs": 0}
    if inter is not None and len(inter.pairs):
        gi = {g: i for i, g in enumerate(genes)}
        pairs = tuple((gi[a], gi[b]) for a, b in zip(inter.pairs["gene_a"], inter.pairs["gene_b"]))
        li, _, _ = _logo_scores(lambda: _lr_pipe(seed, n_hvg, pairs), X, y, groups, logo, classes,
                                max_train_cells, seed, progress,
                                _t("logistica + interazioni", "logistic + interactions"))
        closure.update(lr_inter=float(np.mean(li)), n_pairs=len(pairs), lr_inter_scores=list(map(float, li)))
        gap = closure["nl"] - closure["lr"]
        if gap > 0:
            closure["closure"] = float((closure["lr_inter"] - closure["lr"]) / gap)

    # 5. arricchimento
    if gene_sets is None:
        from core.gene_sets import BUNDLED_VERSION, load_gene_sets
        gene_sets = load_gene_sets()
        gene_set_source = gene_set_source or BUNDLED_VERSION
    enr = enrichment(list(stable_df["gene"]), universe, gene_sets)
    pair_genes = sorted(set(inter.pairs["gene_a"]) | set(inter.pairs["gene_b"])) if inter is not None else []
    enr_pairs = enrichment(pair_genes, universe, gene_sets)

    explain = ExplainResult(forced=bool(force_explain and not gate.is_open), universe=universe, importance=imp,
                            stable_genes=stable_df, interactions=inter, closure=closure, enrichment=enr,
                            enrichment_pairs=enr_pairs, gene_set_source=gene_set_source, seconds_importance=secs_imp)
    narrative = excl_note + _narrative(gate, explain, n_folds, need)
    return PathwayAuditResult(**base, executed=True, reason="", gate=gate, explain=explain, narrative=narrative,
                              elapsed_seconds=time.time() - t0)


def _list_excluded(excluded: dict[str, int], n_max: int = 10) -> str:
    items = [f"{k}: {v}" for k, v in excluded.items()]
    more = _t(f", e altri {len(items) - n_max}", f", and {len(items) - n_max} more") if len(items) > n_max else ""
    return ", ".join(items[:n_max]) + more


def _narrative(gate: GateResult, ex: ExplainResult, n_folds: int, need: int) -> str:
    parts = [gate.sentence]
    if ex.forced:
        parts.append(_t("La spiegazione è stata calcolata su richiesta esplicita anche se la porta è chiusa "
                        "(uso previsto: controllo positivo).",
                        "The explanation was computed on explicit request even though the gate is closed "
                        "(intended use: positive control)."))
    parts.append(_t(f"Geni stabili (fra i primi {TOP_K_FOLD} per importanza in almeno {need} fold su {n_folds}): "
                    f"{len(ex.stable_genes)} su un universo di {len(ex.universe)} geni.",
                    f"Stable genes (among the top {TOP_K_FOLD} by importance in at least {need} folds out of "
                    f"{n_folds}): {len(ex.stable_genes)} out of a universe of {len(ex.universe)} genes."))
    if ex.interactions is not None and len(ex.interactions.pairs):
        top = ex.interactions.pairs.iloc[0]
        it = ex.interactions
        parts.append(_t(f"Coppia con l'interazione SHAP media più grande nel modello sui {len(it.genes)} "
                        f"geni principali: {top.gene_a} × {top.gene_b} (calcolo su {it.n_cells} cellule, "
                        f"{it.seconds:.0f} s).",
                        f"Pair with the largest mean SHAP interaction in the model on the {len(it.genes)} top "
                        f"genes: {top.gene_a} × {top.gene_b} (computed on {it.n_cells} cells, {it.seconds:.0f} s)."))
    c = ex.closure
    if c.get("lr_inter") is not None:
        cl = (_t("non definita (LightGBM non supera la logistica)", "undefined (LightGBM does not beat the logistic)")
              if c["closure"] is None else f"{c['closure']:.0%}")
        parts.append(_t(f"Aggiungendo alla logistica i prodotti delle prime {c['n_pairs']} coppie la macro-F1 passa "
                        f"da {c['lr']:.3f} a {c['lr_inter']:.3f} (LightGBM {c['nl']:.3f}): quota del divario chiusa "
                        f"{cl}; limite superiore, perché le coppie sono scelte su tutti i pazienti.",
                        f"Adding the products of the top {c['n_pairs']} pairs to the logistic regression, the "
                        f"macro-F1 goes from {c['lr']:.3f} to {c['lr_inter']:.3f} (LightGBM {c['nl']:.3f}): share "
                        f"of the gap closed {cl}; an upper bound, because the pairs are chosen on all patients."))
    sig = ex.enrichment[ex.enrichment["q"] < FDR_ALPHA]
    if len(sig):
        best = ", ".join(f"{r.gene_set} ({r.collection}, q = {r.q:.2g})" for r in sig.head(3).itertuples())
        parts.append(_t(f"Gene set arricchiti fra i geni stabili (FDR < {FDR_ALPHA:g} per collezione): {len(sig)}; "
                        f"i primi: {best}.",
                        f"Gene sets enriched among the stable genes (FDR < {FDR_ALPHA:g} per collection): "
                        f"{len(sig)}; the top ones: {best}."))
    else:
        parts.append(_t(f"Nessun gene set arricchito fra i geni stabili a FDR < {FDR_ALPHA:g}.",
                        f"No gene set enriched among the stable genes at FDR < {FDR_ALPHA:g}."))
    parts.append(exploratory_note())
    return " ".join(parts)
