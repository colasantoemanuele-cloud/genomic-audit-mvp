"""Hi-Fi: scomposizione dell'importanza in parte unica, ridondante e sinergica (modulo autonomo).

Metodo: Ontivero-Ortega et al., Chaos, Solitons & Fractals 2025 e Phys. Rev. E 2025, L033301.
Le definizioni sono quelle della specifica del progetto, derivate dai due articoli.

Definizioni. Per una variabile x, le altre Z, il target y e un errore ε:

- L_z(x→y) = ε(y|z) − ε(y|x,z) per z ⊆ Z (LOCO); L_∅ = ε(y|∅) − ε(y|x);
- z_min e z_max: sottoinsiemi che rendono L_z minimo e massimo, cercati in modo greedy;
- U = L_zmin;  R = L_∅ − L_zmin;  S = L_zmax − L_∅;  quindi U + R + S = L_zmax;
- punteggi locali: le stesse differenze sull'errore e_i di ogni riga, con z_min e z_max trovati a
  livello globale. La loro media è il punteggio globale.

Scelte di questa implementazione, NON prese dagli articoli:

1. Arresto della ricerca greedy. Si aggiunge la variabile che più riduce (z_min) o aumenta (z_max)
   L_z; ci si ferma quando il suo miglioramento non supera il 95° percentile del MASSIMO miglioramento
   fra tutte le candidate su 100 surrogati. L'articolo rimanda a Phys. Rev. E senza dettagli.
   In ogni surrogato le righe delle candidate sono permutate entro paziente, con la stessa permutazione
   per tutte (le correlazioni fra candidate restano). Il massimo corregge per le candidate di un passo,
   non per i passi, i due versi e le variabili valutate: sotto il nullo circa il 5% delle variabili ha
   comunque uno z non vuoto.
   Scelta conservativa: la permutazione entro paziente impedisce alle variabili costanti entro paziente
   di entrare in z (permutarle non le cambia, quindi il guadagno osservato non supera mai i surrogati).
   Il loro guadagno resterebbe in ogni surrogato, alzando la soglia per le altre, e la ridondanza con
   loro finirebbe tutta in U. Perciò ``hifi`` si ferma con un errore se in X ci sono variabili con quota
   di varianza entro paziente sotto ``MIN_WITHIN_SHARE`` (1%, scelta del progetto): vanno escluse da X.
   Di conseguenza U va letta come "non spiegata dalle altre variabili che variano entro paziente".
   In una prova simulata (8 e 30 pazienti, quota da 1.3% a 28%) la ridondanza è rilevata correttamente;
   altri disegni non sono verificati.
   Una variabile aggiunta a z non è di per sé una prova d'interazione.
2. Target binario: il default è ``task="lpm"`` (etichetta 0/1 come numero, minimi quadrati, errore
   quadratico). Come in regressione y è z-score, quindi gli errori sono frazioni di p(1 − p). L'errore
   quadratico è additivo fra predittori indipendenti; la log-loss no (S > 0 anche senza interazione).
   ``task="classification"`` (logistica L2, log-loss in nat) resta come analisi di sensibilità: senza
   forma chiusa il test sul massimo costa candidate × surrogati fit per passo. Con molte variabili si usa invece ``logistic_sensitivity``:
   U, R e S con la logistica sugli z_min e z_max trovati da lpm, senza ripetere la ricerca; misura la
   sensibilità dei punteggi, non della selezione, e su quegli z la logistica non è ottimizzata (R e S
   possono essere negativi). Solo due classi; la classe
   1 è la seconda in ordine. Entrambi gli adattamenti sono scelte del progetto.
3. Errori fuori campione (GroupKFold sui pazienti): L può essere negativo. La media è pesata per riga,
   non per paziente.
4. ε(y|∅): errore della costante (media o prevalenza) stimata sul training di ogni fold
   (``baseline="oof"``), fuori campione come gli altri errori. Con ``baseline="global"`` (varianza o
   prevalenza su tutte le righe) la costante è favorita se y varia fra pazienti, e compare una
   sinergia falsa anche per variabili nulle.
5. z-score calcolato una volta su tutte le righe, anche per y in regressione e lpm (errori in unità di
   varianza di y). Non usa y per trasformare X.
6. Regressione lineare in forma chiusa dalle matrici dei momenti di ogni fold, con una penalità
   minima ``RIDGE`` per la sola stabilità numerica (colonne collineari). I surrogati aggiungono una
   colonna alla volta con il complemento di Schur.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from joblib import Parallel, delayed
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import GroupKFold
from threadpoolctl import threadpool_limits

N_FOLDS = 5
N_SURROGATES = 100
SURROGATE_PERCENTILE = 95.0
C_LOGISTIC = 1.0
RIDGE = 1e-9  # per riga di training, su colonne z-score: solo stabilità numerica
MIN_WITHIN_SHARE = 0.01  # quota minima di varianza entro paziente di ogni variabile
EPS_PROB = 1e-15
SURROGATE_CHUNK = 10  # surrogati per blocco: limita la memoria
TASKS = ("regression", "lpm", "classification")


@dataclass
class HiFiResult:
    """``table``: una riga per variabile. ``U``, ``R``, ``S``: matrici locali (righe × variabili)."""
    table: pd.DataFrame
    U: pd.DataFrame
    R: pd.DataFrame
    S: pd.DataFrame
    baseline_error: float
    n_folds: int
    task: str


def _log_loss_rows(y: np.ndarray, p: np.ndarray) -> np.ndarray:
    p = np.clip(p, EPS_PROB, 1 - EPS_PROB)
    return -(y * np.log(p) + (1 - y) * np.log(1 - p))


class _Engine:
    """Errori fuori campione di un sottoinsieme di colonne. Gli errori medi sono messi in cache."""

    def __init__(self, X, y, folds, baseline, c):
        self.X, self.y, self.folds, self.baseline, self.c = X, y, folds, baseline, c
        self._cache: dict[tuple[int, ...], float] = {}

    def rows(self, cols) -> np.ndarray:
        """Errore di ogni riga con le colonne ``cols``."""
        cols = sorted(cols)
        if not cols:
            return self._rows_empty()
        return self._rows_matrix(self.X[:, cols])

    def error(self, cols) -> float:
        key = tuple(sorted(cols))
        if key not in self._cache:
            self._cache[key] = self._error(key)
        return self._cache[key]

    def loco(self, x: int, z) -> float:
        return self.error(z) - self.error([*z, x])

    def _error(self, key) -> float:
        return float(self.rows(key).mean())

    def _rows_empty(self) -> np.ndarray:
        if self.baseline == "global":
            return self._rows_constant(np.full(len(self.y), self.y.mean()))
        pred = np.empty(len(self.y))
        for tr, te in self.folds:
            pred[te] = self.y[tr].mean()
        return self._rows_constant(pred)


class _Regression(_Engine):
    """Minimi quadrati in forma chiusa: i momenti di ogni fold bastano per l'errore medio."""

    def __init__(self, X, y, folds, baseline, c):
        super().__init__(X, y, folds, baseline, c)
        n = len(y)
        self.D = np.column_stack([X, np.ones(n), y])  # colonne: X, intercetta, y
        self.one, self.iy = X.shape[1], X.shape[1] + 1
        self.gte = np.stack([self.D[te].T @ self.D[te] for _, te in folds])
        self.gtr = self.gte.sum(axis=0)[None] - self.gte
        self.ntr = np.array([len(tr) for tr, _ in folds], dtype=float)

    def _rows_constant(self, pred):
        return (self.y - pred) ** 2

    def _ridge(self, k):
        r = np.eye(k) * RIDGE
        r[-1, -1] = 0.0  # l'intercetta è l'ultima colonna e non è penalizzata
        return r * self.ntr[:, None, None]

    def _beta(self, gtr_xx, gtr_xy):
        return np.linalg.solve(gtr_xx + self._ridge(gtr_xx.shape[-1]), gtr_xy[..., None])[..., 0]

    def _rows_matrix(self, A):
        A1 = np.column_stack([A, np.ones(len(A))])
        e = np.empty(len(self.y))
        for f, (tr, te) in enumerate(self.folds):
            G, v = A1[tr].T @ A1[tr], A1[tr].T @ self.y[tr]
            r = np.eye(A1.shape[1]) * RIDGE * self.ntr[f]
            r[-1, -1] = 0.0
            e[te] = (self.y[te] - A1[te] @ np.linalg.solve(G + r, v)) ** 2
        return e

    def _error(self, key):
        if not key:
            return float(self._rows_empty().mean())
        idx = np.array([*key, self.one])
        xx = np.ix_(np.arange(len(self.folds)), idx, idx)
        b = self._beta(self.gtr[xx], self.gtr[:, idx, self.iy])
        sse = (self.gte[:, self.iy, self.iy] - 2 * (b * self.gte[:, idx, self.iy]).sum(1)
               + np.einsum("fi,fij,fj->f", b, self.gte[xx], b))
        return float(sse.sum() / len(self.y))

    def surrogate_loco(self, x, z, cands, perms) -> np.ndarray:
        """L_{z ∪ c permutata}(x): matrice surrogati × candidate.

        Permutare le candidate o, al contrario, tutte le altre colonne dà lo stesso allineamento: si
        permutano z, x e y, che sono meno. Le permutazioni restano dentro il fold di test.
        """
        base = np.array([*z, x, self.one, self.iy])
        ix = len(z)
        without = [i for i in range(len(base)) if i != ix]
        out = []
        for start in range(0, len(perms), SURROGATE_CHUNK):
            block = perms[start:start + SURROGATE_CHUNK]
            cross = np.empty((len(self.folds), len(block), len(base), len(cands)))
            for f, (_, te) in enumerate(self.folds):
                A = self.X[np.ix_(te, cands)]
                for s, perm in enumerate(block):
                    cross[f, s] = self.D[np.ix_(np.argsort(perm)[te], base)].T @ A
            out.append(self._added_error(base[without], cross[:, :, without], cands)
                       - self._added_error(base, cross, cands))
        return np.concatenate(out)

    def _added_error(self, base, cross, cands):
        """Errore del modello ``base`` (l'ultima colonna è y) più una colonna permutata, per ogni candidata."""
        cols, total = base[:-1], 0.0
        sum_cross = cross.sum(0)
        for f in range(len(self.folds)):
            def blocks(G):
                return G[np.ix_(cols, cols)], G[cols, self.iy], G[self.iy, self.iy], G[cands, cands]
            Gt, vt, _, qt = blocks(self.gtr[f])
            Ge, ve, ye, qe = blocks(self.gte[f])
            ct, ce = sum_cross - cross[f], cross[f]                  # surrogati × (colonne, y) × candidate
            Gr = Gt + self._ridge(len(cols))[f]
            b = np.linalg.solve(Gr, vt)
            w = np.linalg.solve(Gr, ct[:, :-1])                      # surrogati × colonne × candidate
            schur = qt + RIDGE * self.ntr[f] - (ct[:, :-1] * w).sum(1)
            g = (ct[:, -1] - np.einsum("k,skc->sc", b, ct[:, :-1])) / schur
            sse0 = ye - 2 * b @ ve + b @ Ge @ b
            # il residuo diventa r − g (a − B w)
            ar = ce[:, -1] - np.einsum("k,skc->sc", b, ce[:, :-1])
            ar = ar - np.einsum("skc,k->sc", w, ve - Ge @ b)
            aa = qe - 2 * (w * ce[:, :-1]).sum(1) + (w * (Ge @ w)).sum(1)
            total = total + sse0 - 2 * g * ar + g ** 2 * aa
        return total / len(self.y)


class _Classification(_Engine):
    """Regressione logistica L2 (due classi), log-loss in nat."""

    def _rows_constant(self, pred):
        return _log_loss_rows(self.y, pred)

    def _rows_matrix(self, A):
        p = np.empty(len(self.y))
        for tr, te in self.folds:
            m = LogisticRegression(C=self.c, solver="newton-cholesky", max_iter=100)
            p[te] = m.fit(A[tr], self.y[tr]).predict_proba(A[te])[:, 1]
        return _log_loss_rows(self.y, p)

    def surrogate_loco(self, x, z, cands, perms) -> np.ndarray:
        """L_{z ∪ c permutata}(x): matrice surrogati × candidate (un fit per ogni modello: lento)."""
        base, out = sorted([*z, x]), np.empty((len(perms), len(cands)))
        ix = base.index(x)
        for s, perm in enumerate(perms):
            for k, cand in enumerate(cands):
                A = np.column_stack([self.X[:, base], self.X[perm, cand]])
                out[s, k] = self._rows_matrix(np.delete(A, ix, axis=1)).mean() - self._rows_matrix(A).mean()
        return out


def _within_group_permutations(groups: np.ndarray, n_perm: int, rng) -> np.ndarray:
    """Permutazioni delle righe entro gruppo (una per riga della matrice)."""
    perms = np.empty((n_perm, len(groups)), dtype=np.int64)
    for g in np.unique(groups):
        idx = np.flatnonzero(groups == g)
        perms[:, idx] = rng.permuted(np.tile(idx, (n_perm, 1)), axis=1)
    return perms


def _greedy(engine: _Engine, groups: np.ndarray, x: int, sign: int, n_surrogates: int, seed: int,
            max_z: int | None) -> list[int]:
    """Sottoinsieme che minimizza (``sign=-1``) o massimizza (``sign=+1``) L_z; arresto sul massimo dei surrogati."""
    p = engine.X.shape[1]
    z: list[int] = []
    current = engine.loco(x, z)
    while len(z) < (p - 1 if max_z is None else min(max_z, p - 1)):
        cands = [c for c in range(p) if c != x and c not in z]
        gains = np.array([sign * (engine.loco(x, [*z, c]) - current) for c in cands])
        k = int(np.argmax(gains))
        if gains[k] <= 0:
            break
        # il seme dipende da variabile, verso e passo: il risultato non dipende dall'ordine di calcolo
        rng = np.random.default_rng([seed, x, int(sign > 0), len(z)])
        perms = _within_group_permutations(groups, n_surrogates, rng)
        null = (sign * (engine.surrogate_loco(x, z, cands, perms) - current)).max(axis=1)
        if gains[k] <= np.percentile(null, SURROGATE_PERCENTILE):
            break
        z.append(cands[k])
        current = engine.loco(x, z)
    return z


def _validate(X, y, groups, task):
    X, y, groups = np.asarray(X, dtype=float), np.asarray(y), np.asarray(groups)
    if task == "auto":
        task = "lpm" if len(np.unique(y)) == 2 else "regression"
    if task not in TASKS:
        raise ValueError(f"task deve essere 'auto' o uno di {TASKS}: {task!r}")
    if X.ndim != 2 or y.ndim != 1 or groups.ndim != 1 or not len(X) == len(y) == len(groups):
        raise ValueError("servono X (righe × variabili), y e gruppi con lo stesso numero di righe")
    if X.shape[1] < 1 or not np.isfinite(X).all():
        raise ValueError("X deve avere almeno una variabile e nessun valore mancante o infinito")
    sd = X.std(axis=0)
    if (sd == 0).any():
        raise ValueError(f"variabili costanti: {np.flatnonzero(sd == 0).tolist()}")
    X = (X - X.mean(axis=0)) / sd
    if len(np.unique(groups)) == len(groups):
        raise ValueError("ogni gruppo ha una sola riga: la permutazione entro gruppo non è possibile")
    if task != "regression":
        classes = np.unique(y)
        if len(classes) != 2:
            raise ValueError(f"lpm e classificazione richiedono due classi, trovate {len(classes)}")
        y = (y == classes[1]).astype(float)
    if task != "classification":
        y = y.astype(float)
        if not np.isfinite(y).all() or y.std() == 0:
            raise ValueError("y deve essere finito e non costante")
        y = (y - y.mean()) / y.std()
    return X, y, groups, task


def within_share(X, groups) -> np.ndarray:
    """Quota della varianza di ogni colonna che sta entro i gruppi (1 − devianza fra gruppi / totale)."""
    X = np.asarray(X, dtype=float)
    _, code = np.unique(np.asarray(groups), return_inverse=True)
    sums = np.zeros((code.max() + 1, X.shape[1]))
    np.add.at(sums, code, X)
    within = X - (sums / np.bincount(code)[:, None])[code]
    return (within ** 2).sum(axis=0) / ((X - X.mean(axis=0)) ** 2).sum(axis=0)


def make_folds(groups, n_folds: int = N_FOLDS) -> list[tuple[np.ndarray, np.ndarray]]:
    """Fold GroupKFold (training, test): un gruppo non è mai in entrambi."""
    groups = np.asarray(groups)
    k = min(n_folds, len(np.unique(groups)))
    if k < 2:
        raise ValueError("servono almeno due gruppi")
    return list(GroupKFold(n_splits=k).split(np.zeros(len(groups)), groups=groups))


def _prepare(X, y, groups, task, names, n_folds, baseline):
    if baseline not in ("global", "oof"):
        raise ValueError("baseline deve essere 'global' o 'oof'")
    if names is None:
        names = list(X.columns) if isinstance(X, pd.DataFrame) else [f"x{j}" for j in range(np.shape(X)[1])]
    X, y, groups, task = _validate(X, y, groups, task)
    if len(names) != X.shape[1]:
        raise ValueError("names deve avere un nome per ogni variabile")
    if len(set(names)) != len(names):
        raise ValueError("i nomi delle variabili devono essere distinti")
    share = within_share(X, groups)
    low = [f"{n} ({q:.2%})" for n, q in zip(names, share) if q < MIN_WITHIN_SHARE]
    if low:
        raise ValueError(f"variabili (quasi) costanti entro paziente, da escludere da X: {', '.join(low)}; "
                         f"quota minima di varianza entro paziente {MIN_WITHIN_SHARE:.0%}")
    folds = make_folds(groups, n_folds)
    if task == "classification" and any(len(np.unique(y[tr])) < 2 for tr, _ in folds):
        raise ValueError("un fold di training contiene una sola classe")
    return X, y, groups, list(names), folds, task


def _score(engine: _Engine, names, selected, task: str) -> HiFiResult:
    """Punteggi globali e locali; ``selected``: (variabile, z_min, z_max) come indici di colonna."""
    rows, loc = [], {"U": {}, "R": {}, "S": {}}
    for x, zmin, zmax in selected:
        l0, lmin, lmax = (engine.loco(x, z) for z in ([], zmin, zmax))
        e0, emin, emax = (engine.rows(z) - engine.rows([*z, x]) for z in ([], zmin, zmax))
        loc["U"][names[x]], loc["R"][names[x]], loc["S"][names[x]] = emin, e0 - emin, emax - e0
        rows.append({"variable": names[x], "U": lmin, "R": l0 - lmin, "S": lmax - l0,
                     "L_empty": l0, "L_zmax": lmax,
                     "z_min": [names[j] for j in zmin], "z_max": [names[j] for j in zmax]})
    return HiFiResult(table=pd.DataFrame(rows).set_index("variable"),
                      U=pd.DataFrame(loc["U"]), R=pd.DataFrame(loc["R"]), S=pd.DataFrame(loc["S"]),
                      baseline_error=engine.error([]), n_folds=len(engine.folds), task=task)


def _select(engine, groups, x, n_surrogates, seed, max_z):
    with threadpool_limits(limits=1):  # anche nei processi figli
        return (x, _greedy(engine, groups, x, -1, n_surrogates, seed, max_z),
                _greedy(engine, groups, x, +1, n_surrogates, seed, max_z))


def hifi(X, y, groups, task: str = "auto", names=None, variables=None, n_folds: int = N_FOLDS,
         n_surrogates: int = N_SURROGATES, seed: int = 0, max_z: int | None = None,
         c: float = C_LOGISTIC, baseline: str = "oof", n_jobs: int = 1) -> HiFiResult:
    """Punteggi Hi-Fi globali e locali.

    ``task``: ``regression``, ``lpm``, ``classification`` (logistica) oppure ``auto`` (lpm se y ha due
    valori, altrimenti regressione).
    ``variables``: indici delle variabili da valutare (default: tutte; le altre restano candidate per z).
    ``max_z``: massimo di variabili in z (default: nessun limite).
    ``n_jobs``: processi per la ricerca di z, una variabile per compito (un thread ciascuno); i semi dipendono
    dalla variabile, quindi il risultato non cambia. Vedi la docstring del modulo per le
    scelte che non vengono dagli articoli, fra cui il test di arresto.
    """
    X, y, groups, names, folds, task = _prepare(X, y, groups, task, names, n_folds, baseline)
    variables = range(X.shape[1]) if variables is None else list(variables)
    with threadpool_limits(limits=1):
        engine = (_Classification if task == "classification" else _Regression)(X, y, folds, baseline, c)
        selected = Parallel(n_jobs=n_jobs)(
            delayed(_select)(engine, groups, x, n_surrogates, seed, max_z) for x in variables)
        return _score(engine, names, selected, task)


def logistic_sensitivity(X, y, groups, result: HiFiResult, names=None, c: float = C_LOGISTIC,
                         baseline: str = "oof") -> HiFiResult:
    """Sensibilità: U, R, S con la logistica (log-loss) sugli z_min e z_max di ``result`` (``task="lpm"``).

    La ricerca di z non è ripetuta; stessi fold di ``result``. ``X``, ``y``, ``groups`` e ``names``
    devono essere quelli usati per ``result``. Vedi la scelta 2 nella docstring del modulo.
    """
    if result.task != "lpm":
        raise ValueError(f"la sensibilità logistica parte da un risultato lpm, non {result.task!r}")
    X, y, groups, names, folds = _prepare(X, y, groups, "classification", names, result.n_folds, baseline)[:5]
    index = {name: j for j, name in enumerate(names)}
    missing = set(result.table.index) - set(index)
    if missing:
        raise ValueError(f"variabili del risultato assenti da X: {sorted(missing)}")
    if len(result.U) != len(y):
        raise ValueError("il risultato lpm ha un numero di righe diverso da X")
    selected = [(index[v], [index[k] for k in t.z_min], [index[k] for k in t.z_max])
                for v, t in result.table.iterrows()]
    with threadpool_limits(limits=1):
        return _score(_Classification(X, y, folds, baseline, c), names, selected, "classification")
