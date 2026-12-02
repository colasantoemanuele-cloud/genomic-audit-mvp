"""Hi-Fi su dati simulati con struttura nota (n = 5.000, gruppi fittizi): regressione, lpm e logistica.

Soglie fissate PRIMA di eseguire i test. Regressione e lpm: frazione della varianza di y (per lpm
y è binarizzato a 0). Logistica: nat di log-loss; il predittore costante vale circa ln 2 = 0.693.
"""

from functools import cache

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm
from sklearn.linear_model import LinearRegression, LogisticRegression

from core.hifi import (
    MIN_WITHIN_SHARE,
    _Classification,
    _Regression,
    _within_group_permutations,
    hifi,
    logistic_sensitivity,
    make_folds,
    within_share,
)

N = 5000
NOISE = 0.5                                             # deviazione standard di ogni rumore
HIGH = {"regression": 0.20, "lpm": 0.20, "classification": 0.10}     # "alta": almeno
LOW = {"regression": 0.10, "lpm": 0.10, "classification": 0.03}      # "bassa": al massimo, in valore assoluto
ZERO = {"regression": 0.005, "lpm": 0.005, "classification": 0.005}   # "≈ 0": al massimo, in valore assoluto
NULL_REPS, NULL_SD = 20, 4.0  # nullo: entro 4 deviazioni standard di 20 surrogati dell'intera procedura
ANALYTIC_TOL = 0.05           # scarto ammesso dai valori di popolazione (regressione, n = 5.000)
TOL = 1e-8
TASKS = ["regression", "lpm", "classification"]
N_NULL, N_NULL_PATIENTS = 50, 8  # 50 variabili nulle, y con effetto paziente
CALIB_SEEDS, CALIB_BAND = 20, (0.02, 0.08)  # quota media di z_max non vuoti, test al 5% per variabile
NULL_S = 0.005                   # S massima, in valore assoluto


def make_data(scenario, task, seed=0):
    rng = np.random.default_rng([seed, {"synergy": 1, "weak_synergy": 2, "redundancy": 3, "unique": 4}[scenario]])
    g = lambda: rng.normal(size=N)  # noqa: E731
    if scenario in ("synergy", "weak_synergy"):
        # weak_synergy è un'aggiunta: b più largo, così x1 da sola predice poco y
        a, b = g(), (1.0 if scenario == "synergy" else 4.0) * g()
        X, y = {"x1": a + b, "x2": b}, a + NOISE * g()
    else:
        s = g()
        X, y = {"x3": s + NOISE * g(), "x4": s + NOISE * g()}, s + NOISE * g()
        if scenario == "unique":
            X["x5"] = g()
            y = y + X["x5"]
    X["x6"] = g()  # nullo, in ogni scenario
    X = pd.DataFrame(X)
    if task != "regression":
        y = (y > 0).astype(int)
    return X, y, np.arange(N) % 20  # 20 gruppi fittizi


@cache
def run(scenario, task):
    r = hifi(*make_data(scenario, task), task=task)
    print(f"\n{scenario} / {task}\n{r.table.round(4).to_string()}")
    return r


@pytest.mark.parametrize("task", TASKS)
def test_synergy_high(task):
    t = run("synergy", task).table
    assert (t.loc[["x1", "x2"], "S"] >= HIGH[task]).all()


@pytest.mark.parametrize("task", TASKS)
def test_synergy_x2_has_only_synergy(task):
    t = run("synergy", task).table
    assert abs(t.loc["x2", "U"]) <= LOW[task] and abs(t.loc["x2", "R"]) <= LOW[task]


@pytest.mark.parametrize("task", TASKS)
def test_synergy_x1_redundancy_low(task):
    assert abs(run("synergy", task).table.loc["x1", "R"]) <= LOW[task]


def x1_unique_population(task):
    """Valore di popolazione di U = L_∅ per x1 = a + b, y = a + rumore (corr² = 1 / (2 var(y)) = 0.4)."""
    r2 = 1 / (2 * (1 + NOISE ** 2))
    if task == "regression":
        return r2
    if task == "lpm":
        return r2 * 2 / np.pi  # corr²(1[y > 0], x1) = corr²(y, x1) · 2/π
    # logistica: riduzione di log-loss del posteriore esatto (probit), che la logistica approssima
    u = np.linspace(-8, 8, 20001)
    p = np.clip(norm.cdf(u * np.sqrt(r2 / (1 - r2))), 1e-15, 1 - 1e-15)
    h = -(p * np.log(p) + (1 - p) * np.log(1 - p))
    return np.log(2) - (h * norm.pdf(u)).sum() * (u[1] - u[0])


@pytest.mark.parametrize("task", TASKS)
def test_synergy_x1_unique_matches_population(task):
    """x1 predice y anche da sola: U è il valore analitico (0.4 in regressione), non bassa."""
    assert run("synergy", task).table.loc["x1", "U"] == pytest.approx(x1_unique_population(task), abs=ANALYTIC_TOL)


def test_synergy_matches_population_values():
    # var(y) = 1 + NOISE²; con x1 e x2 insieme resta solo il rumore
    t, vy = run("synergy", "regression").table, 1 + NOISE ** 2
    for v in ("x1", "x2"):
        assert t.loc[v, "S"] == pytest.approx(1 / vy - 1 / (2 * vy), abs=ANALYTIC_TOL)


@pytest.mark.parametrize("task", TASKS)
def test_weak_synergy_matches_the_requested_pattern(task):
    """Variante aggiunta: con b più largo, x1 da sola predice poco e U e R sono basse per entrambe."""
    t = run("weak_synergy", task).table.loc[["x1", "x2"]]
    assert (t["S"] >= HIGH[task]).all()
    assert (t[["U", "R"]].abs() <= LOW[task]).all().all()


@pytest.mark.parametrize("task", TASKS)
def test_redundancy_high(task):
    t = run("redundancy", task).table.loc[["x3", "x4"]]
    assert (t["R"] >= HIGH[task]).all()
    assert (t["R"] > t["U"]).all() and (t["R"] > t["S"]).all()


@pytest.mark.parametrize("task", TASKS)
def test_unique_high(task):
    assert run("unique", task).table.loc["x5", "U"] >= HIGH[task]


def test_lpm_independent_variable_has_no_synergy():
    """x5 è indipendente dagli altri predittori: con l'errore quadratico S deve essere ≈ 0."""
    assert run("unique", "lpm").table.loc["x5", "S"] <= ZERO["lpm"]


@cache
def run_all_null(task):
    rng = np.random.default_rng(7)
    g = np.arange(N) % N_NULL_PATIENTS
    X = pd.DataFrame(rng.normal(size=(N, N_NULL)), columns=[f"n{j}" for j in range(N_NULL)])
    y = rng.normal(size=N_NULL_PATIENTS)[g] + rng.normal(size=N)
    if task == "lpm":
        y = (y > 0).astype(int)
    t = hifi(X, y, g, task).table
    print(f"\n50 nulle / {task}: max |S| {t['S'].abs().max():.5f}, z_max non vuoti "
          f"{(t['z_max'].map(len) > 0).sum()}, z_min non vuoti {(t['z_min'].map(len) > 0).sum()}")
    return t


@pytest.mark.parametrize("task", ["regression", "lpm"])
def test_all_null_with_patient_effect_s_near_zero(task):
    assert (run_all_null(task)["S"].abs() <= NULL_S).all()


@pytest.mark.slow
@pytest.mark.parametrize("task", ["regression", "lpm"])
def test_stopping_rule_rate_over_seeds(task):
    """Quota media di z_max non vuoti sotto il nullo, su semi diversi da quelli usati per la diagnosi (1000-1039).

    Sostituisce l'attesa di z_max vuoto per tutte, non raggiungibile con un test al 5% per variabile.
    Scritto dopo aver visto quei 40 semi (5.7% e 6.6%); banda [2%, 8%] come le altre calibrazioni."""
    rates = []
    for seed in range(5000, 5000 + CALIB_SEEDS):
        rng = np.random.default_rng([seed, 7])
        g = np.arange(N) % N_NULL_PATIENTS
        X = rng.normal(size=(N, N_NULL))
        y = rng.normal(size=N_NULL_PATIENTS)[g] + rng.normal(size=N)
        t = hifi(X, (y > 0).astype(int) if task == "lpm" else y, g, task).table
        rates.append((t["z_max"].map(len) > 0).mean())
    print(f"\ncalibrazione / {task}: media {np.mean(rates):.4f} sd {np.std(rates, ddof=1):.4f}")
    assert CALIB_BAND[0] <= np.mean(rates) <= CALIB_BAND[1]


@pytest.mark.parametrize("z", [[], [1], [1, 2]])
@pytest.mark.parametrize("engine_class", [_Regression, _Classification])
def test_surrogates_match_explicit_permutation(engine_class, z):
    """I surrogati coincidono con il modello ricalcolato sulla candidata permutata, riga per riga."""
    rng = np.random.default_rng(5)
    g = np.arange(400) % 8
    X = rng.normal(size=(400, 5))
    X[:, 4] += X[:, 0]
    y = X[:, 0] + X[:, 1] + rng.normal(size=400) + rng.normal(size=8)[g]
    y = (y - y.mean()) / y.std() if engine_class is _Regression else (y > 0).astype(float)
    engine = engine_class(X, y, make_folds(g), "oof", 1.0)
    perms = _within_group_permutations(g, 3, rng)
    assert all((g[p] == g).all() and (np.sort(p) == np.arange(400)).all() for p in perms)
    got = engine.surrogate_loco(0, z, [3, 4], perms)
    for s, p in enumerate(perms):
        for k, c in enumerate([3, 4]):
            E = engine_class(np.column_stack([X, X[p, c]]), y, engine.folds, "oof", 1.0)
            assert got[s, k] == pytest.approx(E.rows([*z, 5]).mean() - E.rows([0, *z, 5]).mean(), abs=1e-7)


@pytest.mark.parametrize("task", TASKS)
@pytest.mark.parametrize("scenario", ["synergy", "redundancy", "unique"])
def test_parallel_equals_serial(scenario, task):
    serial, par = run(scenario, task), hifi(*make_data(scenario, task), task=task, n_jobs=2)
    z = ["z_min", "z_max"]
    assert par.table[z].equals(serial.table[z])
    assert np.allclose(par.table.drop(columns=z).astype(float), serial.table.drop(columns=z).astype(float), rtol=0, atol=1e-12)
    for a, b in ((par.U, serial.U), (par.R, serial.R), (par.S, serial.S)):
        pd.testing.assert_frame_equal(a, b, rtol=0, atol=1e-12)


def test_logistic_sensitivity_on_synergy():
    """Logistica sugli z trovati da lpm: stessi z e stesso quadro della ricerca logistica completa."""
    X, y, g = make_data("synergy", "lpm")
    lpm, full = run("synergy", "lpm"), run("synergy", "classification").table
    r = logistic_sensitivity(X, y, g, lpm)
    t = r.table
    print(f"\nsensibilità logistica / synergy\n{t.round(4).to_string()}")
    assert r.task == "classification"
    assert t[["z_min", "z_max"]].equals(lpm.table[["z_min", "z_max"]])
    k = "classification"
    assert (t.loc[["x1", "x2"], "S"] >= HIGH[k]).all()
    assert t.loc["x1", "U"] == pytest.approx(x1_unique_population(k), abs=ANALYTIC_TOL)
    assert abs(t.loc["x2", "U"]) <= LOW[k] and (t.loc[["x1", "x2"], "R"].abs() <= LOW[k]).all()
    assert (t.loc["x6", ["U", "R", "S"]].astype(float).abs() <= ZERO[k]).all()
    # dove gli z coincidono con quelli della ricerca logistica, i punteggi sono identici
    same = [v for v in t.index if all(sorted(t.loc[v, c]) == sorted(full.loc[v, c]) for c in ("z_min", "z_max"))]
    assert same
    cols = ["U", "R", "S"]
    assert np.allclose(t.loc[same, cols].astype(float), full.loc[same, cols].astype(float), rtol=0, atol=TOL)
    assert np.allclose(t["U"] + t["R"] + t["S"], t["L_zmax"], rtol=0, atol=TOL)
    for name, m in (("U", r.U), ("R", r.R), ("S", r.S)):
        assert np.allclose(m.mean(), t[name], rtol=0, atol=TOL)
    with pytest.raises(ValueError, match="lpm"):
        logistic_sensitivity(X, y, g, run("synergy", "regression"))


def test_auto_task_and_oof_default():
    X, y, g = make_data("redundancy", "lpm")
    r = hifi(X, y, g)
    assert r.task == "lpm"
    pd.testing.assert_frame_equal(r.table, run("redundancy", "lpm").table)
    assert hifi(*make_data("redundancy", "regression")).task == "regression"
    pd.testing.assert_frame_equal(hifi(X, y, g, baseline="oof").table, r.table)


@pytest.mark.parametrize("task", TASKS)
@pytest.mark.parametrize("scenario", ["synergy", "redundancy", "unique"])
def test_null_near_zero(scenario, task):
    assert (run(scenario, task).table.loc["x6", ["U", "R", "S"]].astype(float).abs() <= ZERO[task]).all()


@pytest.mark.slow
@pytest.mark.parametrize("task", TASKS)
def test_null_inside_surrogates(task):
    """x6 permutata e procedura intera ripetuta: l'osservato sta fra i surrogati."""
    X, y, g = make_data("redundancy", task)
    cols = ["U", "R", "S"]
    obs = run("redundancy", task).table.loc["x6", cols].astype(float)
    j, rng, null = X.columns.get_loc("x6"), np.random.default_rng(99), []
    for _ in range(NULL_REPS):
        Xp = X.assign(x6=rng.permutation(X["x6"].to_numpy()))
        null.append(hifi(Xp, y, g, task, variables=[j]).table.loc["x6", cols].astype(float))
    null = pd.DataFrame(null)
    print(f"\nnullo / {task}: osservato {obs.round(6).to_dict()}; surrogati media "
          f"{null.mean().round(6).to_dict()} sd {null.std().round(6).to_dict()}")
    assert ((obs - null.mean()).abs() <= NULL_SD * null.std()).all()


@pytest.mark.parametrize("task", TASKS)
@pytest.mark.parametrize("scenario", ["synergy", "redundancy", "unique"])
def test_identities(scenario, task):
    r = run(scenario, task)
    t = r.table
    assert np.allclose(t["U"] + t["R"] + t["S"], t["L_zmax"], rtol=0, atol=TOL)
    for name, m in (("U", r.U), ("R", r.R), ("S", r.S)):
        assert m.shape == (N, len(t)) and list(m.columns) == list(t.index)
        assert np.allclose(m.mean(), t[name], rtol=0, atol=TOL)


@pytest.mark.parametrize("task", TASKS)
def test_scores_match_independent_refit(task):
    """U, L_∅ e L_zmax ricalcolati con scikit-learn, fold per fold, senza il codice del modulo."""
    X, y, g = make_data("redundancy", task)
    t = run("redundancy", task).table
    Xz = (X - X.mean()) / X.std(ddof=0)
    yz = (y - np.mean(y)) / np.std(y) if task != "classification" else y

    def err(cols):
        e = np.empty(N)
        for tr, te in make_folds(g):
            A, B = Xz.iloc[tr][cols].to_numpy(), Xz.iloc[te][cols].to_numpy()
            if not cols:
                m = yz[tr].mean()
                e[te] = (yz[te] - m) ** 2 if task != "classification" else -(y[te] * np.log(m) + (1 - y[te]) * np.log(1 - m))
            elif task != "classification":
                e[te] = (yz[te] - LinearRegression().fit(A, yz[tr]).predict(B)) ** 2
            else:
                p = LogisticRegression(C=1.0, tol=1e-10, max_iter=1000).fit(A, y[tr]).predict_proba(B)[:, 1]
                e[te] = -(y[te] * np.log(p) + (1 - y[te]) * np.log(1 - p))
        return e.mean()

    for v in t.index:
        for col, z in (("U", t.loc[v, "z_min"]), ("L_empty", []), ("L_zmax", t.loc[v, "z_max"])):
            assert t.loc[v, col] == pytest.approx(err(list(z)) - err([*z, v]), abs=1e-5)


def test_groups_never_shared_and_result_reproducible():
    X, y, g = make_data("redundancy", "regression")
    for tr, te in make_folds(g):
        assert not set(g[tr]) & set(g[te])
    a, b = hifi(X, y, g, "regression", seed=3), hifi(X, y, g, "regression", seed=3)
    pd.testing.assert_frame_equal(a.table, b.table)


def test_variables_constant_within_patient_are_rejected():
    """30 pazienti, m costante entro paziente: errore che elenca m (e la quasi costante) e non le altre."""
    rng = np.random.default_rng(3)
    n, g = 6000, np.arange(6000) % 30
    m = rng.normal(size=30)[g]
    X = pd.DataFrame({"x": m + 0.5 * rng.normal(size=n), "m": m, "nulla": rng.normal(size=n)})
    y = m + 0.5 * rng.normal(size=n)
    for task, target in (("regression", y), ("lpm", (y > 0).astype(int)), ("classification", (y > 0).astype(int))):
        with pytest.raises(ValueError, match=r"entro paziente, da escludere da X: m \(0\.00%\);"):
            hifi(X, target, g, task)
    with pytest.raises(ValueError, match=r"da escludere da X: m \(0\.00%\), q \("):
        hifi(X.assign(q=m + 0.05 * rng.normal(size=n)), y, g, "regression")  # quota entro paziente circa 0.3%
    share = within_share(X, g)
    assert share[1] < 1e-12 < MIN_WITHIN_SHARE < share[0] < share[2]
    assert list(hifi(X.drop(columns="m"), y, g, "regression", n_surrogates=20).table.index) == ["x", "nulla"]


def test_input_errors():
    X, y, g = make_data("redundancy", "regression")
    with pytest.raises(ValueError, match="task"):
        hifi(X, y, g, "altro")
    with pytest.raises(ValueError, match="costanti"):
        hifi(X.assign(x6=1.0), y, g, "regression")
    with pytest.raises(ValueError, match="due classi"):
        hifi(X, np.arange(N) % 3, g, "classification")
    with pytest.raises(ValueError, match="una sola riga"):
        hifi(X, y, np.arange(N), "regression")
    with pytest.raises(ValueError, match="due gruppi"):
        hifi(X, y, np.zeros(N), "regression")
