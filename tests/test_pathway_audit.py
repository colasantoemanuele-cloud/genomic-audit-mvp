"""Modulo C (esplorativo): dati sintetici con un'interazione inserita di proposito.

- XOR fra GENE_A e GENE_B: la logistica non può separare le classi, LightGBM sì; la porta deve
  aprirsi, i due geni devono essere i più importanti e la loro coppia la prima per interazione SHAP;
  aggiungere alla logistica il prodotto delle coppie deve chiudere gran parte del divario.
- effetto additivo: nessun vantaggio del modello non lineare, la porta deve restare chiusa.
- meno di 8 pazienti: il modulo non viene eseguito e lo dice.
"""

import numpy as np
import pytest

pytest.importorskip("lightgbm")
pytest.importorskip("shap")

from core.gene_sets import BUNDLED, BUNDLED_DIR, load_gene_sets, read_gmt  # noqa: E402
from core.pathway_audit import enrichment, run_pathway_audit  # noqa: E402
from core.synthetic import make_interaction_dataset  # noqa: E402

SETS = {"test": {"SET_AB": frozenset({"GENE_A", "GENE_B", "gene_50", "gene_51", "gene_52"}),
                 "SET_ALTRO": frozenset({f"gene_{i}" for i in range(100, 110)})}}


@pytest.fixture(scope="module")
def xor_result():
    a = make_interaction_dataset(n_patients=9, cells_per_patient=120, n_genes=120, mode="xor", seed=1)
    # min_cells_per_patient=0: questi test controllano la meccanica su dati piccoli; il minimo di cellule
    # per paziente ha i suoi test (test_patients_below_min_cells_*) e la sua calibrazione (METODI §8.1)
    return run_pathway_audit(a, "label", "patient_id", gene_sets=SETS, n_hvg=120, n_jobs=2, seed=0,
                             min_cells_per_patient=0,
                             n_interaction_genes=10, n_shap_cells=300)


def test_xor_gate_opens(xor_result):
    g = xor_result.gate
    assert xor_result.executed and g.is_open
    assert np.mean(g.lr_scores) < 0.6 and np.mean(g.nl_scores) > 0.7
    assert g.delta >= 0.03 and g.n_better > g.n_worse


def test_xor_genes_and_pair(xor_result):
    ex = xor_result.explain
    assert not ex.forced
    assert set(ex.importance.index[:2]) == {"GENE_A", "GENE_B"}
    assert {"GENE_A", "GENE_B"} <= set(ex.stable_genes["gene"])
    top = ex.interactions.pairs.iloc[0]
    assert {top.gene_a, top.gene_b} == {"GENE_A", "GENE_B"}
    assert ex.interactions.n_cells <= 300 and len(ex.interactions.genes) == 10 and ex.interactions.seconds >= 0


def test_xor_interaction_term_closes_gap(xor_result):
    c = xor_result.explain.closure
    assert c["closure"] is not None and c["closure"] > 0.5


def test_xor_enrichment_finds_planted_set(xor_result):
    enr = xor_result.explain.enrichment
    row = enr[enr.gene_set == "SET_AB"].iloc[0]
    assert row.k >= 2 and row.p < enr[enr.gene_set == "SET_ALTRO"].iloc[0].p


def test_additive_gate_stays_closed():
    """Effetto forte su un solo gene: entrambi i modelli vicini a 1, nessun vantaggio non lineare.
    Con un effetto additivo debole (effect=2) LightGBM può superare la logistica di circa 0,03 anche
    senza interazioni (soglie non lineari su un gene): la porta misura un vantaggio non lineare, non
    un'interazione; lo distingue il controllo con i prodotti delle coppie (METODI, Modulo C)."""
    a = make_interaction_dataset(n_patients=8, cells_per_patient=100, n_genes=100, mode="additive",
                                 effect=4.0, seed=2)
    r = run_pathway_audit(a, "label", "patient_id", gene_sets=SETS, n_hvg=100, n_jobs=2, min_cells_per_patient=0)
    assert r.executed and not r.gate.is_open and r.explain is None
    assert "Porta chiusa" in r.narrative


def test_too_few_patients_not_executed():
    a = make_interaction_dataset(n_patients=5, cells_per_patient=40, n_genes=50, seed=3)
    r = run_pathway_audit(a, "label", "patient_id", gene_sets=SETS, n_hvg=50)
    assert not r.executed and r.gate is None and "almeno 8 pazienti" in r.reason


def test_enrichment_hypergeometric_and_bh():
    universe = [f"g{i}" for i in range(100)]
    sets = {"c": {"S1": frozenset(universe[:10]), "S2": frozenset(universe[50:60]), "S3": frozenset(universe[:3])}}
    e = enrichment(universe[:5], universe, sets, min_size=5)
    assert list(e.gene_set) == ["S1", "S2"]  # S3 sotto la dimensione minima
    s1 = e.set_index("gene_set").loc["S1"]
    from scipy.stats import hypergeom
    assert s1.k == 5 and np.isclose(s1.p, hypergeom.sf(4, 100, 10, 5))
    assert np.isclose(s1.q, min(1.0, s1.p * 2))


def test_bundled_gene_sets_load():
    gs = load_gene_sets()
    assert set(gs) == set(BUNDLED)
    assert len(gs["Hallmark"]) == 50 and "GZMB" in gs["Hallmark"]["HALLMARK_ALLOGRAFT_REJECTION"]
    assert len(read_gmt(BUNDLED_DIR / BUNDLED["Reactome"])) > 1000


def test_counts_required():
    a = make_interaction_dataset(n_patients=8, cells_per_patient=20, n_genes=30)
    a.X = a.X * 0.5
    with pytest.raises(ValueError, match="conteggi"):
        run_pathway_audit(a, "label", "patient_id", gene_sets=SETS)


def test_summary_never_green_and_report(xor_result, tmp_path):
    from core.report import render_markdown_report, save_report
    from core.verdict import GIALLO, GRIGIO, VERDE, pathway_summary
    s = pathway_summary(xor_result)
    assert [c.state for c in s.checks] == [GIALLO, GIALLO]
    a = make_interaction_dataset(n_patients=5, cells_per_patient=30, n_genes=40, seed=4)
    r = run_pathway_audit(a, "label", "patient_id", gene_sets=SETS, n_hvg=40)
    assert [c.state for c in pathway_summary(r).checks] == [GRIGIO]
    assert VERDE not in {c.state for c in s.checks}
    html = save_report(tmp_path / "r.html", pathway_result=xor_result).read_text()
    assert "Modulo C" in html and "esplorativo" in html and "GENE_A" in html
    assert "Modulo C" in render_markdown_report(pathway_result=xor_result)


def test_logistic_runs_with_one_blas_thread(monkeypatch):
    # stesso vincolo del Modulo A (tests/test_leakage_engine.py): la logistica della porta gira con
    # BLAS_THREADS thread anche se l'ambiente ne concede di più
    import scipy.sparse as sp
    from sklearn.model_selection import LeaveOneGroupOut
    from threadpoolctl import threadpool_info, threadpool_limits

    import core.pathway_audit as pa
    if not any(d["user_api"] == "blas" for d in threadpool_info()):
        pytest.skip("nessuna libreria BLAS visibile a threadpoolctl")
    seen = []
    orig = pa._reference_model

    def spy(seed):
        est = orig(seed)
        fit = est.fit

        def f(*a, **k):
            seen.extend(d["num_threads"] for d in threadpool_info() if d["user_api"] == "blas")
            return fit(*a, **k)

        est.fit = f
        return est

    monkeypatch.setattr(pa, "_reference_model", spy)
    a = make_interaction_dataset(n_patients=4, cells_per_patient=40, n_genes=60, mode="xor", seed=3)
    y = a.obs["label"].astype(str).values
    g = a.obs["patient_id"].astype(str).values
    X = sp.csr_matrix(a.X)
    folds = list(LeaveOneGroupOut().split(X, y, g))[:2]
    with threadpool_limits(limits=4, user_api="blas"):
        pa._logo_scores(lambda: pa._lr_pipe(0, 60), X, y, g, folds, np.unique(y), 10_000, 0, None, "lr")
    assert seen and set(seen) == {1}


def _uneven(n_small: int, small: int = 30):
    """9 pazienti da 60 cellule; ai primi ``n_small`` restano ``small`` cellule."""
    a = make_interaction_dataset(n_patients=9, cells_per_patient=60, n_genes=40, mode="xor", seed=5)
    pid = a.obs["patient_id"].astype(str).values
    keep = np.ones(len(pid), bool)
    for p in sorted(set(pid))[:n_small]:
        idx = np.flatnonzero(pid == p)
        keep[idx[small:]] = False
    return a[keep].copy(), sorted(set(pid))[:n_small]


def test_patients_below_min_cells_are_excluded_and_module_does_not_start():
    # 9 pazienti, 2 sotto il minimo: ne restano 7 < 8, il modulo non parte e dice perché
    a, small = _uneven(2)
    r = run_pathway_audit(a, "label", "patient_id", gene_sets=SETS, n_hvg=40, min_cells_per_patient=50)
    assert not r.executed and r.gate is None
    assert r.settings["excluded_patients"] == {p: 30 for p in small}
    assert r.n_patients == 7
    assert "almeno 50 cellule" in r.reason and all(p in r.reason for p in small)


def test_patients_below_min_cells_are_declared_when_module_runs():
    a, small = _uneven(1)
    r = run_pathway_audit(a, "label", "patient_id", gene_sets=SETS, n_hvg=40, n_jobs=2,
                          min_cells_per_patient=50)
    assert r.executed and r.n_patients == 8
    assert len(r.gate.patients) == 8 and small[0] not in r.gate.patients
    assert r.narrative.startswith("Escluso 1 paziente con meno di 50 cellule")


def test_default_min_cells_comes_from_calibration():
    from core.pathway_audit import MIN_CELLS_PER_PATIENT
    a = make_interaction_dataset(n_patients=8, cells_per_patient=MIN_CELLS_PER_PATIENT - 1, n_genes=30, seed=6)
    r = run_pathway_audit(a, "label", "patient_id", gene_sets=SETS, n_hvg=30)
    assert not r.executed and r.settings["min_cells_per_patient"] == MIN_CELLS_PER_PATIENT
    assert len(r.settings["excluded_patients"]) == 8
