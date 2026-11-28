"""Messaggi in inglese (--lang en / GENOMIC_AUDIT_LANG=en): cambiano solo le stringhe, mai i numeri."""

from __future__ import annotations

import pytest

from core.i18n import language, set_language, tr
from core.synthetic import make_gse278694_like_sheet, make_leakage_dataset, make_tcr_validation_dataset


@pytest.fixture
def english():
    before = language()
    set_language("en")
    yield
    set_language(before)


def _leakage():
    from core.leakage_audit import run_leakage_audit
    return run_leakage_audit(make_leakage_dataset(seed=0), "label", "patient_id", benchmark=False, n_jobs=1)


def test_tr_and_unknown_language():
    assert tr("ciao", "hello") == ("hello" if language() == "en" else "ciao")
    with pytest.raises(ValueError):
        set_language("fr")


def test_module_a_numbers_do_not_depend_on_language(english):
    en = _leakage()
    set_language("it")
    it = _leakage()
    assert en.grouped.fold_scores == it.grouped.fold_scores
    assert en.random.fold_scores == it.random.fold_scores
    assert en.narrative.startswith("Per-patient split")
    assert it.narrative.startswith("Split per paziente")


def test_design_and_module_b_in_english(english):
    from core.design_audit import run_design_audit
    from core.tcr_validation import run_tcr_validation
    d = run_design_audit(make_gse278694_like_sheet(), patient_col="patient", tissue_col="tissue",
                         technical_cols={"protocol": "protocol", "library": "library"},
                         comparisons=[("tissue", "Tumor", "Adjacent_normal"), ("protocol", "scRNA", "snRNA")])
    assert d.narrative.startswith("Design audit on")
    assert "not estimable" in d.comparisons[1].sentence
    assert d.comparisons[1].classification == "non stimabile"  # codice interno, non tradotto
    adata, contigs = make_tcr_validation_dataset(seed=0)
    r = run_tcr_validation(adata, contigs, patient_col="patient_id", compartment_col="tissue",
                           celltype_col="celltype", barcode_col="barcode",
                           marker_map={"CD4T": ["CD4"], "CD8T": ["CD8A", "CD8B"]}, reference_compartment="PBMC")
    assert r.narrative.startswith("Cells of the same T-cell clone")
    assert "95% CI" in r.narrative and "IC95%" not in r.narrative


def test_report_and_summary_in_english(english, tmp_path):
    from core.report import render_markdown_report, save_report
    from core.verdict import leakage_summary
    r = _leakage()
    s = leakage_summary(r)
    assert s.title == "Module A" and s.section == "Modulo A"
    assert s.checks[0].name == "Per-patient split evaluation"
    html = save_report(tmp_path / "r.html", leakage_result=r, dataset_name="x").read_text()
    assert '<html lang="en">' in html and "Summary of checks" in html and "Declared limitations" in html
    md = render_markdown_report(leakage_result=r, dataset_name="x")
    assert "## Module A — Patient-level leakage" in md


def test_cli_lang_option(tmp_path, capsys):
    import cli
    before = language()
    try:
        with pytest.raises(SystemExit):
            cli.main(["--lang", "en", "leakage", "--h5ad", str(tmp_path / "missing.h5ad"), "--target-col", "a",
                      "--patient-col", "b"])
        assert language() == "en"
    finally:
        set_language(before)
