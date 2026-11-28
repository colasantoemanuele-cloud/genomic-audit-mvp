"""Modulo B: clone già definito in adata.obs (--clone-col) ed export dell'elenco dei cloni.

Con un clone in obs uguale alla CDR3 TRB dei file VDJ (la definizione dello strumento, che scirpy
riproduce con receptor_arms="VDJ", dual_ir="primary_only") ogni numero deve coincidere con quello
calcolato dai file VDJ. L'elenco dei cloni esportato deve riprodurre il tasso per clone.
"""

import numpy as np
import pandas as pd
import pytest

from cli import main as cli_main
from core.synthetic import make_tcr_validation_dataset
from core.tcr_validation import build_clonotypes, export_clone_units, run_tcr_validation

MM = {"CD4T": ["CD4"], "CD8T": ["CD8A", "CD8B"]}
KW = dict(patient_col="patient_id", compartment_col="tissue", celltype_col="celltype",
          marker_map=MM, reference_compartment="PBMC")


@pytest.fixture(scope="module")
def data():
    adata, contigs = make_tcr_validation_dataset(seed=0)
    clones = build_clonotypes(contigs)
    key = clones.set_index(["patient", "compartment", "barcode"])["clone_id"]
    idx = pd.MultiIndex.from_arrays([adata.obs["patient_id"].astype(str), adata.obs["tissue"].astype(str),
                                     adata.obs["barcode"].astype(str)])
    adata.obs["clone_trb"] = key.reindex(idx).values
    return adata, contigs


def test_clone_col_equals_vdj(data):
    adata, contigs = data
    a = run_tcr_validation(adata, contigs, barcode_col="barcode", **KW)
    b = run_tcr_validation(adata, None, barcode_col=None, clone_col="clone_trb", **KW)
    assert b.barcode_match is None and b.clone_source == "obs:clone_trb"
    assert a.n_cells_with_tcr == b.n_cells_with_tcr
    assert np.isclose(a.discordance.mean_excess, b.discordance.mean_excess)
    for conv in ("cell", "clone"):
        for comp, ci in a.conventions[conv].by_compartment.items():
            cj = b.conventions[conv].by_compartment[comp]
            assert (ci.n_obs, ci.n_groups) == (cj.n_obs, cj.n_groups)
            assert np.isclose(ci.mean, cj.mean) and np.allclose([ci.ci_low, ci.ci_high], [cj.ci_low, cj.ci_high],
                                                                  equal_nan=True)
    pd.testing.assert_frame_equal(a.cell_flags, b.cell_flags)


def test_clone_col_and_vdj_are_exclusive(data):
    adata, contigs = data
    with pytest.raises(ValueError, match="non entrambi"):
        run_tcr_validation(adata, contigs, barcode_col="barcode", clone_col="clone_trb", **KW)
    with pytest.raises(ValueError, match="oppure clone_col"):
        run_tcr_validation(adata, None, barcode_col=None, **KW)


def test_export_clone_units_reproduces_rate(data, tmp_path):
    adata, contigs = data
    r = run_tcr_validation(adata, contigs, barcode_col="barcode", **KW)
    path = export_clone_units(r, tmp_path / "studio")
    u = pd.read_csv(path)
    assert {"patient", "clone", "compartment", "error", "tie", "reference_identity", "majority_label",
            "n_cells"} <= set(u.columns)
    for comp, ci in r.conventions["clone"].by_compartment.items():
        sub = u[(u.compartment == comp) & u.error.notna()]
        assert len(sub) == ci.n_obs and np.isclose(sub.error.mean(), ci.mean)
    assert (u.loc[u.tie, "majority_label"] == "pareggio").all()
    assert (u.n_cells >= 3).all()


def test_cli_clone_col(data, tmp_path):
    adata, _ = data
    h5 = tmp_path / "d.h5ad"
    adata.write_h5ad(h5)
    mm = tmp_path / "m.json"
    mm.write_text('{"CD4T": ["CD4"], "CD8T": ["CD8A", "CD8B"]}')
    cli_main(["tcr", "--h5ad", str(h5), "--clone-col", "clone_trb", "--patient-col", "patient_id",
              "--compartment-col", "tissue", "--celltype-col", "celltype", "--marker-map", str(mm),
              "--reference-compartment", "PBMC", "--export-flags", "--out", str(tmp_path / "r.html")])
    assert (tmp_path / "d_audit_clones.csv").exists() and (tmp_path / "r.html").exists()
    with pytest.raises(SystemExit):
        cli_main(["tcr", "--h5ad", str(h5), "--clone-col", "clone_trb", "--barcode-col", "barcode",
                  "--patient-col", "patient_id", "--compartment-col", "tissue", "--celltype-col", "celltype",
                  "--out", str(tmp_path / "r2.html")])
