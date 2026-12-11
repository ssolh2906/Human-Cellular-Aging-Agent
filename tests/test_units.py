#ST
"""Pure functions on tiny made-up tables: statistics, candidate flags, figure helpers, stage order. No data."""

import sys

import numpy as np
import pandas as pd
import pytest

from conftest import import_src

pytestmark = pytest.mark.unit


# ---------- report figures

def test_age_cut_uses_bubbletree_cut():
    import_src("08_report")
    import figures as rf
    donors = pd.DataFrame({"age": [30, 44, 53, 60], "age_group": ["young", "young", "old", "old"]})
    assert rf._age_cut(donors) == (48.5, "young ≤ 44 | old ≥ 53")          # no cut given: halfway
    assert rf._age_cut(donors.assign(age_cut=45))[0] == 45                   # the stage's cut
    assert rf._age_cut(donors.assign(age_cut=60))[0] == 48.5                 # cut inside a group: ignored
    assert rf._age_cut(donors.drop(columns="age_group")) is None


def test_load_donors_tissue_and_healthy(tmp_path):
    import_src("08_report")
    import figures as rf
    meta = tmp_path / "metadata.json"
    meta.write_text('[{"sample_id": "1", "tissue": "heart", "age": 40, "sex": "m", "disease_status": "normal"},'
                    ' {"sample_id": "2", "tissue": "brain", "age": 60, "sex": "f", "disease_status": "healthy"},'
                    ' {"sample_id": "3", "tissue": "brain", "age": 35, "sex": "f", "disease_status": "multiple sclerosis"}]')
    assert len(rf.load_donors(meta)) == 3                                     # default: every tissue
    brain = rf.load_donors(meta, tissue="brain")
    assert list(brain["healthy"]) == [False, True]                            # brain's word for healthy
    assert set(rf.load_donors(meta, tissue=["heart", "brain"])["tissue"]) == {"heart", "brain"}


def test_multi_tissue_names_match_between_hub_table_and_runners():
    """The runners name a prefixed tag "<tissue> <label>"; figures must build the same name from a tissue column."""
    import_src("06_perturbation")
    import_src("08_report")
    import figures as rf
    from hub_tfs import select_hubs
    hubs = pd.DataFrame({"TF": ["ERG", "SOX17", "OLIG2"], "tissue": ["heart", "heart", "brain"],
                         "cell_types": ["endothelial cells"] * 3})
    name, rows = select_hubs(hubs, "heart_endothelial_cells")
    assert name == "heart endothelial cells" and list(rows["TF"]) == ["ERG", "SOX17"]
    assert list(select_hubs(hubs, "brain_endothelial_cells")[1]["TF"]) == ["OLIG2"]
    assert set(rf._hub_pairs(hubs)["cell_type"]) == {"heart endothelial cells", "brain endothelial cells"}
    single = hubs[hubs["tissue"] == "heart"]                                  # one tissue: plain labels, as before
    assert select_hubs(single.drop(columns="tissue"), "endothelial_cells")[0] == "endothelial cells"
    assert set(rf._hub_pairs(single)["cell_type"]) == {"endothelial cells"}
    assert rf._type_color("heart endothelial cells") == rf.CELL_TYPE_COLORS["endothelial cells"]


def test_model_agreement_figure(tmp_path):
    import_src("08_report")
    import figures as rf
    both = pd.DataFrame({"cell_type": ["fibroblasts"] * 4, "TF": list("ABCD"),
                         "all_expected_null_percentile_celloracle": [10, 50, 95, 99],
                         "all_expected_null_percentile_scgpt": [20, 40, 97, np.nan]})
    out = rf.fig_model_agreement(both, tmp_path / "fig8b.png")
    assert (tmp_path / "fig8b.png").stat().st_size > 10_000, out


# ---------- statistics (same helpers in the CellOracle and scGPT runners)

def test_bh_and_empirical_in_scgpt_summary():
    import_src("06_perturbation")
    import summarize_scgpt
    q = summarize_scgpt._bh([0.01, 0.04, 0.03, np.nan])
    assert np.allclose(q[:3], [0.03, 0.04, 0.04]) and np.isnan(q[3])


def test_celloracle_stats(run_in):
    run_in("celloracle", """
        import sys, numpy as np
        sys.path.insert(0, "src/06_perturbation")
        from run_celloracle import bh, empirical
        assert np.allclose(bh([0.01, 0.04, 0.03]), [0.03, 0.04, 0.04])
        p, pct, n = empirical(0.5, [0.1, 0.2, 0.6, np.nan])
        assert p == 0.5 and abs(pct - 200 / 3) < 1e-9 and n == 3, (p, pct, n)
    """)


def test_scgpt_tokens_and_perturbations(run_in):
    """Deterministic input (same genes, same bins every time) and the KO/OE edits on one cell."""
    run_in("scgpt", """
        import sys, numpy as np
        from scipy import sparse
        sys.path.insert(0, "src/06_perturbation")
        import run_scgpt as R
        counts = sparse.csr_matrix(np.array([[5, 0, 5, 1, 9], [0, 2, 0, 0, 0]], dtype=np.float32))
        tok = R.top_tokens(counts, 4)                       # top 3 genes per cell
        assert tok[0][0].tolist() == [4, 0, 2], tok[0]     # ties (5, 5) broken by gene order
        assert tok[1][0].tolist() == [1]
        idx, val = tok[0]
        b = R.binning(val, 51)
        assert np.array_equal(b, R.binning(val, 51)) and b[0] == b.max()   # same bins twice; top count, top bin
        ko = R.perturb((idx, val), 0, "knockout")
        assert ko[2] and 0 not in ko[0]
        assert R.perturb((idx, val), 3, "knockout")[2] is False            # absent TF: nothing to knock out
        oe = R.perturb((idx, val), 3, "overexpression")
        assert oe[2] and oe[1][oe[0] == 3][0] > val.max()                  # added above the cell's maximum
        p, pct, n = R.empirical(0.5, [0.1, 0.2, 0.6])
        assert round(p, 3) == 0.5 and n == 3
    """)


# ---------- candidate table

def _summary():
    rows = [("fibroblasts", "A", 0.01, 0.02), ("fibroblasts", "B", 0.08, 0.09),
            ("fibroblasts", "FOS", 0.01, 0.01), ("endothelial cells", "C", 0.5, 0.01)]
    return pd.DataFrame([{
        "cell_type": ct, "TF": tf, "direction_activity": "up_with_age", "holds_healthy_only": True,
        "expected_mode": "knockout", "ko_oe_effect_correlation": -1.0,
        "all_expected_cosine": 0.3, "all_expected_null_percentile": 90, "all_expected_empirical_p": pa,
        "all_expected_bh_all_types": 0.5, "healthy_expected_cosine": 0.2, "healthy_expected_null_percentile": 90,
        "healthy_expected_empirical_p": ph, "healthy_expected_bh_all_types": 0.5,
        "same_sign_all_and_healthy": True, "all_n_null": 100, "healthy_n_null": 100} for ct, tf, pa, ph in rows])


def test_candidate_flags_and_scgpt_columns():
    import_src("07_validation")
    import prioritize_candidates as pc
    t = pc.build_table(_summary())
    flags = t.set_index("TF")
    assert flags.loc["A", "beats_null_both"] and flags.loc["B", "near_miss"] and not flags.loc["C", "shortlist"]
    assert flags.loc["FOS", "stress_gene"] and flags.loc["A", "lab_direction"] == "loss_of_function"
    scgpt = pd.DataFrame({"cell_type": ["fibroblasts"], "TF": ["A"], "expected_mode": ["knockout"],
                          "all_expected_cosine": [0.1], "all_expected_empirical_p": [0.04],
                          "healthy_expected_cosine": [0.1], "healthy_expected_empirical_p": [0.05]})
    t2 = pc.add_scgpt(t, scgpt)
    assert t2["shortlist"].equals(t["shortlist"])                 # scGPT never changes the shortlist
    assert t2.set_index("TF").loc["A", "scgpt_near"] and not t2.set_index("TF").loc["B", "scgpt_near"]


def test_scgpt_comparison_only_scored_cell_types():
    import_src("06_perturbation")
    import summarize_scgpt
    co = _summary()
    scgpt = co[co["cell_type"] == "fibroblasts"].copy()
    both = summarize_scgpt.compare(scgpt, co)
    assert set(both["cell_type"]) == {"fibroblasts"}


# ---------- pipeline order (run.py, no agent)

@pytest.fixture
def run_module(monkeypatch):
    monkeypatch.setenv("ANTHROPIC_API_KEY", "test")
    import_src("agent")
    import run
    monkeypatch.setattr(run, "save_state", lambda state: None)
    return run


def test_resolve_tissues(run_module):
    available = ["brain", "heart"]
    assert run_module.resolve_tissues(None, available) == available
    assert run_module.resolve_tissues(" Heart ", available) == ["heart"]
    assert run_module.resolve_tissues("HEART , brain", available) == available
    assert run_module.resolve_tissues("heart,hart", available) == ["heart"]   # partial: keep the matches
    assert run_module.resolve_tissues("hart", available) == available         # nothing matches: all


def test_pipeline_order(run_module):
    to_run, _ = run_module.plan_all(run_module.built_stages())
    names = [s for s, _ in to_run]
    assert names.index("perturbation") < names.index("scgpt") < names.index("validation") < names.index("report")


@pytest.mark.parametrize("failure", ["pre-check", "run"])
def test_optional_scgpt_never_stops_the_run(run_module, monkeypatch, failure):
    calls = []

    def fake_stage(stage, extra, args, results=None, state=None):
        calls.append(stage)
        return not (stage == "scgpt" and failure == "run")

    checks = {k: (lambda: True) for k in run_module.PRE_CHECKS}
    if failure == "pre-check":
        checks["scgpt"] = lambda: False
    monkeypatch.setattr(run_module, "run_stage", fake_stage)
    monkeypatch.setattr(run_module, "PRE_CHECKS", checks)
    monkeypatch.setattr(sys, "argv", ["run.py", "--stage", "all"])
    run_module.main()
    assert calls[-2:] == ["validation", "report"]
    assert ("scgpt" in calls) == (failure == "run")
