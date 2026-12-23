"""Regional extension checks. These lock structure, not clinical CVR targets."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from lpm import SimConfig, cycle_metrics as shared_metrics, simulate as shared_simulate
from parameters import TABLE1, URSINO_COLLATERAL_R
from regional import RegionalConfig, bed_parameters, cycle_metrics, simulate


def _cvr(pre: float, post: float) -> float:
    return 100.0 * (post - pre) / pre


def test_ursino_collateral_resistances_are_the_sourced_values():
    assert URSINO_COLLATERAL_R == {
        "ACA_MCA": 105.0,
        "MCA_PCA": 120.0,
        "ACA_ACA": 22.0,
        "PCA_PCA": 75.0,
    }


def test_healthy_pial_split_preserves_published_resistance():
    cfg = RegionalConfig()
    beds = bed_parameters(cfg)
    conductance = sum(1.0 / bed["R"] for bed in beds.values())
    compliance = sum(bed["C"] for bed in beds.values())
    case = cfg.case()
    assert abs(1.0 / conductance - case["COW_R"]["PC"][0]) < 1e-9
    assert abs(compliance - case["COW_C"]["PC"]) < 1e-9


def test_shared_reproduction_path_is_unchanged():
    cfg = SimConfig(stage=0, t_end=30.0)
    metrics = shared_metrics(shared_simulate(cfg), cfg)
    assert abs(metrics["PC"] - 722.05) < 0.05


def test_regional_healthy_cbf_matches_table1_and_silent_collaterals():
    cfg = RegionalConfig(t_end=30.0, collaterals=True)
    metrics = cycle_metrics(simulate(cfg), cfg)
    assert abs(metrics["PC"] - TABLE1[0]["CBF"]) / TABLE1[0]["CBF"] < 0.03
    assert abs(metrics["mass_balance_PC_minus_inflow"]) < 1.0
    assert abs(metrics["collateral_ACA_MCA_L"]) < 0.05
    assert abs(metrics["collateral_ACA_ACA"]) < 0.05
    assert abs(metrics["MCA_tissue_L"] - metrics["MCA_tissue_R"]) < 0.05


def test_bilateral_stage3_aca_cvr_is_below_pca_cvr():
    base_cfg = RegionalConfig(left_stage=3, right_stage=3, t_end=30.0)
    dil_cfg = RegionalConfig(left_stage=3, right_stage=3, t_end=30.0, pc_scale=0.5)
    base = cycle_metrics(simulate(base_cfg), base_cfg)
    dilated = cycle_metrics(simulate(dil_cfg), dil_cfg)
    aca = _cvr(base["ACA_tissue"], dilated["ACA_tissue"])
    pca = _cvr(base["PCA_tissue"], dilated["PCA_tissue"])
    assert aca < pca - 5.0


def test_unilateral_stage4_left_mca_cvr_is_below_right():
    base_cfg = RegionalConfig(left_stage=4, right_stage=0, t_end=30.0)
    dil_cfg = RegionalConfig(left_stage=4, right_stage=0, t_end=30.0, pc_scale=0.5)
    base = cycle_metrics(simulate(base_cfg), base_cfg)
    dilated = cycle_metrics(simulate(dil_cfg), dil_cfg)
    left = _cvr(base["MCA_tissue_L"], dilated["MCA_tissue_L"])
    right = _cvr(base["MCA_tissue_R"], dilated["MCA_tissue_R"])
    assert left < right - 5.0
    assert base["MCA_tissue_L"] < base["MCA_tissue_R"]
