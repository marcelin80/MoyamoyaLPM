"""Regional extension checks. These lock the shared-sink stage match, not CVR targets."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from lpm import SimConfig, cycle_metrics as shared_metrics, simulate as shared_simulate
from parameters import TABLE1, URSINO_COLLATERAL_R
from regional import RegionalConfig, cycle_metrics, simulate


def test_ursino_collateral_resistances_are_the_sourced_values():
    assert URSINO_COLLATERAL_R == {
        "ACA_MCA": 105.0,
        "MCA_PCA": 120.0,
        "ACA_ACA": 22.0,
        "PCA_PCA": 75.0,
    }


def test_coupling_resistance_is_the_published_link_resistance():
    cfg = RegionalConfig()
    assert cfg.coupling_resistance() == cfg.case()["COW_R"]["R_LINK"][0]


def test_shared_reproduction_path_is_unchanged():
    cfg = SimConfig(stage=0, t_end=30.0)
    metrics = shared_metrics(shared_simulate(cfg), cfg)
    assert abs(metrics["PC"] - 722.05) < 0.05


def test_regional_healthy_cbf_matches_table1_and_silent_collaterals():
    cfg = RegionalConfig(t_end=30.0, collaterals=True)
    metrics = cycle_metrics(simulate(cfg), cfg)
    assert abs(metrics["PC"] - TABLE1[0]["CBF"]) / TABLE1[0]["CBF"] < 0.03
    assert abs(metrics["mass_balance_PC_minus_inflow"]) < 1.0
    assert abs(metrics["collateral_ACA_MCA_L"]) < 0.1
    assert abs(metrics["collateral_ACA_ACA"]) < 0.1


def test_regional_stage_cbf_matches_shared_reproduction():
    for stage in (3, 4):
        shared_cfg = SimConfig(stage=stage, t_end=30.0)
        shared = shared_metrics(shared_simulate(shared_cfg), shared_cfg)
        regional_cfg = RegionalConfig(
            left_stage=stage,
            right_stage=stage,
            collaterals=False,
            t_end=30.0,
        )
        regional = cycle_metrics(simulate(regional_cfg), regional_cfg)
        assert abs(regional["PC"] - shared["PC"]) / shared["PC"] < 0.01
        assert abs(regional["PCA"] - shared["PCA"]) / shared["PCA"] < 0.01
        assert abs(regional["SCA"] - shared["SCA"]) / max(shared["SCA"], 1.0) < 0.03
