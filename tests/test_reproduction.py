"""Lock the healthy adult reproduction against published Table 1 ranges."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from lpm import SimConfig, cycle_metrics, simulate
from parameters import TABLE1, TABLE1_CHILD, TABLE1_COA_ADULT, TABLE1_COA_CHILD


def test_healthy_table1_within_three_percent():
    cfg = SimConfig(stage=0, t_end=30.0)
    sol = simulate(cfg)
    m = cycle_metrics(sol, cfg)
    target = TABLE1[0]
    assert abs(m["PC"] - target["CBF"]) / target["CBF"] < 0.03
    assert abs(m["ICA_vessel"] - target["ICA"]) / target["ICA"] < 0.03
    assert abs(m["MCA"] - target["MCA"]) / target["MCA"] < 0.03
    assert abs(m["mass_balance_PC_minus_inflow"]) < 1.0
    assert abs(m["volume_sum"] - cfg.volume()) < 1e-3


def test_stage4_total_cbf_within_three_percent():
    cfg = SimConfig(stage=4, t_end=30.0)
    sol = simulate(cfg)
    m = cycle_metrics(sol, cfg)
    target = TABLE1[4]
    assert abs(m["PC"] - target["CBF"]) / target["CBF"] < 0.03


def test_healthy_child_table1_within_three_percent():
    cfg = SimConfig(stage=0, t_end=30.0, cohort="child")
    sol = simulate(cfg)
    m = cycle_metrics(sol, cfg)
    target = TABLE1_CHILD[0]
    assert abs(m["PC"] - target["CBF"]) / target["CBF"] < 0.03
    assert abs(m["SBP"] - target["SBP"]) / target["SBP"] < 0.03
    assert abs(m["mass_balance_PC_minus_inflow"]) < 1.0


def test_adult_coarctation_healthy_cbf_within_three_percent():
    cfg = SimConfig(stage=0, t_end=30.0, coarctation=True)
    sol = simulate(cfg)
    m = cycle_metrics(sol, cfg)
    target = TABLE1_COA_ADULT[0]
    assert abs(m["PC"] - target["CBF"]) / target["CBF"] < 0.03


def test_child_stage4_cbf_exceeds_table1():
    # Published child Table S4 keeps SCA resistance at the healthy value in stage 4.
    # With that table, stage-4 CBF stays above Table 1. The test locks the mismatch;
    # it does not authorize changing SCA to fit CBF.
    cfg = SimConfig(stage=4, t_end=30.0, cohort="child")
    sol = simulate(cfg)
    m = cycle_metrics(sol, cfg)
    target = TABLE1_CHILD[4]
    assert m["PC"] > 1.15 * target["CBF"]
    assert m["SCA"] > m["PCA"]
    coa = SimConfig(stage=4, t_end=30.0, cohort="child", coarctation=True)
    m_coa = cycle_metrics(simulate(coa), coa)
    assert m_coa["PC"] > 1.15 * TABLE1_COA_CHILD[4]["CBF"]
