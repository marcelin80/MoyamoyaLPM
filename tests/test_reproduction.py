"""Lock the healthy adult reproduction against published Table 1 ranges."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from lpm import SimConfig, cycle_metrics, simulate
from parameters import TABLE1


def test_healthy_table1_within_three_percent():
    cfg = SimConfig(stage=0, t_end=30.0)
    sol = simulate(cfg)
    m = cycle_metrics(sol, cfg)
    target = TABLE1[0]
    assert abs(m["PC"] - target["CBF"]) / target["CBF"] < 0.03
    assert abs(m["ICA_vessel"] - target["ICA"]) / target["ICA"] < 0.03
    assert abs(m["MCA"] - target["MCA"]) / target["MCA"] < 0.03
    assert abs(m["mass_balance_PC_minus_inflow"]) < 1.0
    assert abs(m["volume_sum"] - cfg.v_total) < 1e-3


def test_stage4_total_cbf_within_three_percent():
    cfg = SimConfig(stage=4, t_end=30.0)
    sol = simulate(cfg)
    m = cycle_metrics(sol, cfg)
    target = TABLE1[4]
    assert abs(m["PC"] - target["CBF"]) / target["CBF"] < 0.03
