"""Search unpublished child blood volume against healthy child SBP/DBP/CO only."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from lpm import SimConfig, cycle_metrics, simulate
from parameters import TABLE1_CHILD

TARGET = TABLE1_CHILD[0]


def score(m):
    return (
        abs(m["SBP"] - TARGET["SBP"]) / TARGET["SBP"]
        + abs(m["DBP"] - TARGET["DBP"]) / TARGET["DBP"]
        + abs(m["CO_L_min"] - TARGET["CO"]) / TARGET["CO"]
    )


def main():
    rows = []
    for v in (800, 850, 900, 950, 980, 990, 1000, 1010, 1020, 1100, 1200):
        cfg = SimConfig(stage=0, t_end=30.0, cohort="child", v_total=float(v))
        print(f"running V={v}", flush=True)
        sol = simulate(cfg)
        met = cycle_metrics(sol, cfg)
        sc = score(met)
        rows.append((sc, v, met))
        print(
            f"V={v:.0f} SBP={met['SBP']:.2f} DBP={met['DBP']:.2f} "
            f"CO={met['CO_L_min']:.3f} PC={met['PC']:.2f} score={sc:.4f}",
            flush=True,
        )
    rows.sort(key=lambda r: r[0])
    print("BEST", rows[0][1], "score", rows[0][0])


if __name__ == "__main__":
    main()
