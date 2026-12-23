"""Coarse search of unpublished total blood volume against healthy SBP/DBP/CO only."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from lpm import SimConfig, cycle_metrics, simulate
from parameters import TABLE1

TARGET = TABLE1[0]


def score(m):
    return (
        abs(m["SBP"] - TARGET["SBP"]) / TARGET["SBP"]
        + abs(m["DBP"] - TARGET["DBP"]) / TARGET["DBP"]
        + abs(m["CO_L_min"] - TARGET["CO"]) / TARGET["CO"]
    )


def main():
    rows = []
    for v in (1450, 1700, 1950, 2200, 2500, 2800, 3200):
        cfg = SimConfig(stage=0, t_end=20.0, v_total=float(v), rtol=1e-3)
        print(f"running V={v}", flush=True)
        sol = simulate(cfg)
        met = cycle_metrics(sol, cfg)
        sc = score(met)
        rows.append((sc, v, met))
        print(
            f"V={v:.0f} SBP={met['SBP']:.1f} DBP={met['DBP']:.1f} "
            f"CO={met['CO_L_min']:.2f} PC={met['PC']:.1f} ICA={met['ICA_vessel']:.1f} "
            f"score={sc:.3f}",
            flush=True,
        )
    rows.sort(key=lambda r: r[0])
    print("BEST", rows[0][1], "score", rows[0][0])


if __name__ == "__main__":
    main()
