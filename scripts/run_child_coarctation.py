"""Run child and coarctation cases against Table 1. No CBF fitting."""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from lpm import SimConfig, cycle_metrics, simulate
from parameters import CHILD_V_TOTAL_ML, V_TOTAL_ML, table1_for

OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)

CASES = (
    ("adult", False),
    ("adult", True),
    ("child", False),
    ("child", True),
)


def pct(model, target):
    return 100.0 * (model - target) / target


def run_one(cohort: str, coarctation: bool, stage: int) -> dict:
    cfg = SimConfig(stage=stage, t_end=30.0, cohort=cohort, coarctation=coarctation)
    label = f"{cohort}_{'coa' if coarctation else 'base'}_s{stage}_30s"
    print(f"run {label} V={cfg.volume():.0f}", flush=True)
    sol = simulate(cfg)
    met = cycle_metrics(sol, cfg)
    met_prev = cycle_metrics(sol, cfg, t_end=cfg.t_end - cfg.case()["T"])
    row = {
        "label": label,
        "cohort": cohort,
        "coarctation": coarctation,
        "stage": stage,
        "t_end": cfg.t_end,
        "v_total": cfg.volume(),
        "metrics": met,
        "pc_change_from_previous_cycle": met["PC"] - met_prev["PC"],
    }
    print(
        f"  PC={met['PC']:.2f} ICA={met['ICA_vessel']:.2f} VA={met['VA']:.2f} "
        f"MCA={met['MCA']:.2f} ACA={met['ACA']:.2f} PCA={met['PCA']:.2f} "
        f"SBP={met['SBP']:.1f} DBP={met['DBP']:.1f} CO={met['CO_L_min']:.3f} "
        f"dPC={row['pc_change_from_previous_cycle']:.3f}",
        flush=True,
    )
    return row


def main():
    rows = []
    for cohort, coarctation in CASES:
        for stage in range(5):
            rows.append(run_one(cohort, coarctation, stage))

    payload = {
        "adult_v_total_ml": V_TOTAL_ML,
        "child_v_total_ml": CHILD_V_TOTAL_ML,
        "runs": rows,
    }
    (OUT / "child_coarctation.json").write_text(json.dumps(payload, indent=2))

    lines = [
        "cohort,coarctation,stage,PC,Table1_CBF,pct_CBF,ICA,VA,BA,ACA,MCA,PCA,SCA,SBP,DBP,CO,"
        "Table1_SBP,Table1_DBP,Table1_CO,Table1_ICA,Table1_VA,Table1_MCA,Table1_ACA,Table1_PCA"
    ]
    for row in rows:
        m = row["metrics"]
        t = table1_for(row["cohort"], row["coarctation"])[row["stage"]]
        lines.append(
            ",".join(
                str(x)
                for x in (
                    row["cohort"],
                    int(row["coarctation"]),
                    row["stage"],
                    f"{m['PC']:.2f}",
                    t["CBF"],
                    f"{pct(m['PC'], t['CBF']):.2f}",
                    f"{m['ICA_vessel']:.2f}",
                    f"{m['VA']:.2f}",
                    f"{m['BA']:.2f}",
                    f"{m['ACA']:.2f}",
                    f"{m['MCA']:.2f}",
                    f"{m['PCA']:.2f}",
                    f"{m['SCA']:.2f}",
                    f"{m['SBP']:.2f}",
                    f"{m['DBP']:.2f}",
                    f"{m['CO_L_min']:.3f}",
                    t["SBP"],
                    t["DBP"],
                    t["CO"],
                    t["ICA"],
                    t["VA"],
                    t["MCA"],
                    t["ACA"],
                    t["PCA"],
                )
            )
        )
    (OUT / "child_coarctation_vs_table1.csv").write_text("\n".join(lines) + "\n")
    print("wrote", OUT / "child_coarctation.json")


if __name__ == "__main__":
    main()
