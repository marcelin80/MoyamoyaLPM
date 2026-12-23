"""Reproduce adult baseline CBF and acetazolamide-style CVR. No target fitting."""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from lpm import SimConfig, cycle_metrics, simulate
from parameters import PREVIOUS_AUDIT_PC, TABLE1, V_TOTAL_ML

OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)


def run_one(label: str, cfg: SimConfig) -> dict:
    print(f"run {label}", flush=True)
    sol = simulate(cfg)
    met = cycle_metrics(sol, cfg)
    met_prev = cycle_metrics(sol, cfg, t_end=cfg.t_end - 0.8)
    row = {
        "label": label,
        "stage": cfg.stage,
        "t_end": cfg.t_end,
        "rtol": cfg.rtol,
        "pc_scale": cfg.pc_scale,
        "collateral_r": cfg.collateral_r,
        "stenosis_scale": cfg.stenosis_scale,
        "inlet_scale": cfg.inlet_scale,
        "v_total": cfg.volume(),
        "metrics": met,
        "pc_change_from_previous_cycle": met["PC"] - met_prev["PC"],
    }
    print(
        f"  PC={met['PC']:.2f} ICA={met['ICA_vessel']:.2f} VA={met['VA']:.2f} "
        f"MCA={met['MCA']:.2f} ACA={met['ACA']:.2f} PCA={met['PCA']:.2f} "
        f"SBP={met['SBP']:.1f} CO={met['CO_L_min']:.3f} "
        f"dPC={row['pc_change_from_previous_cycle']:.3f}",
        flush=True,
    )
    return row


def pct(model, target):
    return 100.0 * (model - target) / target


def main():
    rows = []

    # Baseline, 30 s, last cycle. Also a 6 s transient check and a tighter tolerance check.
    for stage in range(5):
        rows.append(run_one(f"baseline_s{stage}_30s", SimConfig(stage=stage, t_end=30.0)))
        rows.append(run_one(f"baseline_s{stage}_6s", SimConfig(stage=stage, t_end=6.0)))
    rows.append(run_one("baseline_s0_30s_rtol1e-5", SimConfig(stage=0, t_end=30.0, rtol=1e-5, atol=1e-8)))
    rows.append(run_one("baseline_s4_40s", SimConfig(stage=4, t_end=40.0)))

    # CVR: pial resistance x 0.5, stenotic segments held at the stage value.
    for stage in (0, 4):
        rows.append(
            run_one(
                f"dilated_s{stage}_pc0.5",
                SimConfig(stage=stage, t_end=30.0, pc_scale=0.5),
            )
        )

    # Collaterals at stage 4, sensitivity resistances only.
    for rcoll in (5.0, 20.0):
        rows.append(
            run_one(
                f"stage4_coll_R{rcoll:g}",
                SimConfig(stage=4, t_end=30.0, collateral_r=rcoll),
            )
        )
        rows.append(
            run_one(
                f"stage4_coll_R{rcoll:g}_pc0.5",
                SimConfig(stage=4, t_end=30.0, pc_scale=0.5, collateral_r=rcoll),
            )
        )

    # Sensitivity: dilate the stenotic ICA remainder, and separately ICA/VA.
    # These are not the reference model.
    rows.append(
        run_one(
            "stage4_stenosis_x0.75",
            SimConfig(stage=4, t_end=30.0, stenosis_scale=0.75),
        )
    )
    rows.append(
        run_one(
            "stage4_stenosis_x0.75_pc0.5",
            SimConfig(stage=4, t_end=30.0, pc_scale=0.5, stenosis_scale=0.75),
        )
    )
    rows.append(
        run_one(
            "stage4_inlet_x0.75",
            SimConfig(stage=4, t_end=30.0, inlet_scale=0.75),
        )
    )
    rows.append(
        run_one(
            "stage4_inlet_x0.75_pc0.5",
            SimConfig(stage=4, t_end=30.0, pc_scale=0.5, inlet_scale=0.75),
        )
    )

    payload = {"v_total_ml": V_TOTAL_ML, "runs": rows}
    (OUT / "reproduction.json").write_text(json.dumps(payload, indent=2))

    # Compact comparison table.
    lines = [
        "stage,PC_30s,Table1_CBF,pct_vs_table1,ICA,VA,MCA,ACA,PCA,BA,OA,SBP,DBP,CO,prev_audit_PC"
    ]
    by_label = {r["label"]: r for r in rows}
    for stage in range(5):
        m = by_label[f"baseline_s{stage}_30s"]["metrics"]
        t = TABLE1[stage]
        lines.append(
            ",".join(
                str(x)
                for x in (
                    stage,
                    f"{m['PC']:.2f}",
                    t["CBF"],
                    f"{pct(m['PC'], t['CBF']):.2f}",
                    f"{m['ICA_vessel']:.2f}",
                    f"{m['VA']:.2f}",
                    f"{m['MCA']:.2f}",
                    f"{m['ACA']:.2f}",
                    f"{m['PCA']:.2f}",
                    f"{m['BA']:.2f}",
                    f"{m['OA']:.2f}",
                    f"{m['SBP']:.2f}",
                    f"{m['DBP']:.2f}",
                    f"{m['CO_L_min']:.3f}",
                    PREVIOUS_AUDIT_PC[stage],
                )
            )
        )
    (OUT / "baseline_vs_table1.csv").write_text("\n".join(lines) + "\n")
    print("wrote", OUT / "reproduction.json")


if __name__ == "__main__":
    main()
