"""ACA-PCA collaterals and acetazolamide-style CVR. No CVR target fitting."""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from lpm import SimConfig, cycle_metrics, simulate

OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)

CASES = (
    ("adult", False),
    ("adult", True),
    ("child", False),
    ("child", True),
)

# Same absolute collateral resistances as the adult sensitivity runs.
# No published R_coll was used.
COLLATERAL_R = (20.0, 5.0)


def cvr(pre: float, post: float) -> float | None:
    if abs(pre) < 1e-6:
        return None
    return 100.0 * (post - pre) / pre


def run_one(label: str, cfg: SimConfig) -> dict:
    print(f"run {label}", flush=True)
    sol = simulate(cfg)
    met = cycle_metrics(sol, cfg)
    print(
        f"  PC={met['PC']:.2f} MCA={met['MCA']:.2f} ACA={met['ACA']:.2f} "
        f"PCA={met['PCA']:.2f} SCA={met['SCA']:.2f} "
        f"coll={met['collateral_L']:.2f}",
        flush=True,
    )
    return {
        "label": label,
        "cohort": cfg.cohort,
        "coarctation": cfg.coarctation,
        "stage": cfg.stage,
        "pc_scale": cfg.pc_scale,
        "collateral_r": cfg.collateral_r,
        "metrics": met,
    }


def pair_row(base: dict, dilated: dict) -> dict:
    b = base["metrics"]
    d = dilated["metrics"]
    keys = ("PC", "MCA", "ACA", "PCA", "SCA", "ICA_vessel", "VA")
    row = {
        "cohort": base["cohort"],
        "coarctation": base["coarctation"],
        "stage": base["stage"],
        "collateral_r": base["collateral_r"],
        "baseline": {k: b[k] for k in keys},
        "dilated": {k: d[k] for k in keys},
        "cvr_pct": {k: cvr(b[k], d[k]) for k in keys},
        "collateral_L_baseline": b["collateral_L"],
        "collateral_L_dilated": d["collateral_L"],
    }
    return row


def main():
    runs = []
    pairs = []
    for cohort, coarctation in CASES:
        tag = f"{cohort}_{'coa' if coarctation else 'base'}"
        specs = [
            (0, None),
            (3, None),
            (4, None),
        ]
        for stage in (3, 4):
            for rcoll in COLLATERAL_R:
                specs.append((stage, rcoll))
        for stage, rcoll in specs:
            suffix = "" if rcoll is None else f"_collR{rcoll:g}"
            base = run_one(
                f"{tag}_s{stage}{suffix}",
                SimConfig(
                    stage=stage,
                    t_end=30.0,
                    cohort=cohort,
                    coarctation=coarctation,
                    collateral_r=rcoll,
                ),
            )
            dilated = run_one(
                f"{tag}_s{stage}{suffix}_pc0.5",
                SimConfig(
                    stage=stage,
                    t_end=30.0,
                    cohort=cohort,
                    coarctation=coarctation,
                    collateral_r=rcoll,
                    pc_scale=0.5,
                ),
            )
            runs.extend((base, dilated))
            pairs.append(pair_row(base, dilated))

    payload = {
        "dilation": "pial resistance x 0.5; stenotic segments held at the stage value",
        "collateral": "ACA2-PCA2 resistor, on from stage 3; R=20 and R=5 are sensitivity values",
        "pairs": pairs,
        "runs": runs,
    }
    (OUT / "cvr_collaterals.json").write_text(json.dumps(payload, indent=2))

    lines = [
        "cohort,coarctation,stage,collateral_r,PC_pre,PC_post,CVR_PC,CVR_MCA,CVR_ACA,CVR_PCA,CVR_SCA,"
        "coll_pre,coll_post"
    ]
    for row in pairs:
        c = row["cvr_pct"]
        lines.append(
            ",".join(
                "" if x is None else (f"{x:.2f}" if isinstance(x, float) else str(x))
                for x in (
                    row["cohort"],
                    int(row["coarctation"]),
                    row["stage"],
                    "" if row["collateral_r"] is None else row["collateral_r"],
                    row["baseline"]["PC"],
                    row["dilated"]["PC"],
                    c["PC"],
                    c["MCA"],
                    c["ACA"],
                    c["PCA"],
                    c["SCA"],
                    row["collateral_L_baseline"],
                    row["collateral_L_dilated"],
                )
            )
        )
    (OUT / "cvr_collaterals.csv").write_text("\n".join(lines) + "\n")
    print("wrote", OUT / "cvr_collaterals.json")


if __name__ == "__main__":
    main()
