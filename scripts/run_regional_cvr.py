"""Regional CVR and Ursino collaterals. Parameters are fixed before comparison."""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from regional import RegionalConfig, cycle_metrics, simulate

OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)

# Clinical aggregates used only after the runs. None of these numbers entered
# the resistance split, the dilation factor, or the collateral resistances.
CLINICAL = {
    "Fan_2021_healthy_whole_brain_CVR": "40 +/- 18%",
    "Igarashi_2021_MCA_CVR": "ipsilateral 11.5 +/- 11.9%; contralateral 18.1 +/- 11.0%; bilateral 13.6 +/- 12.7%",
    "Zhao_2022": "occluded-territory CVR 68 +/- 12% lower than non-occluded",
    "Liu_2020_PC_PET_CVR": "normal 57.9 +/- 15.6%; mild/moderate 47.3 +/- 16.9%; severe/occluded 40.2 +/- 15.6%",
}

CASES = [
    dict(name="adult_healthy", left_stage=0, right_stage=0, collaterals=True),
    dict(name="adult_healthy_nocoll", left_stage=0, right_stage=0, collaterals=False),
    dict(name="adult_bilateral_s3", left_stage=3, right_stage=3, collaterals=True),
    dict(name="adult_bilateral_s3_nocoll", left_stage=3, right_stage=3, collaterals=False),
    dict(name="adult_bilateral_s4", left_stage=4, right_stage=4, collaterals=True),
    dict(name="adult_bilateral_s4_nocoll", left_stage=4, right_stage=4, collaterals=False),
    dict(name="adult_unilateral_s3", left_stage=3, right_stage=0, collaterals=True),
    dict(name="adult_unilateral_s4", left_stage=4, right_stage=0, collaterals=True),
    dict(name="adult_unilateral_s4_nocoll", left_stage=4, right_stage=0, collaterals=False),
    dict(name="child_healthy", cohort="child", left_stage=0, right_stage=0, collaterals=True),
    dict(name="child_unilateral_s3", cohort="child", left_stage=3, right_stage=0, collaterals=True),
]

CVR_KEYS = (
    "PC",
    "MCA_tissue",
    "ACA_tissue",
    "PCA_tissue",
    "SCA_tissue",
    "MCA_tissue_L",
    "MCA_tissue_R",
    "ACA_tissue_L",
    "ACA_tissue_R",
    "PCA_tissue_L",
    "PCA_tissue_R",
    "MCA_L",
    "MCA_R",
    "ACA_L",
    "ACA_R",
    "PCA_L",
    "PCA_R",
)


def cvr(pre: float, post: float) -> float | None:
    if abs(pre) < 1e-6:
        return None
    return 100.0 * (post - pre) / pre


def run_one(cfg: RegionalConfig) -> dict:
    print(f"run {cfg.label()} pc_scale={cfg.pc_scale}", flush=True)
    sol = simulate(cfg)
    met = cycle_metrics(sol, cfg)
    print(
        f"  PC={met['PC']:.2f} MCA_t L/R={met['MCA_tissue_L']:.2f}/{met['MCA_tissue_R']:.2f} "
        f"ACA_t={met['ACA_tissue']:.2f} PCA_t={met['PCA_tissue']:.2f} "
        f"AM_L={met['collateral_ACA_MCA_L']:.2f} MP_L={met['collateral_MCA_PCA_L']:.2f}",
        flush=True,
    )
    return met


def main():
    pairs = []
    for spec in CASES:
        common = dict(
            left_stage=spec["left_stage"],
            right_stage=spec["right_stage"],
            collaterals=spec["collaterals"],
            cohort=spec.get("cohort", "adult"),
            t_end=30.0,
        )
        base = run_one(RegionalConfig(**common, pc_scale=1.0))
        dilated = run_one(RegionalConfig(**common, pc_scale=0.5))
        pairs.append(
            {
                "name": spec["name"],
                "cohort": common["cohort"],
                "left_stage": common["left_stage"],
                "right_stage": common["right_stage"],
                "posterior_stage": base["posterior_stage"],
                "collaterals": common["collaterals"],
                "baseline": base,
                "dilated": dilated,
                "cvr_pct": {k: cvr(base[k], dilated[k]) for k in CVR_KEYS},
            }
        )

    stage_rows = []
    for stage in range(5):
        cfg = RegionalConfig(left_stage=stage, right_stage=stage, collaterals=True, t_end=30.0)
        met = run_one(cfg)
        stage_rows.append(
            {
                "stage": stage,
                "PC": met["PC"],
                "MCA": met["MCA"],
                "ACA": met["ACA"],
                "PCA": met["PCA"],
                "SCA": met["SCA"],
                "ICA_vessel": met["ICA_vessel"],
                "VA": met["VA"],
            }
        )
    (OUT / "regional_stage_cbf.json").write_text(json.dumps(stage_rows, indent=2))

    payload = {
        "dilation": "shared pial resistance x 0.5; stenotic segments held",
        "sink": "territory nodes drain to the shared pial node through the published link resistance; shared node keeps published PC resistance and compliance",
        "collateral": "Ursino anastomoses via Anselmino 2016 Table S2: Rcam 105, Rcpm 120, Rcaa 22, Rcpp 75 mmHg s/mL",
        "not_fitted": "pc_scale, collateral R, coupling resistance, and child SCA were not adjusted to CVR or CBF targets",
        "clinical_comparators": CLINICAL,
        "pairs": pairs,
    }
    (OUT / "regional_cvr.json").write_text(json.dumps(payload, indent=2))

    header = [
        "name",
        "cohort",
        "left_stage",
        "right_stage",
        "posterior_stage",
        "collaterals",
        "PC_pre",
        "PC_post",
        "CVR_PC",
        "CVR_MCA_tissue",
        "CVR_ACA_tissue",
        "CVR_PCA_tissue",
        "CVR_MCA_L",
        "CVR_MCA_R",
        "MCA_tissue_L_pre",
        "MCA_tissue_R_pre",
        "ACA_tissue_pre",
        "PCA_tissue_pre",
        "coll_AM_L_pre",
        "coll_MP_L_pre",
        "coll_AA_pre",
    ]
    lines = [",".join(header)]
    for row in pairs:
        b = row["baseline"]
        d = row["dilated"]
        c = row["cvr_pct"]
        vals = [
            row["name"],
            row["cohort"],
            row["left_stage"],
            row["right_stage"],
            row["posterior_stage"],
            int(row["collaterals"]),
            b["PC"],
            d["PC"],
            c["PC"],
            c["MCA_tissue"],
            c["ACA_tissue"],
            c["PCA_tissue"],
            c["MCA_tissue_L"],
            c["MCA_tissue_R"],
            b["MCA_tissue_L"],
            b["MCA_tissue_R"],
            b["ACA_tissue"],
            b["PCA_tissue"],
            b["collateral_ACA_MCA_L"],
            b["collateral_MCA_PCA_L"],
            b["collateral_ACA_ACA"],
        ]
        lines.append(
            ",".join(f"{x:.4f}" if isinstance(x, float) else str(x) for x in vals)
        )
    (OUT / "regional_cvr.csv").write_text("\n".join(lines) + "\n")
    print("wrote", OUT / "regional_cvr.json")


if __name__ == "__main__":
    main()
