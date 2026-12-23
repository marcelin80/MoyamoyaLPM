"""Compare stored simulation flows with published vessel-flow and CVR aggregates.

Reads results already produced by the reproduction and regional runs.
Does not change model parameters and does not rerun the circuit.
"""

from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from clinical_compare import (
    HAUSER_2021_CVR,
    LIU_2020_CVR,
    NEFF_2006,
    SANTHUMAYOR_2024,
    STANFORD_QMR_ABSTRACT,
    ZURICH_NOVA_2024,
    collateral_index,
    hemisphere_flow,
    pct_diff,
    pial_flow,
)

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results"


def shared_baselines() -> dict[int, dict]:
    payload = json.loads((OUT / "reproduction.json").read_text())
    rows = {}
    for run in payload["runs"]:
        if run.get("t_end") != 30.0 or run.get("pc_scale", 1.0) != 1.0:
            continue
        if run.get("collateral_r") is not None:
            continue
        if run.get("stenosis_scale", 1.0) != 1.0 or run.get("inlet_scale", 1.0) != 1.0:
            continue
        if run["label"].endswith("rtol1e-5") or run["label"].endswith("40s"):
            continue
        rows[int(run["stage"])] = run["metrics"]
    return rows


def regional_pairs() -> dict[str, dict]:
    payload = json.loads((OUT / "regional_cvr.json").read_text())
    return {row["name"]: row for row in payload["pairs"]}


def row(name: str, model: float, clinical: float | None, unit: str, note: str) -> dict:
    item = {
        "comparison": name,
        "model": model,
        "clinical": clinical,
        "unit": unit,
        "pct_diff": None if clinical in (None, 0) else pct_diff(model, clinical),
        "note": note,
    }
    return item


def main() -> None:
    shared = shared_baselines()
    pairs = regional_pairs()
    healthy = shared[0]
    stage3 = shared[3]
    stage4 = shared[4]
    uni3 = pairs["adult_unilateral_s3"]
    uni3_base = uni3["baseline"]
    uni4 = pairs["adult_unilateral_s4"]
    uni4_base = uni4["baseline"]
    uni4_cvr = uni4["cvr_pct"]
    healthy_pair = pairs["adult_healthy"]
    stage4_pair = pairs["adult_bilateral_s4"]

    comparisons = [
        row(
            "healthy_ICA_vs_Neff_control",
            healthy["ICA_vessel"],
            NEFF_2006["control_ICA"],
            "mL/min",
            "Shared reproduction, one ICA. Neff control ICA.",
        ),
        row(
            "healthy_BA_vs_Neff_control",
            healthy["BA"],
            NEFF_2006["control_BA"],
            "mL/min",
            "Shared reproduction basilar flow. Model has no AICA branch.",
        ),
        row(
            "stage3_ICA_vs_Neff_bilateral",
            stage3["ICA_vessel"],
            NEFF_2006["bilateral_ICA"],
            "mL/min",
            "Neff bilateral mean is not a Suzuki stage 3 mean.",
        ),
        row(
            "stage4_ICA_vs_Neff_bilateral",
            stage4["ICA_vessel"],
            NEFF_2006["bilateral_ICA"],
            "mL/min",
            "Neff bilateral mean is not a Suzuki stage 4 mean.",
        ),
        row(
            "stage3_BA_vs_Neff_bilateral",
            stage3["BA"],
            NEFF_2006["bilateral_BA"],
            "mL/min",
            "Direction only: both rise versus healthy. Cohort is not stage-matched.",
        ),
        row(
            "stage4_BA_vs_Neff_bilateral",
            stage4["BA"],
            NEFF_2006["bilateral_BA"],
            "mL/min",
            "Direction only: both rise versus healthy. Cohort is not stage-matched.",
        ),
        row(
            "stage3_BA_vs_Stanford_preop",
            stage3["BA"],
            STANFORD_QMR_ABSTRACT["BA"],
            "mL/min",
            STANFORD_QMR_ABSTRACT["note"],
        ),
        row(
            "healthy_M1_vs_Zurich_nonsymptomatic",
            pairs["adult_healthy"]["baseline"]["MCA_L"],
            ZURICH_NOVA_2024["nonsymptomatic_M1"],
            "mL/min",
            "Healthy model M1 versus the Zurich nonsymptomatic side. The clinical side is not a healthy control.",
        ),
        row(
            "healthy_A2_vs_Zurich_nonsymptomatic",
            pairs["adult_healthy"]["baseline"]["ACA_L"],
            ZURICH_NOVA_2024["nonsymptomatic_A2"],
            "mL/min",
            "Healthy model ACA2 versus the Zurich nonsymptomatic A2.",
        ),
        row(
            "unilateral_s3_diseased_M1_vs_Zurich",
            uni3_base["MCA_L"],
            ZURICH_NOVA_2024["symptomatic_M1"],
            "mL/min",
            "Model left side is Suzuki 3. Zurich cohort is not stage-matched.",
        ),
        row(
            "unilateral_s3_diseased_A2_vs_Zurich",
            uni3_base["ACA_L"],
            ZURICH_NOVA_2024["symptomatic_A2"],
            "mL/min",
            "Zurich symptomatic A2 stays near the nonsymptomatic A2.",
        ),
        row(
            "unilateral_s3_diseased_P2_vs_Zurich",
            uni3_base["PCA_L"],
            ZURICH_NOVA_2024["symptomatic_P2"],
            "mL/min",
            "Zurich symptomatic P2 is higher than the nonsymptomatic P2.",
        ),
        row(
            "unilateral_s3_collateral_index_vs_Santhumayor",
            collateral_index(uni3_base),
            SANTHUMAYOR_2024["collateral_median"],
            "mL/min",
            SANTHUMAYOR_2024["note"],
        ),
        row(
            "unilateral_s4_diseased_M1_vs_Zurich",
            uni4_base["MCA_L"],
            ZURICH_NOVA_2024["symptomatic_M1"],
            "mL/min",
            "Model left side is Suzuki 4. Zurich cohort is symptomatic pre-bypass, not stage-matched.",
        ),
        row(
            "unilateral_s4_healthy_M1_vs_Zurich",
            uni4_base["MCA_R"],
            ZURICH_NOVA_2024["nonsymptomatic_M1"],
            "mL/min",
            ZURICH_NOVA_2024["note"],
        ),
        row(
            "unilateral_s4_diseased_A2_vs_Zurich",
            uni4_base["ACA_L"],
            ZURICH_NOVA_2024["symptomatic_A2"],
            "mL/min",
            "Model ACA2 flow is distal to the anterior communicating artery.",
        ),
        row(
            "unilateral_s4_healthy_A2_vs_Zurich",
            uni4_base["ACA_R"],
            ZURICH_NOVA_2024["nonsymptomatic_A2"],
            "mL/min",
            ZURICH_NOVA_2024["note"],
        ),
        row(
            "unilateral_s4_diseased_P2_vs_Zurich",
            uni4_base["PCA_L"],
            ZURICH_NOVA_2024["symptomatic_P2"],
            "mL/min",
            "Model PCA2 flow is distal to the posterior communicating artery.",
        ),
        row(
            "unilateral_s4_healthy_P2_vs_Zurich",
            uni4_base["PCA_R"],
            ZURICH_NOVA_2024["nonsymptomatic_P2"],
            "mL/min",
            ZURICH_NOVA_2024["note"],
        ),
        row(
            "unilateral_s4_collateral_index_vs_Santhumayor",
            collateral_index(uni4_base),
            SANTHUMAYOR_2024["collateral_median"],
            "mL/min",
            SANTHUMAYOR_2024["note"],
        ),
        row(
            "unilateral_s4_diseased_hemisphere_vs_Santhumayor",
            hemisphere_flow(uni4_base, "L"),
            SANTHUMAYOR_2024["hemisphere_median"],
            "mL/min",
            "Model hemisphere flow uses MCA+ACA2+PCA2.",
        ),
        row(
            "healthy_CVR_vs_Liu_MCA",
            healthy_pair["cvr_pct"]["MCA_tissue"],
            LIU_2020_CVR["HC_MCA"],
            "percent",
            "Dilation is pial resistance x 0.5. Liu value is acetazolamide PET CVR.",
        ),
        row(
            "bilateral_s4_MCA_CVR_vs_Liu_severe",
            stage4_pair["cvr_pct"]["MCA_tissue"],
            LIU_2020_CVR["severe_MCA"],
            "percent",
            "Suzuki stage 4 is not the same class as Liu severe/occluded.",
        ),
        row(
            "unilateral_s4_diseased_MCA_CVR_vs_Hauser_affected",
            uni4_cvr["MCA_tissue_L"],
            HAUSER_2021_CVR["affected"],
            "percent",
            HAUSER_2021_CVR["note"],
        ),
        row(
            "unilateral_s4_PCA_CVR_vs_Hauser_PCA",
            uni4_cvr["PCA_tissue"],
            HAUSER_2021_CVR["PCA"],
            "percent",
            "Model PCA CVR is the bilateral tissue mean.",
        ),
    ]

    derived = {
        "unilateral_s3": {
            "diseased_pial_A2_P2": pial_flow(uni3_base, "L"),
            "healthy_pial_A2_P2": pial_flow(uni3_base, "R"),
            "collateral_index": collateral_index(uni3_base),
            "diseased_hemisphere": hemisphere_flow(uni3_base, "L"),
            "healthy_hemisphere": hemisphere_flow(uni3_base, "R"),
            "diseased_P2_minus_healthy_P2": uni3_base["PCA_L"] - uni3_base["PCA_R"],
        },
        "unilateral_s4": {
            "diseased_pial_A2_P2": pial_flow(uni4_base, "L"),
            "healthy_pial_A2_P2": pial_flow(uni4_base, "R"),
            "collateral_index": collateral_index(uni4_base),
            "diseased_hemisphere": hemisphere_flow(uni4_base, "L"),
            "healthy_hemisphere": hemisphere_flow(uni4_base, "R"),
            "diseased_P2_minus_healthy_P2": uni4_base["PCA_L"] - uni4_base["PCA_R"],
        },
        "shared_direction": {
            "ICA_falls_from_healthy_to_stage4": stage4["ICA_vessel"] < healthy["ICA_vessel"],
            "BA_rises_from_healthy_to_stage4": stage4["BA"] > healthy["BA"],
            "Neff_ICA_falls": NEFF_2006["bilateral_ICA"] < NEFF_2006["control_ICA"],
            "Neff_BA_rises": NEFF_2006["bilateral_BA"] > NEFF_2006["control_BA"],
        },
    }

    payload = {
        "not_fitted": "Clinical means were read after the simulations. No resistance, pc_scale, collateral R, or coupling R was changed.",
        "unit_limit": "Tissue CBF in the papers is mL/100 g/min. The model reports mL/min and has no territory mass, so absolute tissue CBF is not converted.",
        "sources": {
            "Neff_2006": NEFF_2006,
            "Zurich_NOVA_2024": ZURICH_NOVA_2024,
            "Stanford_qMRA_abstract": STANFORD_QMR_ABSTRACT,
            "Santhumayor_2024": SANTHUMAYOR_2024,
            "Liu_2020": LIU_2020_CVR,
            "Hauser_2021": HAUSER_2021_CVR,
        },
        "derived": derived,
        "comparisons": comparisons,
    }
    (OUT / "clinical_flow_comparison.json").write_text(json.dumps(payload, indent=2))

    fields = ["comparison", "model", "clinical", "unit", "pct_diff", "note"]
    with (OUT / "clinical_flow_comparison.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for item in comparisons:
            writer.writerow(
                {
                    **item,
                    "model": f"{item['model']:.4f}",
                    "clinical": "" if item["clinical"] is None else f"{item['clinical']:.4f}",
                    "pct_diff": "" if item["pct_diff"] is None else f"{item['pct_diff']:.2f}",
                }
            )
    print("wrote", OUT / "clinical_flow_comparison.json")
    for item in comparisons:
        diff = "" if item["pct_diff"] is None else f"{item['pct_diff']:+.1f}%"
        print(f"{item['comparison']}: model {item['model']:.2f} clinical {item['clinical']} {diff}")


if __name__ == "__main__":
    main()
