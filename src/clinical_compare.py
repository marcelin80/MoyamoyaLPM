"""Compare already-run model flows with published clinical aggregates.

Clinical numbers are comparators only. They are not used to set resistances,
the dilation factor, collateral resistances, or the coupling resistance.
"""

from __future__ import annotations

# Vessel flow, mL/min. Sources are the published means, not model targets.
NEFF_2006 = {
    "citation": "Neff et al., AJR 2006",
    "control_ICA": 254.1,
    "control_BA": 173.3,
    "bilateral_ICA": 117.9,
    "bilateral_BA": 433.7,
    "note": "Bilateral moyamoya mean, not stratified by Suzuki stage. ICA measured at C3. Basilar flow measured between AICA and SCA.",
}

ZURICH_NOVA_2024 = {
    "citation": "Brain Sciences 2024, preoperative NOVA, 12 patients",
    "symptomatic_M1": 16.15,
    "nonsymptomatic_M1": 101.38,
    "symptomatic_A2": 96.69,
    "nonsymptomatic_A2": 97.23,
    "symptomatic_P2": 164.69,
    "nonsymptomatic_P2": 123.54,
    "symptomatic_hemisphere": 282.77,
    "nonsymptomatic_hemisphere": 322.15,
    "note": "Pre-bypass surgical cohort. Hemisphere flow is A2+M1+P2.",
}

STANFORD_QMR_ABSTRACT = {
    "citation": "Stanford qMRA abstract, preoperative, 64 patients",
    "BA": 264.0,
    "right_PCA": 145.0,
    "note": "Mixed surgical cohort. PCA segment in the abstract is not labeled P2.",
}

SANTHUMAYOR_2024 = {
    "citation": "Santhumayor et al., Neurosurgery 2024",
    "collateral_median": 68.0,
    "hemisphere_median": 227.0,
    "note": "Unilateral moyamoya, preoperative median. Collateral flow = ipsilateral (A2+P2) - contralateral (A2+P2). Hemisphere flow = MCA+A2+P2.",
}

LIU_2020_CVR = {
    "citation": "Liu/Ishii et al., JMRI 2020, Table 3",
    "HC_ACA": 56.6,
    "HC_MCA": 57.5,
    "HC_PCA": 57.5,
    "severe_ACA": 43.8,
    "severe_MCA": 38.9,
    "note": "Percent CVR after acetazolamide. Severe PCA CVR was not reported.",
}

HAUSER_2021_CVR = {
    "citation": "Hauser et al., Front Neurol 2021, CVR at 15 min",
    "affected": 39.0,
    "PCA": 47.0,
    "contralateral": 49.0,
    "note": "ASL. Cohort mixes preoperative and postoperative examinations.",
}


def pial_flow(metrics: dict, side: str) -> float:
    """A2 + P2, the Santhumayor pial-flow definition, mL/min."""
    return float(metrics[f"ACA_{side}"]) + float(metrics[f"PCA_{side}"])


def hemisphere_flow(metrics: dict, side: str) -> float:
    """MCA + A2 + P2, mL/min."""
    return float(metrics[f"MCA_{side}"]) + pial_flow(metrics, side)


def collateral_index(metrics: dict, diseased: str = "L", healthy: str = "R") -> float:
    """Ipsilateral (A2+P2) minus contralateral (A2+P2), mL/min."""
    return pial_flow(metrics, diseased) - pial_flow(metrics, healthy)


def pct_diff(model: float, clinical: float) -> float:
    return 100.0 * (model - clinical) / clinical
