"""Regional extension of the Bozkurt 0D circuit.

The published reproduction in ``lpm.py`` keeps one shared pial compartment.
This module is a separate circuit used only for the CVR and collateral claim:

- Eight pial beds: left and right ACA, MCA, PCA, and SCA.
- MCA, OA, and ACHA on one side empty into that side's MCA bed.
- ACA2, PCA2, and SCA empty into the matching ACA, PCA, and SCA beds.
- Territory nodes keep a small compliance and drain into the shared pial node.
  The shared node keeps the published pial compliance and resistance, so the
  stage-dependent vessel resistances see the same common distal sink as the
  reproduction circuit. The previous split of pial resistance into large
  territory resistors is not used: those resistors sat in series with PCA2 and
  SCA and blocked the published stage redistribution.
- Left and right anterior stages can differ. Posterior vessels stay at the
  shared stage when both sides match, and stay healthy for unilateral anterior
  disease unless ``posterior_stage`` is set.
- Distal collaterals use the Ursino anastomosis resistances restated by
  Anselmino et al. 2016. They connect pial beds, not ACA2 to PCA2.

Acetazolamide-style dilation multiplies the shared pial resistance by
``pc_scale``. Stenotic segment resistances stay at the stage value.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

from lpm import atrial_pressure, diode, ventricular_pressure
from parameters import URSINO_COLLATERAL_R, get_case, healthy_territory_flow

TERRITORIES = ("ACA", "MCA", "PCA", "SCA")
SIDES = ("L", "R")

NAMES = [
    "V_la",
    "V_lv",
    "V_ra",
    "V_rv",
    "V_ao",
    "V_aa",
    "V_ars",
    "V_cs",
    "V_vs",
    "V_ap",
    "V_arp",
    "V_vp",
    "V_loa",
    "V_roa",
    "V_lmca",
    "V_rmca",
    "V_laca2",
    "V_raca2",
    "V_ba",
    "V_pca",
    "V_lpca2",
    "V_rpca2",
    "V_pc",
    "V_laca_pc",
    "V_raca_pc",
    "V_lmca_pc",
    "V_rmca_pc",
    "V_lpca_pc",
    "V_rpca_pc",
    "V_lsca_pc",
    "V_rsca_pc",
    "V_cc",
    "V_vc",
    "Q_ao",
    "Q_aa",
    "Q_ars",
    "Q_ap",
    "Q_arp",
    "Q_lica",
    "Q_rica",
    "Q_lva",
    "Q_rva",
]
IX = {name: i for i, name in enumerate(NAMES)}
N_STATE = len(NAMES)
N_VOLUME = NAMES.index("Q_ao")

PIAL = {
    ("L", "ACA"): "V_laca_pc",
    ("R", "ACA"): "V_raca_pc",
    ("L", "MCA"): "V_lmca_pc",
    ("R", "MCA"): "V_rmca_pc",
    ("L", "PCA"): "V_lpca_pc",
    ("R", "PCA"): "V_rpca_pc",
    ("L", "SCA"): "V_lsca_pc",
    ("R", "SCA"): "V_rsca_pc",
}


@dataclass
class RegionalConfig:
    left_stage: int = 0
    right_stage: int = 0
    posterior_stage: int | None = None
    t_end: float = 30.0
    rtol: float = 1e-3
    atol: float = 1e-6
    max_step: float = 1e-3
    pc_scale: float = 1.0
    collaterals: bool = True
    cohort: str = "adult"
    coarctation: bool = False
    v_total: float | None = None
    # Resistance from each territory node to the shared pial node.
    # None uses the published intracranial link resistance, the smallest
    # resistor already present in the Circle of Willis table.
    couple_r: float | None = None

    def coupling_resistance(self) -> float:
        if self.couple_r is not None:
            return float(self.couple_r)
        return float(self.case()["COW_R"]["R_LINK"][0])

    def case(self) -> dict:
        return get_case(self.cohort, self.coarctation)

    def volume(self) -> float:
        return self.case()["v_total"] if self.v_total is None else self.v_total

    def resolved_posterior(self) -> int:
        if self.posterior_stage is not None:
            return int(self.posterior_stage)
        if self.left_stage == self.right_stage:
            return int(self.left_stage)
        return 0

    def label(self) -> str:
        post = self.resolved_posterior()
        coll = "coll" if self.collaterals else "nocoll"
        scale = "" if self.pc_scale == 1.0 else f"_pc{self.pc_scale:g}"
        coa = "_coa" if self.coarctation else ""
        return (
            f"{self.cohort}{coa}_L{self.left_stage}R{self.right_stage}"
            f"P{post}_{coll}{scale}"
        )


def _r(case: dict, name: str, stage: int) -> float:
    return float(case["COW_R"][name][stage])


def bed_parameters(cfg: RegionalConfig) -> dict:
    """Territory nodes use the published arterial compliance. Healthy flows are labels only."""
    case = cfg.case()
    flows = healthy_territory_flow(cfg.cohort)
    c_node = float(case["COW_C"]["MCA"])
    beds = {}
    for side in SIDES:
        for terr in TERRITORIES:
            beds[(side, terr)] = {
                "C": c_node,
                "flow_ml_min": flows[terr],
            }
    return beds


def initial_state(cfg: RegionalConfig) -> np.ndarray:
    case = cfg.case()
    sys = case["SYS"]
    cow_c = case["COW_C"]
    beds = bed_parameters(cfg)
    v_total = cfg.volume()
    y = np.zeros(N_STATE)
    child = case["cohort"] == "child"
    y[IX["V_la"]] = 40.0 if child else 60.0
    y[IX["V_lv"]] = 80.0 if child else 120.0
    y[IX["V_ra"]] = 40.0 if child else 55.0
    y[IX["V_rv"]] = 90.0 if child else 130.0
    y[IX["V_ao"]] = sys["C_ao"] * 90.0
    y[IX["V_aa"]] = sys["C_aa"] * 90.0
    y[IX["V_ars"]] = sys["C_ars"] * 70.0
    y[IX["V_cs"]] = sys["C_cs"] * 20.0
    y[IX["V_ap"]] = sys["C_ap"] * 15.0
    y[IX["V_arp"]] = sys["C_arp"] * 12.0
    y[IX["V_vp"]] = sys["C_vp"] * 8.0
    for name, c in (
        ("V_loa", cow_c["OA"]),
        ("V_roa", cow_c["OA"]),
        ("V_lmca", cow_c["MCA"]),
        ("V_rmca", cow_c["MCA"]),
        ("V_laca2", cow_c["ACA2"]),
        ("V_raca2", cow_c["ACA2"]),
        ("V_ba", cow_c["BA"]),
        ("V_pca", cow_c["PCA1"]),
        ("V_lpca2", cow_c["PCA2"]),
        ("V_rpca2", cow_c["PCA2"]),
        ("V_pc", cow_c["PC"]),
        ("V_cc", cow_c["CC"]),
        ("V_vc", cow_c["VC"]),
    ):
        y[IX[name]] = c * 40.0
    for key, name in PIAL.items():
        y[IX[name]] = beds[key]["C"] * 40.0
    y[IX["V_vs"]] = sys["C_vs"] * 5.0
    assigned = float(np.sum(y[:N_VOLUME]))
    y[IX["V_vs"]] += v_total - assigned
    if y[IX["V_vs"]] <= 0.0:
        raise ValueError(f"v_total={v_total} is too small for the initial distribution")
    return y


def _pressures(y: np.ndarray, cfg: RegionalConfig, t: float) -> dict:
    case = cfg.case()
    sys = case["SYS"]
    cow_c = case["COW_C"]
    beds = bed_parameters(cfg)
    p = {
        "la": atrial_pressure(y[IX["V_la"]], case["LA"], t, case),
        "lv": ventricular_pressure(y[IX["V_lv"]], case["LV"], t, case),
        "ra": atrial_pressure(y[IX["V_ra"]], case["RA"], t, case),
        "rv": ventricular_pressure(y[IX["V_rv"]], case["RV"], t, case),
        "ao": y[IX["V_ao"]] / sys["C_ao"],
        "aa": y[IX["V_aa"]] / sys["C_aa"],
        "ars": y[IX["V_ars"]] / sys["C_ars"],
        "cs": y[IX["V_cs"]] / sys["C_cs"],
        "vs": y[IX["V_vs"]] / sys["C_vs"],
        "ap": y[IX["V_ap"]] / sys["C_ap"],
        "arp": y[IX["V_arp"]] / sys["C_arp"],
        "vp": y[IX["V_vp"]] / sys["C_vp"],
        "loa": y[IX["V_loa"]] / cow_c["OA"],
        "roa": y[IX["V_roa"]] / cow_c["OA"],
        "lmca": y[IX["V_lmca"]] / cow_c["MCA"],
        "rmca": y[IX["V_rmca"]] / cow_c["MCA"],
        "laca2": y[IX["V_laca2"]] / cow_c["ACA2"],
        "raca2": y[IX["V_raca2"]] / cow_c["ACA2"],
        "ba": y[IX["V_ba"]] / cow_c["BA"],
        "pca": y[IX["V_pca"]] / cow_c["PCA1"],
        "lpca2": y[IX["V_lpca2"]] / cow_c["PCA2"],
        "rpca2": y[IX["V_rpca2"]] / cow_c["PCA2"],
        "pc": y[IX["V_pc"]] / cow_c["PC"],
        "cc": y[IX["V_cc"]] / cow_c["CC"],
        "vc": y[IX["V_vc"]] / cow_c["VC"],
    }
    for key, name in PIAL.items():
        p[name] = y[IX[name]] / beds[key]["C"]
    return p


def rhs(t: float, y: np.ndarray, cfg: RegionalConfig) -> np.ndarray:
    case = cfg.case()
    sys = case["SYS"]
    cow_l = case["COW_L"]
    beds = bed_parameters(cfg)
    p = _pressures(y, cfg, t)
    left = int(cfg.left_stage)
    right = int(cfg.right_stage)
    post = cfg.resolved_posterior()
    acoa_stage = max(left, right)

    q_mv = diode(p["la"], p["lv"], sys["R_mv"])
    q_av = diode(p["lv"], p["ao"], sys["R_av"])
    q_tv = diode(p["ra"], p["rv"], sys["R_tv"])
    q_pv = diode(p["rv"], p["ap"], sys["R_pv"])
    q_cs = (p["cs"] - p["vs"]) / sys["R_cs"]
    q_ra_in = (p["vs"] - p["ra"]) / sys["R_vs"]
    q_vp = (p["vp"] - p["la"]) / sys["R_vp"]

    r_ica_l = _r(case, "ICA", left)
    r_ica_r = _r(case, "ICA", right)
    r_va = _r(case, "VA", 0)

    q_llink = (p["loa"] - p["lmca"]) / _r(case, "R_LINK", left)
    q_rlink = (p["roa"] - p["rmca"]) / _r(case, "R_LINK", right)
    q_loa = (p["loa"] - p["V_lmca_pc"]) / _r(case, "OA", left)
    q_roa = (p["roa"] - p["V_rmca_pc"]) / _r(case, "OA", right)
    q_lmca = (p["lmca"] - p["V_lmca_pc"]) / _r(case, "MCA", left)
    q_rmca = (p["rmca"] - p["V_rmca_pc"]) / _r(case, "MCA", right)
    q_laca1 = (p["lmca"] - p["laca2"]) / _r(case, "ACA1", left)
    q_raca1 = (p["rmca"] - p["raca2"]) / _r(case, "ACA1", right)
    q_laca2 = (p["laca2"] - p["V_laca_pc"]) / _r(case, "ACA2", left)
    q_raca2 = (p["raca2"] - p["V_raca_pc"]) / _r(case, "ACA2", right)
    q_lacha = (p["lmca"] - p["V_lmca_pc"]) / _r(case, "ACHA", left)
    q_racha = (p["rmca"] - p["V_rmca_pc"]) / _r(case, "ACHA", right)
    q_acoa = (p["laca2"] - p["raca2"]) / _r(case, "ACOA", acoa_stage)
    q_lpcoa = (p["lmca"] - p["lpca2"]) / _r(case, "PCOA", left)
    q_rpcoa = (p["rmca"] - p["rpca2"]) / _r(case, "PCOA", right)
    q_ba = (p["ba"] - p["pca"]) / _r(case, "BA", post)
    q_lpca1 = (p["pca"] - p["lpca2"]) / _r(case, "PCA1", post)
    q_rpca1 = (p["pca"] - p["rpca2"]) / _r(case, "PCA1", post)
    q_lpca2 = (p["lpca2"] - p["V_lpca_pc"]) / _r(case, "PCA2", post)
    q_rpca2 = (p["rpca2"] - p["V_rpca_pc"]) / _r(case, "PCA2", post)
    q_lsca = (p["pca"] - p["V_lsca_pc"]) / _r(case, "SCA", post)
    q_rsca = (p["pca"] - p["V_rsca_pc"]) / _r(case, "SCA", post)

    q_lam = q_ram = q_lmp = q_rmp = q_aa = q_pp = 0.0
    if cfg.collaterals:
        q_lam = (p["V_laca_pc"] - p["V_lmca_pc"]) / URSINO_COLLATERAL_R["ACA_MCA"]
        q_ram = (p["V_raca_pc"] - p["V_rmca_pc"]) / URSINO_COLLATERAL_R["ACA_MCA"]
        q_lmp = (p["V_lmca_pc"] - p["V_lpca_pc"]) / URSINO_COLLATERAL_R["MCA_PCA"]
        q_rmp = (p["V_rmca_pc"] - p["V_rpca_pc"]) / URSINO_COLLATERAL_R["MCA_PCA"]
        q_aa = (p["V_laca_pc"] - p["V_raca_pc"]) / URSINO_COLLATERAL_R["ACA_ACA"]
        q_pp = (p["V_lpca_pc"] - p["V_rpca_pc"]) / URSINO_COLLATERAL_R["PCA_PCA"]

    r_couple = cfg.coupling_resistance()
    q_out = {}
    q_to_pc = 0.0
    for key, name in PIAL.items():
        q_out[key] = (p[name] - p["pc"]) / r_couple
        q_to_pc += q_out[key]
    q_pc = (p["pc"] - p["cc"]) / (_r(case, "PC", 0) * cfg.pc_scale)
    q_cc = (p["cc"] - p["vc"]) / _r(case, "CC", 0)
    q_vc = (p["vc"] - p["vs"]) / _r(case, "VC", 0)

    dy = np.zeros(N_STATE)
    dy[IX["V_la"]] = q_vp - q_mv
    dy[IX["V_lv"]] = q_mv - q_av
    dy[IX["V_ra"]] = q_ra_in - q_tv
    dy[IX["V_rv"]] = q_tv - q_pv
    dy[IX["V_ao"]] = q_av - y[IX["Q_ao"]]
    dy[IX["V_aa"]] = (
        y[IX["Q_ao"]]
        - y[IX["Q_aa"]]
        - y[IX["Q_lica"]]
        - y[IX["Q_rica"]]
        - y[IX["Q_lva"]]
        - y[IX["Q_rva"]]
    )
    dy[IX["V_ars"]] = y[IX["Q_aa"]] - y[IX["Q_ars"]]
    dy[IX["V_cs"]] = y[IX["Q_ars"]] - q_cs
    dy[IX["V_vs"]] = q_cs + q_vc - q_ra_in
    dy[IX["V_ap"]] = q_pv - y[IX["Q_ap"]]
    dy[IX["V_arp"]] = y[IX["Q_ap"]] - y[IX["Q_arp"]]
    dy[IX["V_vp"]] = y[IX["Q_arp"]] - q_vp

    dy[IX["V_loa"]] = y[IX["Q_lica"]] - q_llink - q_loa
    dy[IX["V_roa"]] = y[IX["Q_rica"]] - q_rlink - q_roa
    dy[IX["V_lmca"]] = q_llink - q_lmca - q_laca1 - q_lacha - q_lpcoa
    dy[IX["V_rmca"]] = q_rlink - q_rmca - q_raca1 - q_racha - q_rpcoa
    dy[IX["V_laca2"]] = q_laca1 - q_laca2 - q_acoa
    dy[IX["V_raca2"]] = q_raca1 - q_raca2 + q_acoa
    dy[IX["V_ba"]] = y[IX["Q_lva"]] + y[IX["Q_rva"]] - q_ba
    dy[IX["V_pca"]] = q_ba - q_lpca1 - q_rpca1 - q_lsca - q_rsca
    dy[IX["V_lpca2"]] = q_lpca1 + q_lpcoa - q_lpca2
    dy[IX["V_rpca2"]] = q_rpca1 + q_rpcoa - q_rpca2

    # Collateral sign: positive ACA-MCA flow leaves the ACA bed and enters MCA.
    dy[IX["V_laca_pc"]] = q_laca2 - q_lam - q_aa - q_out[("L", "ACA")]
    dy[IX["V_raca_pc"]] = q_raca2 - q_ram + q_aa - q_out[("R", "ACA")]
    dy[IX["V_lmca_pc"]] = q_lmca + q_loa + q_lacha + q_lam - q_lmp - q_out[("L", "MCA")]
    dy[IX["V_rmca_pc"]] = q_rmca + q_roa + q_racha + q_ram - q_rmp - q_out[("R", "MCA")]
    dy[IX["V_lpca_pc"]] = q_lpca2 + q_lmp - q_pp - q_out[("L", "PCA")]
    dy[IX["V_rpca_pc"]] = q_rpca2 + q_rmp + q_pp - q_out[("R", "PCA")]
    dy[IX["V_lsca_pc"]] = q_lsca - q_out[("L", "SCA")]
    dy[IX["V_rsca_pc"]] = q_rsca - q_out[("R", "SCA")]
    dy[IX["V_pc"]] = q_to_pc - q_pc
    dy[IX["V_cc"]] = q_pc - q_cc
    dy[IX["V_vc"]] = q_cc - q_vc

    dy[IX["Q_ao"]] = (p["ao"] - p["aa"] - sys["R_ao"] * y[IX["Q_ao"]]) / sys["L_ao"]
    dy[IX["Q_aa"]] = (p["aa"] - p["ars"] - sys["R_aa"] * y[IX["Q_aa"]]) / sys["L_aa"]
    dy[IX["Q_ars"]] = (p["ars"] - p["cs"] - sys["R_ars"] * y[IX["Q_ars"]]) / sys["L_ars"]
    dy[IX["Q_ap"]] = (p["ap"] - p["arp"] - sys["R_ap"] * y[IX["Q_ap"]]) / sys["L_ap"]
    dy[IX["Q_arp"]] = (p["arp"] - p["vp"] - sys["R_arp"] * y[IX["Q_arp"]]) / sys["L_arp"]
    dy[IX["Q_lica"]] = (p["aa"] - p["loa"] - r_ica_l * y[IX["Q_lica"]]) / cow_l["ICA"]
    dy[IX["Q_rica"]] = (p["aa"] - p["roa"] - r_ica_r * y[IX["Q_rica"]]) / cow_l["ICA"]
    dy[IX["Q_lva"]] = (p["aa"] - p["ba"] - r_va * y[IX["Q_lva"]]) / cow_l["VA"]
    dy[IX["Q_rva"]] = (p["aa"] - p["ba"] - r_va * y[IX["Q_rva"]]) / cow_l["VA"]
    return dy


def simulate(cfg: RegionalConfig):
    y0 = initial_state(cfg)
    sol = solve_ivp(
        fun=lambda t, y: rhs(t, y, cfg),
        t_span=(0.0, cfg.t_end),
        y0=y0,
        method="BDF",
        rtol=cfg.rtol,
        atol=cfg.atol,
        max_step=cfg.max_step,
        dense_output=True,
    )
    if not sol.success:
        raise RuntimeError(f"integration failed: {sol.message}")
    return sol


def cycle_metrics(sol, cfg: RegionalConfig, t_end: float | None = None) -> dict:
    """Mean values over the last complete cardiac cycle ending at t_end."""
    t_end = cfg.t_end if t_end is None else t_end
    case = cfg.case()
    sys = case["SYS"]
    beds = bed_parameters(cfg)
    t0 = t_end - case["T"]
    left = int(cfg.left_stage)
    right = int(cfg.right_stage)
    post = cfg.resolved_posterior()
    ts = np.linspace(t0, t1 := t_end, 400)

    pao = []
    q_av = []
    series = {k: [] for k in (
        "lica", "rica", "lva", "rva", "ba",
        "lmca", "rmca", "laca2", "raca2", "lpca2", "rpca2",
        "loa", "roa", "lacha", "racha", "lsca", "rsca",
        "laca_t", "raca_t", "lmca_t", "rmca_t", "lpca_t", "rpca_t", "lsca_t", "rsca_t",
        "lam", "ram", "lmp", "rmp", "aa", "pp", "pc",
    )}
    vol_sum = []
    for t in ts:
        y = sol.sol(t)
        p = _pressures(y, cfg, t)
        pao.append(p["ao"])
        q_av.append(diode(p["lv"], p["ao"], sys["R_av"]))
        series["lica"].append(y[IX["Q_lica"]])
        series["rica"].append(y[IX["Q_rica"]])
        series["lva"].append(y[IX["Q_lva"]])
        series["rva"].append(y[IX["Q_rva"]])
        series["ba"].append((p["ba"] - p["pca"]) / _r(case, "BA", post))
        series["lmca"].append((p["lmca"] - p["V_lmca_pc"]) / _r(case, "MCA", left))
        series["rmca"].append((p["rmca"] - p["V_rmca_pc"]) / _r(case, "MCA", right))
        series["laca2"].append((p["laca2"] - p["V_laca_pc"]) / _r(case, "ACA2", left))
        series["raca2"].append((p["raca2"] - p["V_raca_pc"]) / _r(case, "ACA2", right))
        series["lpca2"].append((p["lpca2"] - p["V_lpca_pc"]) / _r(case, "PCA2", post))
        series["rpca2"].append((p["rpca2"] - p["V_rpca_pc"]) / _r(case, "PCA2", post))
        series["loa"].append((p["loa"] - p["V_lmca_pc"]) / _r(case, "OA", left))
        series["roa"].append((p["roa"] - p["V_rmca_pc"]) / _r(case, "OA", right))
        series["lacha"].append((p["lmca"] - p["V_lmca_pc"]) / _r(case, "ACHA", left))
        series["racha"].append((p["rmca"] - p["V_rmca_pc"]) / _r(case, "ACHA", right))
        series["lsca"].append((p["pca"] - p["V_lsca_pc"]) / _r(case, "SCA", post))
        series["rsca"].append((p["pca"] - p["V_rsca_pc"]) / _r(case, "SCA", post))
        r_couple = cfg.coupling_resistance()
        for key, name in PIAL.items():
            flow = (p[name] - p["pc"]) / r_couple
            series[f"{key[0].lower()}{key[1].lower()}_t"].append(flow)
        series["pc"].append((p["pc"] - p["cc"]) / (_r(case, "PC", 0) * cfg.pc_scale))
        if cfg.collaterals:
            series["lam"].append((p["V_laca_pc"] - p["V_lmca_pc"]) / URSINO_COLLATERAL_R["ACA_MCA"])
            series["ram"].append((p["V_raca_pc"] - p["V_rmca_pc"]) / URSINO_COLLATERAL_R["ACA_MCA"])
            series["lmp"].append((p["V_lmca_pc"] - p["V_lpca_pc"]) / URSINO_COLLATERAL_R["MCA_PCA"])
            series["rmp"].append((p["V_rmca_pc"] - p["V_rpca_pc"]) / URSINO_COLLATERAL_R["MCA_PCA"])
            series["aa"].append((p["V_laca_pc"] - p["V_raca_pc"]) / URSINO_COLLATERAL_R["ACA_ACA"])
            series["pp"].append((p["V_lpca_pc"] - p["V_rpca_pc"]) / URSINO_COLLATERAL_R["PCA_PCA"])
        else:
            for key in ("lam", "ram", "lmp", "rmp", "aa", "pp"):
                series[key].append(0.0)
        vol_sum.append(float(np.sum(y[:N_VOLUME])))

    def mean_ml_min(key: str) -> float:
        return float(np.mean(series[key])) * 60.0

    ica_l = mean_ml_min("lica")
    ica_r = mean_ml_min("rica")
    va = 0.5 * (mean_ml_min("lva") + mean_ml_min("rva"))
    metrics = {
        "SBP": float(np.max(pao)),
        "DBP": float(np.min(pao)),
        "CO_L_min": float(np.mean(q_av)) * 60.0 / 1000.0,
        "ICA_L": ica_l,
        "ICA_R": ica_r,
        "ICA_vessel": 0.5 * (ica_l + ica_r),
        "VA": va,
        "BA": mean_ml_min("ba"),
        "MCA_L": mean_ml_min("lmca"),
        "MCA_R": mean_ml_min("rmca"),
        "MCA": 0.5 * (mean_ml_min("lmca") + mean_ml_min("rmca")),
        "ACA_L": mean_ml_min("laca2"),
        "ACA_R": mean_ml_min("raca2"),
        "ACA": 0.5 * (mean_ml_min("laca2") + mean_ml_min("raca2")),
        "PCA_L": mean_ml_min("lpca2"),
        "PCA_R": mean_ml_min("rpca2"),
        "PCA": 0.5 * (mean_ml_min("lpca2") + mean_ml_min("rpca2")),
        "SCA_L": mean_ml_min("lsca"),
        "SCA_R": mean_ml_min("rsca"),
        "SCA": 0.5 * (mean_ml_min("lsca") + mean_ml_min("rsca")),
        "OA": 0.5 * (mean_ml_min("loa") + mean_ml_min("roa")),
        "ACHA": 0.5 * (mean_ml_min("lacha") + mean_ml_min("racha")),
        "ACA_tissue_L": mean_ml_min("laca_t"),
        "ACA_tissue_R": mean_ml_min("raca_t"),
        "MCA_tissue_L": mean_ml_min("lmca_t"),
        "MCA_tissue_R": mean_ml_min("rmca_t"),
        "PCA_tissue_L": mean_ml_min("lpca_t"),
        "PCA_tissue_R": mean_ml_min("rpca_t"),
        "SCA_tissue_L": mean_ml_min("lsca_t"),
        "SCA_tissue_R": mean_ml_min("rsca_t"),
        "ACA_tissue": mean_ml_min("laca_t") + mean_ml_min("raca_t"),
        "MCA_tissue": mean_ml_min("lmca_t") + mean_ml_min("rmca_t"),
        "PCA_tissue": mean_ml_min("lpca_t") + mean_ml_min("rpca_t"),
        "SCA_tissue": mean_ml_min("lsca_t") + mean_ml_min("rsca_t"),
        "PC": mean_ml_min("pc"),
        "CBF_2x_ICA_VA": ica_l + ica_r + mean_ml_min("lva") + mean_ml_min("rva"),
        "collateral_ACA_MCA_L": mean_ml_min("lam"),
        "collateral_ACA_MCA_R": mean_ml_min("ram"),
        "collateral_MCA_PCA_L": mean_ml_min("lmp"),
        "collateral_MCA_PCA_R": mean_ml_min("rmp"),
        "collateral_ACA_ACA": mean_ml_min("aa"),
        "collateral_PCA_PCA": mean_ml_min("pp"),
        "volume_sum": float(np.mean(vol_sum)),
        "volume_drift": float(vol_sum[-1] - vol_sum[0]),
        "left_stage": left,
        "right_stage": right,
        "posterior_stage": post,
        "collaterals": cfg.collaterals,
        "pc_scale": cfg.pc_scale,
    }
    metrics["mass_balance_PC_minus_inflow"] = metrics["PC"] - metrics["CBF_2x_ICA_VA"]
    return metrics
