"""0D lumped-parameter cardiovascular and Circle of Willis model.

Topology follows Bozkurt & Bozkurt 2023 Figure 1:
- Aortic arch feeds left/right ICA and left/right VA, in parallel with the systemic arterioles.
- Each ICA ends at an ophthalmic node. A small link resistor (Table S3 row R) connects
  that node to the intracranial ICA node. The ophthalmic artery runs from the ophthalmic
  node to the pial node.
- The intracranial ICA node feeds MCA, ACA1, ACHA, and PCOA.
- Vertebral arteries join at the basilar node. The basilar artery feeds the PCA origin,
  which feeds PCA1 and SCA.
- PCOA connects the intracranial ICA node to the PCA2 node.
- ACOA connects the left and right ACA2 nodes.
- Distal MCA, ACA2, PCA2, ACHA, SCA, and OA empty into one pial compartment, then
  cerebral capillaries and cerebral veins, which return to the systemic veins.

Valves are ideal diodes. Integration uses scipy BDF.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.integrate import solve_ivp

from parameters import get_case


def _cycle_time(t: float, period: float) -> float:
    return float(t % period)


def ventricular_activation(t: float, case: dict) -> float:
    tc = _cycle_time(t, case["T"])
    if tc < case["T1"]:
        return 0.5 * (1.0 - np.cos(np.pi * tc / case["T1"]))
    if tc < case["T2"]:
        return 0.5 * (1.0 + np.cos(np.pi * (tc - case["T1"]) / (case["T2"] - case["T1"])))
    return 0.0


def atrial_activation(t: float, case: dict) -> float:
    # Activation is delayed by D_ATRIAL relative to ventricular activation.
    tc = _cycle_time(t - case["D_ATRIAL"], case["T"])
    if tc < case["TA"]:
        return 0.0
    return 1.0 - np.cos(2.0 * np.pi * (tc - case["TA"]) / (case["T"] - case["TA"]))


def ventricular_pressure(volume: float, chamber: dict, t: float, case: dict) -> float:
    v = max(volume, 1e-6)
    active = chamber["Ees"] * (v - chamber["V0"]) * ventricular_activation(t, case)
    passive = chamber["A"] * (np.exp(chamber["B"] * (v - chamber["V0"])) - 1.0)
    return float(active + passive)


def atrial_pressure(volume: float, chamber: dict, t: float, case: dict) -> float:
    elastance = chamber["Emin"] + 0.5 * (chamber["Emax"] - chamber["Emin"]) * atrial_activation(t, case)
    return float(elastance * (volume - chamber["V0"]))


def diode(p_up: float, p_down: float, resistance: float) -> float:
    delta = p_up - p_down
    if delta <= 0.0:
        return 0.0
    return delta / resistance


# State vector layout.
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


@dataclass
class SimConfig:
    stage: int = 0
    t_end: float = 30.0
    rtol: float = 1e-3
    atol: float = 1e-6
    max_step: float = 1e-3
    pc_scale: float = 1.0
    collateral_r: float | None = None
    collateral_from_stage: int = 3
    v_total: float | None = None
    stenosis_scale: float = 1.0
    # If set, scales ICA and VA resistances. Used only as a documented sensitivity.
    inlet_scale: float = 1.0
    cohort: str = "adult"
    coarctation: bool = False
    extra: dict = field(default_factory=dict)

    def case(self) -> dict:
        return get_case(self.cohort, self.coarctation)

    def volume(self) -> float:
        return self.case()["v_total"] if self.v_total is None else self.v_total


def _r(case: dict, name: str, stage: int) -> float:
    return float(case["COW_R"][name][stage])


def initial_state(cfg: SimConfig) -> np.ndarray:
    case = cfg.case()
    sys = case["SYS"]
    cow_c = case["COW_C"]
    v_total = cfg.volume()
    y = np.zeros(N_STATE)
    # Distribute volume so the sum equals v_total. Venous beds hold most of it.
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
    # Remainder goes to systemic veins, the largest compliance.
    y[IX["V_vs"]] = sys["C_vs"] * 5.0
    assigned = float(np.sum(y[:25]))
    y[IX["V_vs"]] += v_total - assigned
    if y[IX["V_vs"]] <= 0.0:
        raise ValueError(f"v_total={v_total} is too small for the initial distribution")
    return y


def rhs(t: float, y: np.ndarray, cfg: SimConfig) -> np.ndarray:
    stage = cfg.stage
    case = cfg.case()
    sys = case["SYS"]
    cow_c = case["COW_C"]
    cow_l = case["COW_L"]
    p_la = atrial_pressure(y[IX["V_la"]], case["LA"], t, case)
    p_lv = ventricular_pressure(y[IX["V_lv"]], case["LV"], t, case)
    p_ra = atrial_pressure(y[IX["V_ra"]], case["RA"], t, case)
    p_rv = ventricular_pressure(y[IX["V_rv"]], case["RV"], t, case)

    p_ao = y[IX["V_ao"]] / sys["C_ao"]
    p_aa = y[IX["V_aa"]] / sys["C_aa"]
    p_ars = y[IX["V_ars"]] / sys["C_ars"]
    p_cs = y[IX["V_cs"]] / sys["C_cs"]
    p_vs = y[IX["V_vs"]] / sys["C_vs"]
    p_ap = y[IX["V_ap"]] / sys["C_ap"]
    p_arp = y[IX["V_arp"]] / sys["C_arp"]
    p_vp = y[IX["V_vp"]] / sys["C_vp"]

    p_loa = y[IX["V_loa"]] / cow_c["OA"]
    p_roa = y[IX["V_roa"]] / cow_c["OA"]
    p_lmca = y[IX["V_lmca"]] / cow_c["MCA"]
    p_rmca = y[IX["V_rmca"]] / cow_c["MCA"]
    p_laca2 = y[IX["V_laca2"]] / cow_c["ACA2"]
    p_raca2 = y[IX["V_raca2"]] / cow_c["ACA2"]
    p_ba = y[IX["V_ba"]] / cow_c["BA"]
    p_pca = y[IX["V_pca"]] / cow_c["PCA1"]
    p_lpca2 = y[IX["V_lpca2"]] / cow_c["PCA2"]
    p_rpca2 = y[IX["V_rpca2"]] / cow_c["PCA2"]
    p_pc = y[IX["V_pc"]] / cow_c["PC"]
    p_cc = y[IX["V_cc"]] / cow_c["CC"]
    p_vc = y[IX["V_vc"]] / cow_c["VC"]

    q_mv = diode(p_la, p_lv, sys["R_mv"])
    q_av = diode(p_lv, p_ao, sys["R_av"])
    q_tv = diode(p_ra, p_rv, sys["R_tv"])
    q_pv = diode(p_rv, p_ap, sys["R_pv"])

    # Figure 1: R_cs is capillary-to-vein, R_vs is vein-to-right-atrium.
    # R_ars is in series with L_ars between arterioles and capillaries.
    q_cs = (p_cs - p_vs) / sys["R_cs"]
    q_ra_in = (p_vs - p_ra) / sys["R_vs"]
    q_vp = (p_vp - p_la) / sys["R_vp"]

    r_link = _r(case, "R_LINK", stage)
    r_oa = _r(case, "OA", stage)
    r_mca = _r(case, "MCA", stage)
    r_aca1 = _r(case, "ACA1", stage)
    r_aca2 = _r(case, "ACA2", stage)
    r_acha = _r(case, "ACHA", stage)
    r_acoa = _r(case, "ACOA", stage)
    r_pca1 = _r(case, "PCA1", stage)
    r_pca2 = _r(case, "PCA2", stage)
    r_pcoa = _r(case, "PCOA", stage)
    r_sca = _r(case, "SCA", stage)
    r_ba = _r(case, "BA", stage)
    r_pc = _r(case, "PC", stage) * cfg.pc_scale
    r_cc = _r(case, "CC", stage)
    r_vc = _r(case, "VC", stage)

    # Stenotic segments stay at the stage resistance unless a sensitivity scale is set.
    if cfg.stenosis_scale != 1.0 and stage > 0:
        r_ica_base = _r(case, "ICA", 0)
        r_ica = r_ica_base + cfg.stenosis_scale * (_r(case, "ICA", stage) - r_ica_base)
    else:
        r_ica = _r(case, "ICA", stage) * cfg.inlet_scale
    r_va = _r(case, "VA", stage) * cfg.inlet_scale

    q_llink = (p_loa - p_lmca) / r_link
    q_rlink = (p_roa - p_rmca) / r_link
    q_loa = (p_loa - p_pc) / r_oa
    q_roa = (p_roa - p_pc) / r_oa
    q_lmca = (p_lmca - p_pc) / r_mca
    q_rmca = (p_rmca - p_pc) / r_mca
    q_laca1 = (p_lmca - p_laca2) / r_aca1
    q_raca1 = (p_rmca - p_raca2) / r_aca1
    q_laca2 = (p_laca2 - p_pc) / r_aca2
    q_raca2 = (p_raca2 - p_pc) / r_aca2
    q_lacha = (p_lmca - p_pc) / r_acha
    q_racha = (p_rmca - p_pc) / r_acha
    q_acoa = (p_laca2 - p_raca2) / r_acoa
    q_lpcoa = (p_lmca - p_lpca2) / r_pcoa
    q_rpcoa = (p_rmca - p_rpca2) / r_pcoa
    q_ba = (p_ba - p_pca) / r_ba
    q_lpca1 = (p_pca - p_lpca2) / r_pca1
    q_rpca1 = (p_pca - p_rpca2) / r_pca1
    q_lpca2 = (p_lpca2 - p_pc) / r_pca2
    q_rpca2 = (p_rpca2 - p_pc) / r_pca2
    q_lsca = (p_pca - p_pc) / r_sca
    q_rsca = (p_pca - p_pc) / r_sca

    q_lcoll = 0.0
    q_rcoll = 0.0
    if cfg.collateral_r is not None and stage >= cfg.collateral_from_stage:
        q_lcoll = (p_laca2 - p_lpca2) / cfg.collateral_r
        q_rcoll = (p_raca2 - p_rpca2) / cfg.collateral_r

    q_pc = (p_pc - p_cc) / r_pc
    q_cc = (p_cc - p_vc) / r_cc
    q_vc = (p_vc - p_vs) / r_vc

    dy = np.zeros(N_STATE)
    dy[IX["V_la"]] = q_vp - q_mv
    dy[IX["V_lv"]] = q_mv - q_av
    dy[IX["V_ra"]] = q_ra_in - q_tv
    dy[IX["V_rv"]] = q_tv - q_pv

    dy[IX["V_ao"]] = q_av - y[IX["Q_ao"]]
    dy[IX["V_aa"]] = y[IX["Q_ao"]] - y[IX["Q_aa"]] - y[IX["Q_lica"]] - y[IX["Q_rica"]] - y[IX["Q_lva"]] - y[IX["Q_rva"]]
    dy[IX["V_ars"]] = y[IX["Q_aa"]] - y[IX["Q_ars"]]
    # Lars sits between arteriolar compliance and capillary compliance in Figure 1.
    # The capillary inflow is Q_ars; R_ars is the arteriolar resistor in series with Lars.
    dy[IX["V_cs"]] = y[IX["Q_ars"]] - q_cs
    dy[IX["V_vs"]] = q_cs + q_vc - q_ra_in

    dy[IX["V_ap"]] = q_pv - y[IX["Q_ap"]]
    dy[IX["V_arp"]] = y[IX["Q_ap"]] - y[IX["Q_arp"]]
    dy[IX["V_vp"]] = y[IX["Q_arp"]] - q_vp

    dy[IX["V_loa"]] = y[IX["Q_lica"]] - q_llink - q_loa
    dy[IX["V_roa"]] = y[IX["Q_rica"]] - q_rlink - q_roa
    dy[IX["V_lmca"]] = q_llink - q_lmca - q_laca1 - q_lacha - q_lpcoa
    dy[IX["V_rmca"]] = q_rlink - q_rmca - q_raca1 - q_racha - q_rpcoa
    dy[IX["V_laca2"]] = q_laca1 - q_laca2 - q_acoa - q_lcoll
    dy[IX["V_raca2"]] = q_raca1 - q_raca2 + q_acoa - q_rcoll
    dy[IX["V_ba"]] = y[IX["Q_lva"]] + y[IX["Q_rva"]] - q_ba
    dy[IX["V_pca"]] = q_ba - q_lpca1 - q_rpca1 - q_lsca - q_rsca
    dy[IX["V_lpca2"]] = q_lpca1 + q_lpcoa - q_lpca2 + q_lcoll
    dy[IX["V_rpca2"]] = q_rpca1 + q_rpcoa - q_rpca2 + q_rcoll
    dy[IX["V_pc"]] = (
        q_loa
        + q_roa
        + q_lmca
        + q_rmca
        + q_laca2
        + q_raca2
        + q_lacha
        + q_racha
        + q_lpca2
        + q_rpca2
        + q_lsca
        + q_rsca
        - q_pc
    )
    dy[IX["V_cc"]] = q_pc - q_cc
    dy[IX["V_vc"]] = q_cc - q_vc

    dy[IX["Q_ao"]] = (p_ao - p_aa - sys["R_ao"] * y[IX["Q_ao"]]) / sys["L_ao"]
    dy[IX["Q_aa"]] = (p_aa - p_ars - sys["R_aa"] * y[IX["Q_aa"]]) / sys["L_aa"]
    dy[IX["Q_ars"]] = (p_ars - p_cs - sys["R_ars"] * y[IX["Q_ars"]]) / sys["L_ars"]
    dy[IX["Q_ap"]] = (p_ap - p_arp - sys["R_ap"] * y[IX["Q_ap"]]) / sys["L_ap"]
    dy[IX["Q_arp"]] = (p_arp - p_vp - sys["R_arp"] * y[IX["Q_arp"]]) / sys["L_arp"]
    dy[IX["Q_lica"]] = (p_aa - p_loa - r_ica * y[IX["Q_lica"]]) / cow_l["ICA"]
    dy[IX["Q_rica"]] = (p_aa - p_roa - r_ica * y[IX["Q_rica"]]) / cow_l["ICA"]
    dy[IX["Q_lva"]] = (p_aa - p_ba - r_va * y[IX["Q_lva"]]) / cow_l["VA"]
    dy[IX["Q_rva"]] = (p_aa - p_ba - r_va * y[IX["Q_rva"]]) / cow_l["VA"]
    return dy


def simulate(cfg: SimConfig):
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


def _mean_over(sol, t0: float, t1: float, getter, n: int = 400) -> float:
    ts = np.linspace(t0, t1, n)
    vals = np.array([getter(sol.sol(t), t) for t in ts])
    return float(np.mean(vals))


def cycle_metrics(sol, cfg: SimConfig, t_end: float | None = None) -> dict:
    """Mean values over the last complete cardiac cycle ending at t_end."""
    t_end = cfg.t_end if t_end is None else t_end
    t1 = t_end
    case = cfg.case()
    sys = case["SYS"]
    cow_c = case["COW_C"]
    t0 = t_end - case["T"]
    stage = cfg.stage

    def pressures(y, t):
        return {
            "p_ao": y[IX["V_ao"]] / sys["C_ao"],
            "p_lv": ventricular_pressure(y[IX["V_lv"]], case["LV"], t, case),
            "V_lv": y[IX["V_lv"]],
        }

    ts = np.linspace(t0, t1, 500)
    pao = []
    plv = []
    q_av = []
    flows = {k: [] for k in (
        "lica", "rica", "lva", "rva", "ba", "laca2", "raca2", "lmca", "rmca",
        "lpca2", "rpca2", "loa", "roa", "llink", "rlink", "pc", "vc",
        "lcoll", "rcoll", "laca1", "raca1", "lsca", "rsca",
    )}
    vol_sum = []
    for t in ts:
        y = sol.sol(t)
        pr = pressures(y, t)
        pao.append(pr["p_ao"])
        plv.append(pr["p_lv"])
        p_lv = pr["p_lv"]
        p_ao = pr["p_ao"]
        q_av.append(diode(p_lv, p_ao, sys["R_av"]))

        p_loa = y[IX["V_loa"]] / cow_c["OA"]
        p_roa = y[IX["V_roa"]] / cow_c["OA"]
        p_lmca = y[IX["V_lmca"]] / cow_c["MCA"]
        p_rmca = y[IX["V_rmca"]] / cow_c["MCA"]
        p_laca2 = y[IX["V_laca2"]] / cow_c["ACA2"]
        p_raca2 = y[IX["V_raca2"]] / cow_c["ACA2"]
        p_ba = y[IX["V_ba"]] / cow_c["BA"]
        p_pca = y[IX["V_pca"]] / cow_c["PCA1"]
        p_lpca2 = y[IX["V_lpca2"]] / cow_c["PCA2"]
        p_rpca2 = y[IX["V_rpca2"]] / cow_c["PCA2"]
        p_pc = y[IX["V_pc"]] / cow_c["PC"]
        p_cc = y[IX["V_cc"]] / cow_c["CC"]
        p_vc = y[IX["V_vc"]] / cow_c["VC"]
        p_vs = y[IX["V_vs"]] / sys["C_vs"]

        r_pc = _r(case, "PC", stage) * cfg.pc_scale
        flows["lica"].append(y[IX["Q_lica"]])
        flows["rica"].append(y[IX["Q_rica"]])
        flows["lva"].append(y[IX["Q_lva"]])
        flows["rva"].append(y[IX["Q_rva"]])
        flows["ba"].append((p_ba - p_pca) / _r(case, "BA", stage))
        flows["laca1"].append((p_lmca - p_laca2) / _r(case, "ACA1", stage))
        flows["raca1"].append((p_rmca - p_raca2) / _r(case, "ACA1", stage))
        flows["laca2"].append((p_laca2 - p_pc) / _r(case, "ACA2", stage))
        flows["raca2"].append((p_raca2 - p_pc) / _r(case, "ACA2", stage))
        flows["lmca"].append((p_lmca - p_pc) / _r(case, "MCA", stage))
        flows["rmca"].append((p_rmca - p_pc) / _r(case, "MCA", stage))
        flows["lpca2"].append((p_lpca2 - p_pc) / _r(case, "PCA2", stage))
        flows["rpca2"].append((p_rpca2 - p_pc) / _r(case, "PCA2", stage))
        flows["loa"].append((p_loa - p_pc) / _r(case, "OA", stage))
        flows["roa"].append((p_roa - p_pc) / _r(case, "OA", stage))
        flows["lsca"].append((p_pca - p_pc) / _r(case, "SCA", stage))
        flows["rsca"].append((p_pca - p_pc) / _r(case, "SCA", stage))
        flows["llink"].append((p_loa - p_lmca) / _r(case, "R_LINK", stage))
        flows["rlink"].append((p_roa - p_rmca) / _r(case, "R_LINK", stage))
        flows["pc"].append((p_pc - p_cc) / r_pc)
        flows["vc"].append((p_vc - p_vs) / _r(case, "VC", stage))
        if cfg.collateral_r is not None and stage >= cfg.collateral_from_stage:
            flows["lcoll"].append((p_laca2 - p_lpca2) / cfg.collateral_r)
            flows["rcoll"].append((p_raca2 - p_rpca2) / cfg.collateral_r)
        else:
            flows["lcoll"].append(0.0)
            flows["rcoll"].append(0.0)
        vol_sum.append(float(np.sum(y[:25])))

    def m(key):
        return float(np.mean(flows[key]))

    # Convert mL/s to mL/min.
    s = 60.0
    ica_vessel = 0.5 * (m("lica") + m("rica")) * s
    ica_cow = 0.5 * (m("llink") + m("rlink")) * s
    va = 0.5 * (m("lva") + m("rva")) * s
    oa = 0.5 * (m("loa") + m("roa")) * s
    metrics = {
        "SBP": float(np.max(pao)),
        "DBP": float(np.min(pao)),
        "LV_max": float(np.max(plv)),
        "CO_L_min": float(np.mean(q_av)) * s / 1000.0,
        "ICA_vessel": ica_vessel,
        "ICA_cow": ica_cow,
        "VA": va,
        "BA": m("ba") * s,
        "ACA": 0.5 * (m("laca2") + m("raca2")) * s,
        "ACA1": 0.5 * (m("laca1") + m("raca1")) * s,
        "MCA": 0.5 * (m("lmca") + m("rmca")) * s,
        "PCA": 0.5 * (m("lpca2") + m("rpca2")) * s,
        "SCA": 0.5 * (m("lsca") + m("rsca")) * s,
        "OA": oa,
        "PC": m("pc") * s,
        "VC": m("vc") * s,
        "CBF_2x_ICA_VA": 2.0 * (ica_vessel + va),
        "inflow_ICA_VA_OA": 2.0 * (ica_vessel + va),
        "collateral_L": m("lcoll") * s,
        "collateral_R": m("rcoll") * s,
        "volume_sum": float(np.mean(vol_sum)),
        "volume_drift": float(vol_sum[-1] - vol_sum[0]),
    }
    # Instantaneous ICA already includes OA, because OA leaves the ophthalmic node
    # downstream of the ICA inductor. PC should match 2*(ICA_vessel+VA) at steady state.
    metrics["mass_balance_PC_minus_inflow"] = metrics["PC"] - metrics["CBF_2x_ICA_VA"]
    return metrics


def last_cycle_series(sol, cfg: SimConfig, key_flow: str = "lica"):
    t1 = cfg.t_end
    t0 = t1 - cfg.case()["T"]
    ts = np.linspace(t0, t1, 200)
    # Only ICA/VA inductor flows are stored as states; others need reconstruction.
    if key_flow in ("lica", "rica", "lva", "rva"):
        ys = [sol.sol(t)[IX[f"Q_{key_flow}"]] * 60.0 for t in ts]
        return ts - t0, np.array(ys)
    raise KeyError(key_flow)
