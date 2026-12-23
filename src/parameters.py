"""Published parameters for the Bozkurt & Bozkurt (2023) adult and child models.

Sources
-------
- Cardiac chambers: Supplementary Table S1, Bioengineering 2023, 10, 77.
- Systemic and pulmonary loop: Supplementary Table S2. Bracketed values are coarctation.
- Circle of Willis: Supplementary Table S3 (adult) and Table S4 (child).
- Activation functions: Bozkurt, PLoS ONE 2019, 14, e0224663, cited by the 2023 paper.
- Circuit topology: 2023 Figure 1, cross-checked against Appl. Sci. 2020, 10, 876, Figure 2.

The 2023 paper does not publish total blood volume. V_TOTAL_ML and CHILD_V_TOTAL_ML
are initialization assumptions, chosen only so that healthy aortic pressure and
cardiac output land near the published healthy values. They are not fitted to
cerebral flow or CVR targets. Coarctation keeps the same cohort volume.
"""

from __future__ import annotations

# Cardiac cycle, adult.
T = 0.8  # s, 75 bpm
T1 = 0.33 * T
T2 = 0.45 * T
TA = 0.8 * T
D_ATRIAL = 0.05 * T

# Table S1, adult.
LV = dict(A=1.0, B=0.0252, Ees=2.5, V0=15.0)
RV = dict(A=1.0, B=0.0252, Ees=1.0, V0=40.0)
LA = dict(Emax=0.3, Emin=0.2, V0=5.0)
RA = dict(Emax=0.3, Emin=0.2, V0=5.0)

# Table S2, adult, no coarctation. R in mmHg s/mL, C in mL/mmHg, L in mmHg s^2/mL.
SYS = dict(
    R_ao=0.01,
    C_ao=0.04,
    L_ao=1e-4,
    R_aa=0.05,
    C_aa=0.25,
    L_aa=1e-4,
    R_ars=0.75,
    C_ars=2.0,
    L_ars=1e-4,
    R_cs=0.24,
    C_cs=4.0,
    R_vs=0.10,
    C_vs=30.0,
    R_ap=0.02,
    C_ap=3.0,
    L_ap=1e-4,
    R_arp=0.10,
    C_arp=6.0,
    L_arp=1e-4,
    R_vp=0.10,
    C_vp=30.0,
    R_mv=0.0025,
    R_av=0.0025,
    R_tv=0.001,
    R_pv=0.001,
)

# Table S3 resistances by stage. Keys S0..S4. C and L are stage-invariant.
# Stage index: 0 healthy, 1..4 Suzuki stages.
COW_R = {
    "ICA": [1.74, 4.34, 6.26, 7.82, 60.82],
    "VA": [5.00, 5.00, 5.00, 5.00, 5.00],
    "BA": [6.47, 4.53, 6.47, 6.47, 0.65],
    "ACA1": [9.76, 9.76, 5.85, 97.61, 117.13],
    "ACA2": [4.18, 4.18, 4.18, 4.18, 6.27],
    "ACHA": [38.89, 38.89, 38.89, 38.89, 38.89],
    "ACOA": [53.57, 53.57, 53.73, 53.57, 53.57],
    "MCA": [8.94, 8.94, 13.41, 13.41, 1.79],
    "PCA1": [0.82, 0.82, 0.33, 0.16, 8.21],
    "PCA2": [3.88, 3.88, 1.55, 0.77, 11.63],
    "PCOA": [321.43, 321.43, 257.14, 257.14, 128.57],
    "SCA": [7.14, 7.14, 7.14, 7.14, 28.57],
    "OA": [125.00, 125.00, 125.00, 125.00, 125.00],
    # Table S3 row labeled "R". Figure 1 labels this Rl / Rr, between the
    # ophthalmic takeoff node and the intracranial ICA node.
    "R_LINK": [0.018, 0.018, 0.018, 0.018, 0.018],
    "PC": [3.60, 3.60, 3.60, 3.60, 3.60],
    "CC": [0.10, 0.10, 0.10, 0.10, 0.10],
    "VC": [0.10, 0.10, 0.10, 0.10, 0.10],
}

COW_C = {
    "BA": 1e-3,
    "PCA1": 1e-3,
    "ACA2": 1e-3,
    "MCA": 1e-3,
    "PCA2": 1e-3,
    "OA": 1e-3,
    "PC": 0.50,
    "CC": 2.00,
    "VC": 6.00,
}

COW_L = {
    "ICA": 1e-4,
    "VA": 1e-4,
}

# Unpublished in 2023. Initialization only; see module docstring.
# Chosen so healthy adult SBP/DBP/CO sit near Table 1 (119/78 mmHg, 5.06 L/min).
# Not fitted to CBF or CVR.
V_TOTAL_ML = 2200.0

# Table 1, adult, no coarctation. Flows are unilateral means in mL/min, CBF is total.
TABLE1 = {
    0: dict(SBP=119, DBP=78, CO=5.06, CBF=724, ICA=278, VA=84, BA=168, ACA=91, MCA=141, PCA=50),
    1: dict(SBP=119, DBP=79, CO=5.05, CBF=676, ICA=222, VA=117, BA=233, ACA=72, MCA=113, PCA=70),
    2: dict(SBP=120, DBP=79, CO=5.04, CBF=627, ICA=200, VA=113, BA=227, ACA=95, MCA=71, PCA=89),
    3: dict(SBP=121, DBP=80, CO=5.03, CBF=571, ICA=154, VA=131, BA=263, ACA=12, MCA=94, PCA=116),
    4: dict(SBP=123, DBP=82, CO=5.01, CBF=444, ICA=49, VA=173, BA=346, ACA=0.77, MCA=53, PCA=104),
}

# Previous lost-run audit numbers, retained only for comparison after reimplementation.
PREVIOUS_AUDIT_PC = {0: 751, 1: 712, 2: 664, 3: 596, 4: 507}

# Table S1, child. Cycle length 0.75 s, 80 bpm.
CHILD_T = 0.75
CHILD_LV = dict(A=1.0, B=0.024, Ees=3.5, V0=10.0)
CHILD_RV = dict(A=1.0, B=0.024, Ees=1.4, V0=25.0)
CHILD_LA = dict(Emax=0.4, Emin=0.2, V0=5.0)
CHILD_RA = dict(Emax=0.4, Emin=0.2, V0=5.0)

# Table S2, child, no coarctation.
CHILD_SYS = dict(
    R_ao=0.02,
    C_ao=0.10,
    L_ao=1e-5,
    R_aa=0.05,
    C_aa=0.20,
    L_aa=1e-5,
    R_ars=0.75,
    C_ars=1.1,
    L_ars=1e-5,
    R_cs=0.24,
    C_cs=2.0,
    R_vs=0.12,
    C_vs=17.0,
    R_ap=0.02,
    C_ap=2.2,
    L_ap=1e-5,
    R_arp=0.10,
    C_arp=3.4,
    L_arp=1e-5,
    R_vp=0.12,
    C_vp=17.0,
    R_mv=0.0025,
    R_av=0.0025,
    R_tv=0.001,
    R_pv=0.001,
)

# Table S4 resistances by stage.
CHILD_COW_R = {
    "ICA": [0.96, 2.39, 4.97, 5.93, 47.78],
    "VA": [2.75, 2.75, 2.75, 2.75, 2.75],
    "BA": [3.56, 2.49, 3.56, 3.56, 1.78],
    "ACA1": [5.37, 5.37, 3.22, 53.68, 75.16],
    "ACA2": [2.30, 2.30, 2.30, 2.30, 3.45],
    "ACHA": [21.39, 21.39, 21.39, 21.39, 21.39],
    "ACOA": [29.46, 29.46, 29.46, 29.46, 29.46],
    "MCA": [4.92, 4.92, 6.39, 6.39, 3.93],
    "PCA1": [0.45, 0.45, 0.18, 0.14, 6.78],
    "PCA2": [2.13, 2.13, 0.85, 0.63, 10.66],
    "PCOA": [176.79, 176.79, 141.43, 141.43, 70.71],
    "SCA": [3.93, 3.93, 3.93, 3.93, 3.93],
    "OA": [68.75, 68.75, 68.75, 68.75, 68.75],
    "R_LINK": [0.0098, 0.0098, 0.0098, 0.0098, 0.0098],
    "PC": [1.98, 1.98, 1.98, 1.98, 1.98],
    "CC": [0.055, 0.055, 0.055, 0.055, 0.055],
    "VC": [0.055, 0.055, 0.055, 0.055, 0.055],
}

CHILD_COW_C = {
    "BA": 6e-4,
    "PCA1": 6e-4,
    "ACA2": 6e-4,
    "MCA": 6e-4,
    "PCA2": 6e-4,
    "OA": 6e-4,
    "PC": 0.10,
    "CC": 0.70,
    "VC": 2.20,
}

CHILD_COW_L = {
    "ICA": 1e-5,
    "VA": 1e-5,
}

# Table S2 brackets: coarctation lowers aortic, aortic-arch, and arteriolar
# compliance and raises systemic arteriolar resistance.
COARCTATION = {
    "adult": dict(C_ao=0.02, C_aa=0.12, R_ars=1.20, C_ars=0.7),
    "child": dict(C_ao=0.008, C_aa=0.08, R_ars=1.25, C_ars=0.6),
}

# Unpublished in 2023. Initialization only.
# Chosen so healthy child SBP/DBP/CO sit near Table 1 (102/58 mmHg, 4.60 L/min).
# Not fitted to CBF. The same volume is used for child coarctation.
CHILD_V_TOTAL_ML = 1000.0

TABLE1_CHILD = {
    0: dict(SBP=102, DBP=58, CO=4.60, CBF=1072, ICA=412, VA=124, BA=249, ACA=134, MCA=209, PCA=73),
    1: dict(SBP=103, DBP=58, CO=4.59, CBF=1007, ICA=330, VA=174, BA=347, ACA=108, MCA=168, PCA=104),
    2: dict(SBP=105, DBP=60, CO=4.57, CBF=892, ICA=263, VA=183, BA=366, ACA=118, MCA=102, PCA=144),
    3: dict(SBP=106, DBP=61, CO=4.56, CBF=831, ICA=212, VA=203, BA=406, ACA=16, MCA=137, PCA=169),
    4: dict(SBP=110, DBP=65, CO=4.50, CBF=537, ICA=58, VA=210, BA=420, ACA=2.69, MCA=54, PCA=103),
}

TABLE1_COA_ADULT = {
    0: dict(SBP=147, DBP=84, CO=4.79, CBF=926, ICA=356, VA=107, BA=215, ACA=116, MCA=181, PCA=63),
    1: dict(SBP=148, DBP=84, CO=4.78, CBF=867, ICA=284, VA=149, BA=299, ACA=93, MCA=145, PCA=89),
    2: dict(SBP=150, DBP=85, CO=4.76, CBF=806, ICA=257, VA=146, BA=291, ACA=121, MCA=91, PCA=115),
    3: dict(SBP=151, DBP=86, CO=4.75, CBF=735, ICA=198, VA=169, BA=339, ACA=16, MCA=122, PCA=149),
    4: dict(SBP=154, DBP=89, CO=4.71, CBF=576, ICA=63, VA=225, BA=449, ACA=0.99, MCA=69, PCA=134),
}

TABLE1_COA_CHILD = {
    0: dict(SBP=133, DBP=64, CO=4.58, CBF=1421, ICA=546, VA=165, BA=330, ACA=178, MCA=278, PCA=97),
    1: dict(SBP=135, DBP=66, CO=4.56, CBF=1341, ICA=439, VA=231, BA=462, ACA=144, MCA=224, PCA=138),
    2: dict(SBP=138, DBP=68, CO=4.53, CBF=1197, ICA=353, VA=246, BA=491, ACA=158, MCA=137, PCA=194),
    3: dict(SBP=139, DBP=69, CO=4.52, CBF=1121, ICA=286, VA=274, BA=548, ACA=21, MCA=185, PCA=228),
    4: dict(SBP=147, DBP=76, CO=4.44, CBF=741, ICA=81, VA=290, BA=579, ACA=3.71, MCA=74, PCA=142),
}


def get_case(cohort: str = "adult", coarctation: bool = False) -> dict:
    if cohort not in ("adult", "child"):
        raise ValueError(f"unknown cohort: {cohort}")
    if cohort == "adult":
        case = dict(
            cohort="adult",
            T=T,
            LV=LV,
            RV=RV,
            LA=LA,
            RA=RA,
            SYS=dict(SYS),
            COW_R=COW_R,
            COW_C=COW_C,
            COW_L=COW_L,
            v_total=V_TOTAL_ML,
        )
    else:
        case = dict(
            cohort="child",
            T=CHILD_T,
            LV=CHILD_LV,
            RV=CHILD_RV,
            LA=CHILD_LA,
            RA=CHILD_RA,
            SYS=dict(CHILD_SYS),
            COW_R=CHILD_COW_R,
            COW_C=CHILD_COW_C,
            COW_L=CHILD_COW_L,
            v_total=CHILD_V_TOTAL_ML,
        )
    case["T1"] = 0.33 * case["T"]
    case["T2"] = 0.45 * case["T"]
    case["TA"] = 0.8 * case["T"]
    case["D_ATRIAL"] = 0.05 * case["T"]
    case["coarctation"] = coarctation
    if coarctation:
        case["SYS"].update(COARCTATION[cohort])
    return case


# Unilateral healthy flows from the reproduction model, last cardiac cycle.
# MCA territory adds OA and ACHA to MCA, because those ICA branches empty into
# the ipsilateral MCA pial bed in the regional extension. These flows split the
# published pial resistance and compliance. They are not fitted to CVR.
ADULT_HEALTHY_UNILATERAL_FLOW = {
    "MCA": 141.07738749272045,
    "ACA": 90.47583977649688,
    "PCA": 52.748528950194576,
    "SCA": 34.34494240933485,
    "OA": 10.128341462347548,
    "ACHA": 32.43143783357448,
}
CHILD_HEALTHY_UNILATERAL_FLOW = {
    "MCA": 209.0242725204156,
    "ACA": 134.08223627487232,
    "PCA": 78.3294985855029,
    "SCA": 50.86417143982183,
    "OA": 15.014992651589193,
    "ACHA": 48.0705400630523,
}

# Distal anastomosis resistances, mmHg s/mL.
# Source: Anselmino et al., Sci Rep 2016, supplementary Table S2, which restates
# the Ursino & Giannessi 2010 circuit (Ann Biomed Eng 38:955-974).
# Rcam: ACA-MCA, each side. Rcpm: MCA-PCA, each side.
# Rcaa: left ACA-right ACA. Rcpp: left PCA-right PCA.
# The table has no direct ACA-PCA resistor. ACA-PCA exchange uses the MCA path
# and the arterial communicating arteries.
URSINO_COLLATERAL_R = {
    "ACA_MCA": 105.0,
    "MCA_PCA": 120.0,
    "ACA_ACA": 22.0,
    "PCA_PCA": 75.0,
}


def healthy_territory_flow(cohort: str = "adult") -> dict:
    src = ADULT_HEALTHY_UNILATERAL_FLOW if cohort == "adult" else CHILD_HEALTHY_UNILATERAL_FLOW
    if cohort not in ("adult", "child"):
        raise ValueError(f"unknown cohort: {cohort}")
    return {
        "MCA": src["MCA"] + src["OA"] + src["ACHA"],
        "ACA": src["ACA"],
        "PCA": src["PCA"],
        "SCA": src["SCA"],
    }


def table1_for(cohort: str = "adult", coarctation: bool = False) -> dict:
    if cohort == "adult" and not coarctation:
        return TABLE1
    if cohort == "child" and not coarctation:
        return TABLE1_CHILD
    if cohort == "adult" and coarctation:
        return TABLE1_COA_ADULT
    if cohort == "child" and coarctation:
        return TABLE1_COA_CHILD
    raise ValueError(f"unknown case: {cohort}, coarctation={coarctation}")
