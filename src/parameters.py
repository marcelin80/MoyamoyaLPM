"""Published parameters for the Bozkurt & Bozkurt (2023) adult model.

Sources
-------
- Cardiac chambers: Supplementary Table S1, Bioengineering 2023, 10, 77.
- Systemic and pulmonary loop: Supplementary Table S2.
- Circle of Willis: Supplementary Table S3.
- Activation functions: Bozkurt, PLoS ONE 2019, 14, e0224663, cited by the 2023 paper.
- Circuit topology: 2023 Figure 1, cross-checked against Appl. Sci. 2020, 10, 876, Figure 2.

The 2023 paper does not publish total blood volume. V_TOTAL_ML is an initialization
assumption, chosen only so that healthy aortic pressure and cardiac output land near
the published healthy values. It is not fitted to cerebral flow or CVR targets.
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
