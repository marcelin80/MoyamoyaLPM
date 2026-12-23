"""Clinical comparison indices. These do not set model parameters."""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from clinical_compare import collateral_index, hemisphere_flow, pial_flow


def test_santhumayor_index_uses_a2_plus_p2_difference():
    metrics = {
        "ACA_L": 10.0,
        "PCA_L": 40.0,
        "ACA_R": 80.0,
        "PCA_R": 50.0,
        "MCA_L": 20.0,
        "MCA_R": 100.0,
    }
    assert pial_flow(metrics, "L") == 50.0
    assert hemisphere_flow(metrics, "R") == 230.0
    assert collateral_index(metrics) == -80.0
