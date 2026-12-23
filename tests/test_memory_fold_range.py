"""How far a fold is followed in search of its cusp (construct._follow_fold, construct.cancel_asymmetry).

A fold used to be followed until the second parameter had changed by 4 max(|p0|, 1). Both detunings of the spin ensemble
in a cavity start at zero, and the two folds of its drive meet at a detuning of 6.62 of the cavity or 13.25 of the spins.
From the upper fold, whose quadratic coefficient has hardly changed at 4, the cusp was missed or found according to
rounding, and from the lower fold rounding chose between the cusp and its mirror image at the negative detuning."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from fieldbridge.memory import analysis as an
from fieldbridge.memory import construct, spec

QUANTUM = Path(__file__).resolve().parents[1] / "examples" / "quantum" / "semiclassical"


def cubic(rate, bounds=None):
    """x' = h + r(p) x - x^3: folds at h = -+2 (r/3)^(3/2), which meet at the cusp h = 0 where r(p) = 0."""
    data = {"schema": "fieldbridge-memory/1", "kind": "equations", "name": "imperfect pitchfork with a rate r(p)",
            "question": "Where do its two folds meet?", "assumptions": ["normal form"],
            "provenance": {"source": "S. H. Strogatz, Nonlinear Dynamics and Chaos (Addison-Wesley, 1994), section 3.6"},
            "carrier": {"kind": "euclid", "variables": ["x"], "scale": 1.0}, "parameters": {"h": 0.0, "p": 0.0},
            "drift": {"x": f"h + ({rate})*x - x**3"}, "control": {"name": "h", "range": [-1.0, 1.0]}, "material": ["p"],
            "noise": 0.01, "dt": 0.05}
    return spec.load({**data, "bounds": bounds} if bounds else data)


def fold(real, side, displacement=0.0):
    """The normal form at the fold of the upper (side = 1) or the lower branch at p = 0."""
    x = side * (1 / 3) ** 0.5
    return an.normal_form(real, np.array([x + displacement]), "h", x ** 3 - x)


@pytest.mark.parametrize("side", [1, -1])
@pytest.mark.parametrize("rate, cusp", [("1 - (p/20)**2", 20.0),              # mirror cusps at +-20: the positive one
                                        ("(1 - p/20)*(1 + p/30)", 20.0),      # cusps at 20 and -30: the nearer one
                                        ("(1 - p/30)*(1 + p/20)", -20.0),
                                        ("(1 - p/3)*(1 + p/20)", 3.0),        # one cusp within the first range
                                        ("1 - p/60", 60.0)])
def test_a_cusp_beyond_the_first_range_is_found_from_both_folds(rate, cusp, side):
    real = cubic(rate)
    for displacement in (0.0, 1e-10, -1e-10):
        out = construct.cancel_asymmetry(real, fold(real, side, displacement), "p")
        assert out["success"] and out["value"] == pytest.approx(cusp, abs=1e-4)
        assert out["control"] == pytest.approx(0.0, abs=1e-6)


def test_the_declared_bound_still_ends_the_fold():
    real = cubic("1 - p/20", bounds={"p": [-10, 10]})
    out = construct.cancel_asymmetry(real, fold(real, 1), "p")
    assert not out["success"]
    assert {s["bound"] for s in out["bounds_reached"]} == {-10.0, 10.0}
    assert out["cusp_beyond_bound"]["p"] == pytest.approx(20.0, abs=1e-4)
    # a cusp within the bounds and beyond the first range is found
    real = cubic("1 - p/20", bounds={"p": [-10, 30]})
    assert construct.cancel_asymmetry(real, fold(real, 1), "p")["value"] == pytest.approx(20.0, abs=1e-4)


def test_a_quadratic_coefficient_that_only_decays_is_no_cusp():
    """r = 1 / (1 + p^2): a2 falls as 1/p, to a hundredth of its start at p = 100, and the folds never meet."""
    real = cubic("1/(1 + p**2)")
    nf = fold(real, 1)
    assert construct._follow_fold(real, "h", "p", np.asarray(nf["state"]), nf["value"], 0.0, 1e-3) is None


@pytest.mark.parametrize("which", [0, 1])
@pytest.mark.parametrize("second, cusp", [("dc", 6.62269), ("ds", 13.24539)])
def test_the_cusp_of_the_spin_ensemble_is_found_from_both_folds(which, second, cusp):
    """The folds of the drive at eta = 0.157 and 0.345 merge at eta = 0.37278, dc = 6.6227 or ds = 13.2454, and at the
    mirror image of it. The stationary intensity has two folds along the drive up to dc = 6.6 and none at 6.65."""
    real = spec.load(QUANTUM / "spin_ensemble_cavity.json")
    saved = json.loads((QUANTUM / "survey" / "results" / "spin_ensemble_cavity.json").read_text(encoding="utf-8"))
    point = sorted((e["write_point"] for e in saved["completion"]["write_points"]), key=lambda p: p["eta"])[which]
    assert point["eta"] == pytest.approx([0.15701, 0.34483][which], abs=1e-4)
    q = np.asarray(point["state"], float)
    for seed in (None, 1):
        start = q if seed is None else q + 1e-10 * np.random.default_rng(seed).standard_normal(q.size)
        out = construct.cancel_asymmetry(real, an.normal_form(real, start, "eta", point["eta"]), second)
        assert out["success"] and out["value"] == pytest.approx(cusp, abs=1e-4)
        assert out["control"] == pytest.approx(0.37278, abs=1e-5)
