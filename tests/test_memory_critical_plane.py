"""The quadratic and cubic terms where several directions become critical together (analysis.critical_plane), and the noise
that the cubic term sets (completion.write_noise).

The reduction used to follow one critical direction and to solve for zero drift in every other one, the second critical
direction included, which does not relax. With a quadratic term the cubic coefficient then depended on the direction and
on rounding: the amplitude equation with the symmetry of a triangle read between -1 and -4.9 where the coefficient is -1,
and two mirror-image write points of the rf-SQUID triangle got noises that differed by a factor of 1.9. A cubic that
vanishes in every direction was not recognised, and the noise was set from the remainder of a fit."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pytest

from fieldbridge.memory import analysis as an
from fieldbridge.memory import completion, construct, spec

QUANTUM = Path(__file__).resolve().parents[1] / "examples" / "quantum" / "semiclassical"


def model(drift, parameters, control="g", variables=("x", "y"), noise=0.01):
    return spec.load({
        "schema": "fieldbridge-memory/1", "kind": "equations", "name": "amplitudes that become critical together",
        "question": "Which cubic coefficient sets the noise of the write?", "assumptions": ["amplitude equation"],
        "provenance": {"source": "M. Golubitsky, I. Stewart and D. G. Schaeffer, Singularities and Groups in "
                                 "Bifurcation Theory, Vol. II (Springer, 1988)"},
        "carrier": {"kind": "euclid", "variables": list(variables), "scale": 1.0}, "parameters": parameters,
        "drift": drift, "control": {"name": control, "range": [-0.5, 0.5]}, "noise": noise, "dt": 0.05})


def triangle(A):
    """z' = g z + A conj(z)^2 - |z|^2 z, the amplitude equation with the symmetry of a triangle: the quadratic
    coefficient varies as A cos(3 theta) and the cubic one is -1 in every direction."""
    return model({"x": "g*x + A*(x**2 - y**2) - x*(x**2 + y**2)", "y": "g*y - 2*A*x*y - y*(x**2 + y**2)"},
                 {"A": A, "g": 0.1})


@pytest.mark.parametrize("A", [0.0, 0.1, 0.3, 1.0])
def test_the_cubic_coefficient_of_a_triangle_is_the_same_for_every_displacement(A):
    real = triangle(A)
    for size, seed in ((0.0, 0), (1e-10, 0), (1e-10, 1), (1e-10, 6), (1e-9, 2), (1e-7, 3)):
        q = size * np.random.default_rng(seed).standard_normal(2)
        nf = an.normal_form(real, q, "g", 0.0)
        assert nf["critical_dimension"] == 2
        assert nf["a3"] == pytest.approx(-1.0, abs=1e-6), (size, seed)
        assert nf["critical_plane"]["cubic_range"] == pytest.approx([-1.0, -1.0], abs=1e-6)
        # the largest quadratic coefficient over the directions, not the one along the direction eig returns
        assert nf["a2"] == pytest.approx(A, abs=1e-5)


def test_the_relaxing_directions_are_eliminated_and_the_critical_ones_are_not():
    """A third variable u' = -u + |z|^2 + x y driven by the plane adds u z to the drift: on the slow manifold it gives
    c (|z|^2 + x y) z, so that the cubic coefficient is -1 + c (1 + sin(2 theta) / 2)."""
    real = model({"x": "g*x + A*(x**2 - y**2) - x*(x**2 + y**2) + c*u*x", "y": "g*y - 2*A*x*y - y*(x**2 + y**2) + c*u*y",
                  "u": "-u + x**2 + y**2 + x*y"}, {"A": 0.4, "c": 0.5, "g": 0.1}, variables=("x", "y", "u"))
    nf = an.normal_form(real, np.zeros(3), "g", 0.0)
    assert nf["critical_dimension"] == 2 and nf["critical_plane"]["covered"]
    assert nf["critical_plane"]["cubic_range"] == pytest.approx([-0.75, -0.25], abs=1e-7)
    assert nf["a3"] == pytest.approx(-0.75, abs=1e-7) and nf["a2"] == pytest.approx(0.4, abs=1e-7)


@pytest.mark.parametrize("n", [2, 3, 4])
def test_uncoupled_elements_keep_the_coefficient_of_one_element(n):
    """n equal pitchforks that do not act on each other: along (1, 1, ..) / sqrt(n) the coefficient is -1/n, and along one
    element -1. The noise is that of one pitchfork, whatever n and whatever the coordinates."""
    names = [f"x{i}" for i in range(n)]
    turn = np.linalg.qr(np.random.default_rng(n).standard_normal((n, n)))[0]
    rows = {0: np.eye(n), 1: turn}
    for M in rows.values():
        old = ["(" + " + ".join(f"({float(M[i, j])!r})*{names[j]}" for j in range(n)) + ")" for i in range(n)]
        drift = {names[j]: "g*" + names[j] + "".join(f" - ({float(M[i, j])!r})*{old[i]}**3" for i in range(n))
                 for j in range(n)}
        real = model(drift, {"g": 0.1}, variables=names)
        nf = an.normal_form(real, np.zeros(n), "g", 0.0)
        assert nf["critical_dimension"] == n
        assert nf["critical_plane"]["cubic_range"] == pytest.approx([-1.0, -1.0 / n], abs=1e-6)
        assert completion.write_noise(real, nf, 1.0, 0.02, 0.05)[0] == pytest.approx(1e-3, rel=1e-6)


def test_a_drift_without_a_power_series_is_fitted_on_the_same_plane():
    """abs(x) y^4 vanishes at the write point to fifth order but has no power series there."""
    real = model({"x": "g*x + A*(x**2 - y**2) - x*(x**2 + y**2) + abs(x)*y**4", "y": "g*y - 2*A*x*y - y*(x**2 + y**2)"},
                 {"A": 0.3, "g": 0.1})
    nf = an.normal_form(real, np.zeros(2), "g", 0.0)
    assert not nf["critical_plane"]["covered"] and "abs" in nf["critical_plane"]["reason"]
    assert nf["a3"] == pytest.approx(-1.0, abs=2e-2) and nf["a2"] == pytest.approx(0.3, abs=1e-3)


def _saved_points(name):
    """The write points of the saved survey, where the model and the control value are those of the results."""
    real = spec.load(QUANTUM / f"{name}.json")
    saved = json.loads((QUANTUM / "survey" / "results" / f"{name}.json").read_text(encoding="utf-8"))
    points = [e["write_point"] for e in saved["completion"]["write_points"]]
    return real, [(np.asarray(p["state"], float), float(p[real.control])) for p in points]


def _noise(real, nf, rate=0.02, gamma=0.05):
    _, L = completion.critical_space(real, nf, nf["critical_dimension"])
    return completion.write_noise(real, nf, float(np.mean(np.diag(L.T @ L))), rate, gamma)


@pytest.mark.parametrize("name, value, cubic, noise", [("rfsquid_triangle", 1.17652, 0.59099, 3.384e-4),
                                                       ("cim_triangle", 0.7, 2.5, 4.0e-4),
                                                       ("kpo_triangle", 2.30489, -67.5, 1.4815e-6)])
def test_mirror_image_write_points_of_a_triangle_get_the_same_noise(name, value, cubic, noise):
    real, points = _saved_points(name)
    pair = [(q, v) for q, v in points if abs(v - value) < 1e-3]
    assert len(pair) == 2
    for q, v in pair:
        for d in (0.0, 1e-10):
            nf = an.normal_form(real, q + d * np.random.default_rng(4).standard_normal(q.size), real.control, v)
            assert nf["critical_dimension"] == 2 and nf["a3"] == pytest.approx(cubic, rel=1e-4)
            assert nf["a2"] > 0.1   # the quadratic term that made the old coefficient depend on the direction
            D, rule = _noise(real, nf)
            assert rule == "Gamma = 0.05" and D == pytest.approx(noise, rel=1e-3)


def test_the_vanishing_cubic_of_the_parametric_oscillator_triangle_is_recognised():
    """At p = 0.5 the detuning of the critical modes, Delta + J, is zero: the Kerr term rotates the amplitude and does not
    saturate it, and the leading term is of order 5. It is compared here with the drift at one small amplitude, the
    relaxing directions solved for. The noise is the material's, as for a vanishing cubic of one direction."""
    real, points = _saved_points("kpo_triangle")
    q, v = next((q, v) for q, v in points if abs(v - 0.5) < 1e-3)
    nf = an.normal_form(real, q, real.control, v)
    plane = nf["critical_plane"]
    assert nf["critical_dimension"] == 2 and plane["cubic_vanishes"] and nf["a3"] == 0.0
    assert nf["leading_term"]["order"] == 5
    assert "the cubic term vanishes in every direction" in nf["kind"]
    R, L = completion.critical_space(real, nf, 2)
    s, values = 0.02, []
    for th in np.linspace(0, np.pi, 24, endpoint=False):
        c = np.array([np.cos(th), np.sin(th)])
        f, transverse = an._slow_manifold_drift(real, q, R @ c, L @ c, np.array([-s, s]), {real.control: v}, plane=(R, L))
        assert transverse < 1e-6
        linear = float((L @ c) @ an.jacobian(real, q, {real.control: v}) @ (R @ c))
        values.append((0.5 * (f[1] - f[0]) - linear * s) / s ** 5)
    assert nf["leading_term"]["coefficient"] == pytest.approx(min(values), rel=0.02)
    assert _noise(real, nf) == (real.noise, "material noise")
    ob = construct.obstruction(nf)
    assert ob["degenerate"] and "vanishing cubic (leading term of order 5)" in ob["terms"]
    assert completion.completion_kind(nf, ob) == "critical space"


def test_a_vanishing_cubic_beside_a_quadratic_term_sets_no_noise_ratio():
    real = model({"x": "g*x + A*(x**2 - y**2) - x*(x**2 + y**2)**2", "y": "g*y - 2*A*x*y - y*(x**2 + y**2)**2"},
                 {"A": 0.3, "g": 0.1}, noise=0.007)
    nf = an.normal_form(real, np.zeros(2), "g", 0.0)
    assert nf["critical_plane"]["cubic_vanishes"] and nf["a2"] == pytest.approx(0.3, abs=1e-9)
    assert completion.write_noise(real, nf, 1.0, 0.02, 0.05) == (0.007, "material noise")


def test_the_law_reports_the_noise_ratio_and_the_size_of_the_quadratic_term():
    """q = a2 / (|a3|^(1/2) r^(1/4)); the write of the square model has no quadratic term."""
    rate = 0.02
    real = model({"x": "g*x + A*(x**2 - y**2) - x*(x**2 + y**2)", "y": "g*y - 2*A*x*y - y*(x**2 + y**2)"},
                 {"A": 0.1, "g": 0.1})
    nf = an.normal_form(real, np.zeros(2), "g", 0.0)
    law = completion.law_at(real, nf, np.random.default_rng(0), rate=rate, n_samples=200, certify=False)
    assert law["status"] == "derived" and law["noise"] == pytest.approx(0.05 * rate, rel=1e-6)
    assert law["noise_ratio"] == pytest.approx(0.05, rel=1e-6)
    assert law["quadratic_ratio"] == pytest.approx(0.1 / rate ** 0.25, rel=1e-6)


def test_one_critical_direction_is_reduced_as_before():
    """No critical plane where one direction is critical: the series along it holds the coefficients."""
    real = spec.load(QUANTUM / "cim_pair.json")
    ev = an.distinct_write_points(real, an.locate_writes(real, np.random.default_rng(0), n_starts=12))[0][0]
    nf = an.normal_form(real, ev["q"], real.control, ev["v"])
    assert nf["critical_dimension"] == 1 and "critical_plane" not in nf
    assert nf["series"]["covered"] and nf["a3"] == nf["series"]["coefficients"][3]


def test_the_growth_of_a_critical_plane_is_the_derivative_of_its_eigenvalues():
    """The signal and the idler of the non-degenerate parametric oscillator lose stability together at the pump drive
    Ein = 1. The pump amplitude Ein / 2 follows the drive, and both critical rates grow as Ein / 2. For a state displaced
    by a few 1e-6, as the search for write points returns it, the slope read along one direction of the plane was 0.118 or
    zero, according to the displacement."""
    real = spec.load(QUANTUM / "jpc_nondegenerate.json")
    branch = np.array([0, 0, 0, 0, 0.5, 0])
    d = 1e-4
    up, down = (np.sort(np.linalg.eigvals(an.jacobian(real, v * branch, {real.control: v})).real)[-2:]
                for v in (1 + d, 1 - d))
    assert (up - down) / (2 * d) == pytest.approx([0.5, 0.5], abs=1e-6)
    for shift in (np.zeros(6), 4e-6 * np.array([0, -1, 0, 1, 0, 0]), 4e-6 * np.array([1, 1, -1, 0, 0, 0])):
        nf = an.normal_form(real, branch + shift, real.control, 1.0)
        assert nf["critical_dimension"] == 2 and not nf.get("hopf")
        assert -nf["kappa_slope"] == pytest.approx(0.5, abs=1e-4) and nf["a3"] == pytest.approx(-0.25, abs=1e-4)
