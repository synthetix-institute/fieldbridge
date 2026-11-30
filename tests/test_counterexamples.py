"""Counterexamples to general statements, kept as tests.

Each case is a small system on which a general rule fails or holds only under a condition. A test states what the
code must return on it. Two cases are marked as expected failures: they record a limit of the present search and turn
into errors when the limit is removed, so that the mark is then deleted.

  symmetry detector    a fast variable must not hide the broken reflection of a slow one; a reflection of one variable
                       of five must be found
  smallest completion  two hidden variables that enter through their sum and relax at one rate need one coordinate
  origin of a variable the acceptance of a correction must not depend on the origin of the retained variable
  counterpart          the balanced counterpart of a frustrated network is not unique, and its count of states varies
  extinction           the mean time to extinction is not set by the direct path when a state above is entered first
  capture              a lock that exists and is stable can coexist with a running state
  no steady state      a phase can stay locked on a network that has no steady state
  single removal       removing the growth term of the Hopf normal form alone gives two stable states above mu = 2
"""
from __future__ import annotations

import copy
import itertools
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from fieldbridge.memory import counterpart as cp
from fieldbridge.memory import hysterons as hy
from fieldbridge.memory import learning as L
from fieldbridge.memory import population, predict
from fieldbridge.memory import analysis as an
from fieldbridge.memory import spec as mspec

ROOT = Path(__file__).resolve().parents[1]


def equations(variables, drift, parameters=None, kind="euclid"):
    return mspec.load({"schema": "fieldbridge-memory/1", "name": "counterexample", "kind": "equations", "question": "test",
                       "provenance": {"kind": "authored verification example", "source": "test"}, "assumptions": ["none"],
                       "carrier": {"kind": kind, "variables": list(variables), "scale": 1},
                       "parameters": dict(parameters or {"k": 1.0}), "drift": dict(drift), "noise": 0})


def stable_equilibria(f, starts, tol=1e-9):
    """Isolated equilibria of a planar drift f(q) with both eigenvalues in the left half plane, from the given starts."""
    from scipy.optimize import fsolve
    found = []
    for q0 in starts:
        q, _info, ok, _msg = fsolve(f, q0, full_output=True, xtol=1e-13)
        if ok != 1 or np.max(np.abs(f(q))) > tol or any(np.linalg.norm(q - p) < 1e-6 for p in found):
            continue
        h = 1e-6
        J = np.array([(np.array(f(q + h * e)) - np.array(f(q - h * e))) / (2 * h) for e in np.eye(len(q))]).T
        if np.linalg.eigvals(J).real.max() < -1e-6:
            found.append(q)
    return found


# ------------------------------------------------------------------------------------------- symmetry detector
@pytest.mark.parametrize("rate", [1.0, 1e4, 1e8])
def test_a_fast_variable_does_not_hide_the_broken_reflection_of_a_slow_one(rate):
    # x -> -x is broken by the constant 0.1 at every state, whatever the rate of the second variable
    real = equations(["x", "y"], {"x": "-x**3 + 0.1", "y": "-k*y"}, {"k": rate})
    found = predict.symmetries(real, np.random.default_rng(79))
    assert not any(g.get("signs") == [-1, 1] for g in found), found
    assert any(g.get("signs") == [1, -1] for g in found), found      # y -> -y is exact and must still be found


def test_a_reflection_of_one_variable_of_five_is_found():
    real = equations(["x", "y", "z", "v", "w"], {"x": "-x", "y": "1 - 2*y", "z": "2 - 3*z", "v": "3 - 4*v", "w": "4 - 5*w"})
    found = predict.symmetries(real, np.random.default_rng(79))
    assert any(g.get("signs") == [-1, 1, 1, 1, 1] and g.get("permutation") == [0, 1, 2, 3, 4] for g in found), found
    assert len(found) == 1, found                                     # and no reflection of a driven variable


def test_an_exact_symmetry_survives_components_of_very_different_size():
    # the exchange of x and y with a third variable 1e8 times faster: the per-component comparison must keep it
    real = equations(["x", "y", "z"], {"x": "y - x**3", "y": "x - y**3", "z": "-k*z"}, {"k": 1e8})
    found = predict.symmetries(real, np.random.default_rng(3))
    assert any(g.get("permutation") == [1, 0, 2] and g.get("signs") == [1, 1, 1] for g in found), found


# ----------------------------------------------------------------------------------------- smallest completion
def sum_task():
    return {"schema": "fieldbridge-learning/1",
            "model": {"schema": "fieldbridge-memory/1", "name": "two hidden variables entering through their sum",
                      "kind": "equations", "question": "test",
                      "provenance": {"kind": "authored verification example", "source": "test"}, "assumptions": ["none"],
                      "carrier": {"kind": "euclid", "variables": ["x", "y", "z"], "scale": 1},
                      "parameters": {"a": 1, "b": 0.5, "c": 2}, "bounds": {"a": [0.1, 4], "c": [0.1, 4]},
                      "drift": {"x": "-a*x + b*(y + z)", "y": "-c*y", "z": "-c*z"}, "noise": 0},
            "coordinates": {"u": "x"}, "candidate_drift": {"u": "-a*u"},
            "development": [{"id": "d1", "initial": [0.2, 1, 0.3], "parameters": {}, "duration": 3},
                            {"id": "d2", "initial": [0.2, -0.7, 0.5], "parameters": {}, "duration": 3}],
            "withheld": [{"id": "w1", "initial": [0.1, 1.3, -0.4], "parameters": {"b": 0.8}, "duration": 4},
                         {"id": "w2", "initial": [-0.3, -0.9, 0.2], "parameters": {"c": 1.3}, "duration": 4}]}


def test_one_added_coordinate_closes_two_hidden_variables_that_enter_through_their_sum():
    one = {"coordinates": {"u": "x", "w": "y + z"}, "drift": {"u": "-a*u + b*w", "w": "-c*w"}}
    check = L.verify_identity(sum_task(), one)
    assert check["passed"] and [str(r) for r in check["residuals"]] == ["0", "0"]


@pytest.mark.xfail(strict=True, reason="the search proposes monomials of the source variables as added coordinates and "
                                       "cannot propose the sum y + z; it returns the two variables separately")
def test_the_search_returns_the_one_coordinate_that_suffices():
    report = L.learn(sum_task())
    assert report["status"] == "verified_extension"
    assert len(report["candidate"]["coordinates"]) == 2            # u and one added coordinate


# ---------------------------------------------------------------------------------------- origin of a variable
@pytest.mark.xfail(strict=True, reason="the error of a trajectory is divided by one plus the largest absolute value of "
                                       "the reference, which grows with the origin of the retained variable")
def test_the_acceptance_of_a_correction_does_not_depend_on_the_origin_of_the_retained_variable():
    task = json.loads((ROOT / "examples/learning/hidden_exchange.json").read_text())
    shifted = copy.deepcopy(task)
    shifted["coordinates"] = {"u": "x + 100000"}
    shifted["candidate_drift"] = {"u": "-a*(u - 100000)"}
    assert L.learn(task)["status"] == L.learn(shifted)["status"]


# ------------------------------------------------------------------------------------------------- counterpart
def test_the_minimal_counterparts_of_the_ten_element_network_differ_in_their_number_of_states():
    model = hy.from_spec(json.loads((ROOT / "examples/counterpart/frustrated_network.json").read_text()))
    couplings, drive = cp._edges(model)
    unsatisfied = {}
    for g in itertools.product((1, -1), repeat=model.n):
        bad_c, bad_d = cp._unsatisfied(np.array(g), couplings, drive)
        unsatisfied[g] = len(bad_c) + len(bad_d)
    least = min(unsatisfied.values())
    minimal = [g for g, f in unsatisfied.items() if f == least]
    assert least == cp.frustration(model)["F"] == 8 and len(minimal) == 18
    counts = Counter()
    for g in minimal:
        twin = cp.measure(cp.balanced_counterpart(model, np.array(g)))
        assert twin["return"]["failed"] == 0                         # every balanced counterpart returns
        counts[twin["count"]] += 1
    assert counts == {4: 5, 5: 7, 7: 6}
    network = cp.measure(model)
    assert network["count"] == 20 and network["return"] == {"tested": 425, "failed": 65}
    gains = sorted(np.log2(network["count"] / c) for c in counts)
    assert gains[0] == pytest.approx(1.5146, abs=1e-4) and gains[-1] == pytest.approx(2.3219, abs=1e-4)


# -------------------------------------------------------------------------------------------------- extinction
def test_the_mean_time_to_extinction_of_the_budworm_passes_through_the_outbreak_state():
    real = mspec.load(ROOT / "examples/memory/populations/spruce_budworm.json")
    report = population.escape(real)
    low = next(p for p in report["paths"] if p["extinction"])
    up = next(p for p in report["paths"] if abs(p["from"] - low["from"]) < 1e-9 and not p["extinction"])
    down = next(p for p in report["paths"] if p["from"] > 5 and not p["extinction"])
    assert low["rates"] == pytest.approx(0.58169, abs=1e-4)           # the action of the direct path
    assert up["rates"] < low["rates"]                                 # the outbreak state is entered first
    full = low["rates"] - up["rates"] + down["rates"]
    assert low["mean_time_exponent"] == pytest.approx(full, abs=1e-6) == pytest.approx(0.75908, abs=1e-4)
    # the exact chain: the slope of the logarithm of the mean time to extinction between two sizes
    b, d, upper = population._functions(real, None)
    t1, t2 = (population.log_exit_time(b, d, upper, N, low["from"], 0.0) for N in (1600, 3200))
    slope = (t2 - t1) / 1600
    assert abs(slope - low["mean_time_exponent"]) < 2e-3 and abs(slope - low["rates"]) > 0.15
    assert "mean time to extinction" in population.markdown(report)


def test_the_direct_path_sets_the_extinction_time_when_no_state_lies_above():
    real = mspec.load({"schema": mspec.SCHEMA, "question": "q", "assumptions": ["none"], "provenance": {"source": "s"},
                       "kind": "equations", "name": "epidemic", "carrier": {"kind": "euclid", "variables": ["x"]},
                       "parameters": {"R0": 1.5}, "drift": {"x": "R0*x*(1 - x) - x"}, "noise": 0.01,
                       "rates": {"birth": "R0*x*(1 - x)", "death": "x", "upper": "1", "scale": "hosts"}})
    low = next(p for p in population.escape(real)["paths"] if p["extinction"])
    assert low["mean_time_exponent"] == pytest.approx(low["rates"], abs=1e-12)
    assert "mean time to extinction" not in population.markdown(population.escape(real))


# ----------------------------------------------------------------------------------------------------- capture
def amount_phase(a, b, g, omega, h):
    return lambda t, q: [q[0] * (a - b * q[0] + g * np.cos(q[1])), omega - h * q[0]]


def outcomes(parameters):
    """Number of preparations whose phase stops, of 48: six amounts and eight phases."""
    f = amount_phase(*parameters)
    locked = 0
    for x0 in (0.15, 0.5, 1, 2, 4, 6):
        for j in range(8):
            sol = solve_ivp(f, (0, 600), (x0, j * np.pi / 4), rtol=1e-9, atol=1e-11, dense_output=True, method="DOP853")
            locked += abs(sol.sol(600)[1] - sol.sol(500)[1]) < 1e-3
    return locked


def test_a_stable_lock_inside_its_window_coexists_with_a_running_state():
    a, b, g, omega, h = 0.2, 0.05, 0.3, 1.0, 1.0
    assert abs(a - b * omega / h) < g                                 # inside the window of the lock
    # the lock exists and is stable: x* = omega/h, cos(phi*) = (b x* - a)/g, on the branch with sin(phi*) < 0
    x, c = omega / h, (b * omega / h - a) / g
    J = np.array([[-b * x, g * x * np.sqrt(1 - c * c)], [-h, 0.0]])
    assert np.linalg.eigvals(J).real.max() < 0
    locked = outcomes((a, b, g, omega, h))
    assert 0 < locked < 48                                            # both outcomes occur
    assert outcomes((1.0, 1.0, 0.5, 1.0, 1.0)) == 48                  # and here every preparation is captured


# --------------------------------------------------------------------------------------------- no steady state
def test_a_phase_stays_locked_on_a_network_that_has_no_steady_state():
    # two amounts on a stable cycle, a third amount gated by a phase whose rate it sets
    def f(t, q):
        u, v, x, phi = q
        R2 = u * u + v * v
        return [(1 - R2) * u - v, (1 - R2) * v + u, x * (2 * (R2 - 1) ** 2 + 1 - x + np.cos(phi)), 1 - x]
    # the first two equations have the single equilibrium u = v = 0, where dx/dt = x (3 - x + cos phi) > 0 at x = 1
    assert all(1.0 * (3 - 1.0 + np.cos(p)) > 0 for p in np.linspace(-np.pi, np.pi, 181))
    for start in ((1.0, 0.0, 1.0, -np.pi / 2), (0.3, 0.2, 0.7, -1.0), (1.4, -0.5, 1.3, -2.0)):
        q = solve_ivp(f, (0, 400), start, rtol=1e-10, atol=1e-12, method="DOP853").y[:, -1]
        assert abs(q[2] - 1) < 1e-6 and abs(q[3] + np.pi / 2) < 1e-6  # the amount and the phase are constant
        assert abs(np.hypot(q[0], q[1]) - 1) < 1e-6                   # while the other two amounts circulate


# ---------------------------------------------------------------------------------------------- single removal
@pytest.mark.parametrize("mu, stable", [(1.0, 0), (1.9, 0), (2.1, 2), (3.0, 2)])
def test_removing_the_growth_of_the_hopf_normal_form_alone_gives_two_stable_states_above_two(mu, stable):
    # dx/dt = mu x - y - x rho^2, dy/dt = mu y + x - y rho^2 with the term mu x removed
    f = lambda q: [-q[1] - q[0] * (q[0] ** 2 + q[1] ** 2), mu * q[1] + q[0] - q[1] * (q[0] ** 2 + q[1] ** 2)]
    starts = np.random.default_rng(0).uniform(-3, 3, (300, 2))
    assert len(stable_equilibria(f, starts)) == stable


# ------------------------------------------------------ the symmetry detector at the borders of its search (from mutants)
def signed(found):
    return {(tuple(g["permutation"]), tuple(g["signs"])) for g in found if "permutation" in g}


def test_four_variables_are_searched_with_every_sign_pattern_and_every_exchange():
    # x and w are both damped linearly and can be reflected, alone or together, and exchanged; y is driven, z^2 is even
    real = equations(["x", "y", "z", "w"], {"x": "-x", "y": "1 - 2*y", "z": "z**2", "w": "-w"})
    found = signed(predict.symmetries(real, np.random.default_rng(5)))
    same, swap = (0, 1, 2, 3), (3, 1, 2, 0)
    assert found == {(same, (-1, 1, 1, 1)), (same, (1, 1, 1, -1)), (same, (-1, 1, 1, -1)),
                     (swap, (1, 1, 1, 1)), (swap, (-1, 1, 1, 1)), (swap, (1, 1, 1, -1)), (swap, (-1, 1, 1, -1))}


def test_six_variables_are_still_searched_and_a_common_reflection_is_found_with_a_partial_one():
    odd = {v: f"-{v}**3" for v in "abcde"}
    real = equations(list("abcde") + ["f"], {**odd, "f": "1 - f"})
    found = signed(predict.symmetries(real, np.random.default_rng(5)))
    same = tuple(range(6))
    assert (same, (-1, -1, -1, -1, -1, 1)) in found and (same, (-1, 1, 1, 1, 1, 1)) in found
    assert (same, (-1,) * 6) not in found and not any(s[5] == -1 for _, s in found)   # the driven variable is never reflected
    assert ((1, 0, 2, 3, 4, 5), (1,) * 6) in found                                    # and the exchange of two equal variables is


def test_amounts_are_exchanged_and_never_reflected():
    real = equations(["x", "y"], {"x": "x*(1 - x - 2*y)", "y": "y*(1 - y - 2*x)"}, kind="orthant")
    assert signed(predict.symmetries(real, np.random.default_rng(5))) == {((1, 0), (1, 1))}


def test_a_phase_is_reflected_and_turned_by_half_a_period_only_where_the_drift_allows():
    one = predict.symmetries(equations(["phi"], {"phi": "-sin(phi)"}, kind="torus"), np.random.default_rng(5))
    assert signed(one) == {((0,), (-1,))} and not any("shift" in g for g in one)
    two = predict.symmetries(equations(["phi"], {"phi": "-sin(2*phi)"}, kind="torus"), np.random.default_rng(5))
    assert signed(two) == {((0,), (-1,))} and sum("shift" in g for g in two) == 1
    none = predict.symmetries(equations(["phi"], {"phi": "0.3 - sin(phi)"}, kind="torus"), np.random.default_rng(5))
    assert none == []


def test_the_tolerance_separates_a_symmetry_broken_at_one_part_in_a_million():
    exact_ = predict.symmetries(equations(["x", "y"], {"x": "-x**3", "y": "-y"}), np.random.default_rng(5))
    broken = predict.symmetries(equations(["x", "y"], {"x": "-x**3 + 1e-6", "y": "-y"}), np.random.default_rng(5))
    assert ((0, 1), (-1, 1)) in signed(exact_) and ((0, 1), (-1, 1)) not in signed(broken)
    assert ((0, 1), (1, -1)) in signed(broken)


# -------------------------------------------------------------------------------------------- zeros close to a fold
def test_a_stable_zero_and_the_unstable_zero_beside_it_are_two_zeros():
    # x - x^3 = c has, just below the fold at c = 2/(3 sqrt 3) = 0.3849, a stable root and an unstable root closer
    # together than the merge tolerance of stored states (0.05 of the base length for each coordinate)
    from fieldbridge.memory import analysis as an
    c = 0.384
    real = equations(["x", "y"], {"x": f"x - x**3 - {c}", "y": "-y"})
    exact = sorted(np.roots([-1.0, 0.0, 1.0, -c]).real)
    assert exact[2] - exact[1] < an._merge_tol(real)                  # the pair is closer than the tolerance
    zeros = an.fixed_points(real, np.random.default_rng(0), n_starts=80)
    assert np.allclose(sorted(float(q[0]) for q, _ in zeros), exact, atol=1e-6)
    stable = sorted(float(q[0]) for q, kappa in zeros if an.n_unstable(kappa) == 0)
    assert np.allclose(stable, [exact[0], exact[2]], atol=1e-6)       # the stable member of the pair is kept


def _equations(drift, variables, scale):
    from fieldbridge.memory import spec as mspec
    return mspec.load({"schema": "fieldbridge-memory/1", "kind": "equations", "name": "test", "question": "test", "assumptions": [], "provenance": {"source": "test"},
                       "carrier": {"kind": "euclid", "variables": variables, "scale": scale}, "parameters": {"a": 0.0025}, "drift": drift, "noise": 0.001})


def test_two_stable_zeros_closer_than_the_merge_tolerance_are_two_zeros():
    # the written states of a narrow pitchfork, +-0.05 on a carrier of scale 4 (merge tolerance 0.2): close and equally
    # stable, and two zeros, since the drift does not vanish between them
    real = _equations({"x": "a*x - x**3"}, ["x"], 4.0)
    stable = sorted(float(q[0]) for q, k in an.fixed_points(real, np.random.default_rng(0), 40) if an.n_unstable(k) == 0)
    assert stable == pytest.approx([-0.05, 0.05], abs=1e-6)


def test_the_points_of_a_circle_of_zeros_are_not_counted_one_by_one():
    # every point of the unit circle is a zero; the search from 200 starts ends at 200 points of it, and they are
    # merged along the circle as before (about one zero per merge tolerance of arc), not kept as 200 zeros
    real = _equations({"x": "x*(1 - x**2 - y**2)", "y": "y*(1 - x**2 - y**2)"}, ["x", "y"], 1.5)
    on_circle = [q for q, k in an.fixed_points(real, np.random.default_rng(0), 200) if abs(np.hypot(*q) - 1) < 1e-6]
    assert 20 < len(on_circle) < 90


def test_a_flat_zero_found_at_different_points_is_one_zero():
    # x' = -x^3: the search stops where the drift is below its tolerance, at points up to 2e-4 apart on either side
    real = _equations({"x": "-x**3"}, ["x"], 1.0)
    assert len(an.fixed_points(real, np.random.default_rng(0), 40)) == 1
