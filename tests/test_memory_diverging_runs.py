"""Trajectories that diverge in the full dynamics (analysis.halved_until_stable, completion.full_dynamics).

A Kerr shift turns a large fluctuation fast, and Euler-Maruyama amplifies a fast rotation. At the write point of the
parametric-oscillator triangle whose cubic term vanishes, 16 % of the trajectories diverged at the step 0.005, and 4 to 5 %
on the single oscillator and on the pair even at a quarter of their step. The probabilities were then those of the
trajectories that were left, and a check in which every trajectory had diverged was counted as a law that fails.

The same amplification can weaken or remove the damping of a written state without a divergence. On the amplitude-encoded
parametric oscillator the end states turn 15 times faster than they relax, and at the step 0.01 the scheme made them
unstable: the trajectories circled around them at a finite distance."""
from math import sqrt
from pathlib import Path

import numpy as np
import pytest

from fieldbridge.memory import analysis as an
from fieldbridge.memory import completion as cm
from fieldbridge.memory import construct, record, spec

EX = Path(__file__).resolve().parents[1] / "examples"


def load(name):
    return spec.load(EX / f"{name}.json")


def equations(drift, noise=0.05, dt=0.01):
    return spec.load({"schema": "fieldbridge-memory/1", "kind": "equations", "name": "test model", "field": "test",
                      "question": "where trajectories go", "assumptions": ["a test model"],
                      "provenance": {"source": "constructed for this test", "kind": "test"},
                      "carrier": {"kind": "euclid", "name": "state", "variables": list(drift), "scale": 1.0},
                      "parameters": {"mu": 1.0}, "control": {"name": "mu", "range": [-1.0, 1.0]}, "drift": drift,
                      "material": [], "observable": "the state", "closure": "none", "noise": noise, "dt": dt})


def test_heun_keeps_the_amplitude_of_a_rotation_that_euler_amplifies():
    real = equations({"x": "20*y", "y": "-20*x"})
    q0, rng = np.array([[1.0, 0.0]]), np.random.default_rng(0)
    euler = an.integrate(real, q0, 5.0, 0.0, rng, over={}, dt=0.01)[0]
    heun = an.integrate(real, q0, 5.0, 0.0, rng, over={}, dt=0.01, scheme="heun")[0]
    assert np.linalg.norm(euler) == pytest.approx((1 + 0.2 ** 2) ** 250, rel=1e-6)      # e^9.8
    assert np.linalg.norm(heun) == pytest.approx((1 + 0.2 ** 4 / 4) ** 250, rel=1e-6)   # 1.1


def test_heun_follows_a_moving_control_and_a_bias_to_second_order():
    real = equations({"x": "-x + mu"})
    exact = lambda T: T - 1 + np.exp(-T) + 0.3 * (1 - np.exp(-T))   # x' = -x + t + 0.3 from x = 0
    err = [abs(an.integrate(real, np.zeros((1, 1)), 2.0, 0.0, np.random.default_rng(0), over={}, dt=dt, scheme="heun",
                            write=(np.array([1e6]), 0.3), control_path=lambda t: t)[0][0, 0] - exact(2.0)) for dt in (0.1, 0.05)]
    assert err[0] < 1e-3 and 3.5 < err[0] / err[1] < 4.5


def test_both_schemes_give_the_variance_of_a_linear_state():
    # one constant noise: the Ito and the Stratonovich solution are the same
    real = equations({"x": "-x"})
    for scheme in ("euler", "heun"):
        q = an.integrate(real, np.zeros((20000, 1)), 6.0, 0.05, np.random.default_rng(1), over={}, dt=0.02, scheme=scheme)[0]
        assert np.var(q) == pytest.approx(0.05, rel=0.04)


KERR = {"p": 1.0657}   # the pump of the single Kerr oscillator near the end of the sweep through its write point


def test_the_kerr_oscillator_loses_trajectories_to_eulers_step_and_none_to_heuns():
    real = load("quantum/semiclassical/kerr_cat_kpo")
    rng, dt = np.random.default_rng(2), an.safe_dt(real)
    run = lambda scheme, step: an.integrate(real, np.zeros((1000, 2)), 40.0, real.noise, rng, over=KERR, dt=step, scheme=scheme)[0]
    with np.errstate(all="ignore"):
        assert an.diverged(run("euler", dt)) > an.DIVERGED_LIMIT
    q, how = an.halved_until_stable(lambda step: run("heun", step), lambda x: [float(np.mean(x[:, 0] > 0))], dt)
    assert an.diverged(q) == how["diverged"] == 0.0 and how["steps_agree"]
    assert how["dt"] <= dt / 2 and how["change_under_halving"] < 0.1
    # the amplitude agrees with an independent run at a quarter of that step
    fine = run("heun", how["dt"] / 4)
    a, b = np.sum(q ** 2, axis=1), np.sum(fine ** 2, axis=1)
    assert abs(a.mean() - b.mean()) < 4 * sqrt((a.var() + b.var()) / 1000)


def test_an_escape_of_the_model_is_told_apart_from_one_of_the_scheme():
    # beyond x = 1 the drift takes the state to infinity in a finite time, whatever the step
    real = equations({"x": "-x + x**3"})
    run = lambda step: an.integrate(real, np.zeros((2000, 1)), 10.0, 0.1, np.random.default_rng(int(1e6 * step)), over={}, dt=step,
                                    scheme="heun")[0]
    q, how = an.halved_until_stable(run, lambda x: [1.0], 0.01)
    assert how["steps_agree"] and how["diverged"] > an.DIVERGED_LIMIT and how["dt"] == pytest.approx(0.005)


def test_a_probability_that_moves_with_the_step_is_reported():
    q, how = an.halved_until_stable(lambda step: np.full((1000, 1), step), lambda x: [min(1.0, 50 * x[0, 0])], 0.02)
    assert not how["steps_agree"] and how["dt"] == pytest.approx(0.02 / 2 ** an.STEP_HALVINGS)


LINEAR_STAGE = {}   # the linear stage of the pitchfork does not depend on what the full dynamics do: it is derived once


def pitchfork_law(monkeypatch, damage=None):
    """The law of the pitchfork, with `damage` applied to the final states of its full dynamics."""
    real = load("memory/pitchfork")
    derive, integrate = cm.linear_stage_law, an.integrate

    def linear_stage(*a, **k):
        if not LINEAR_STAGE:
            LINEAR_STAGE["law"] = derive(*a, **k)
        return LINEAR_STAGE["law"]

    def damaged(*a, **k):
        q, t, r = integrate(*a, **k)
        return (damage(q.copy(), k.get("scheme", "euler")) if a[3] > 0 else q), t, r
    monkeypatch.setattr(cm, "linear_stage_law", linear_stage)
    if damage is not None:
        monkeypatch.setattr(an, "integrate", damaged)
    nf = an.normal_form(real, np.zeros(1), real.control, 0.0)
    return real, nf, lambda: cm.law_at(real, nf, np.random.default_rng(1), n_samples=2000, n_traj=1000)


def lose(fraction, schemes=("euler", "heun")):
    def damage(q, scheme):
        if scheme in schemes:
            q[:int(fraction * len(q))] = np.nan
        return q
    return damage


def test_a_run_without_divergence_is_integrated_as_before(monkeypatch):
    real, nf, law = pitchfork_law(monkeypatch)
    L = law()
    assert L["certified"] is True and "certificate_scheme" not in L and "not_tested" not in L
    assert L["hold"]["diverged"] == 0.0 and all(r["certificate_diverged"] == 0.0 for r in L["rows"])
    sweep, target = cm.Sweep(real, nf, 0.02), np.array([1e3])
    a, how = cm.full_dynamics(real, sweep, np.zeros(1), [target], [0.01], 0.01, 50, np.random.default_rng(3))
    b = an.integrate(real, np.zeros((50, 1)), sweep.T, 0.01, np.random.default_rng(3), over={}, write=(target, 0.01),
                     control_path=sweep.value, dt=an.safe_dt(real))[0]
    assert how["scheme"] == "euler" and np.array_equal(a[0], b)


def test_a_law_is_tested_by_heuns_scheme_where_eulers_diverges(monkeypatch):
    L = pitchfork_law(monkeypatch, lose(0.2, ("euler",)))[2]()
    assert L["certified"] is True and L["write_class"] == "linear-stage write"
    assert L["certificate_scheme"]["scheme"] == "heun" and L["certificate_scheme"]["steps_agree"]
    assert L["certificate_scheme"]["diverged"] == 0.0 and "not_tested" not in L


@pytest.mark.parametrize("fraction", [0.2, 1.0])
def test_a_check_whose_trajectories_diverge_is_not_a_test_of_the_law(monkeypatch, fraction):
    L = pitchfork_law(monkeypatch, lose(fraction))[2]()
    assert L["certified"] is None
    assert f"{100 * fraction:.0f} % of the trajectories diverge" in L["not_tested"]
    assert L["write_class"] == "not tested" and "obstruction_in_nonlinear_stage" not in L
    assert all(r["deviation"] is None and r["tested"] is False and r["certificate_diverged"] == pytest.approx(fraction)
               for r in L["rows"])
    assert "law" in L["one_direction"] and "certificate" not in L["one_direction"]
    assert "not tested" in record.completion_cell({"write_points": [{"completion": "none", "law": L}]})
    assert record.law_summary(L)["certified"] is None and "not_tested" in record.law_summary(L)


def test_the_check_of_a_swept_write_does_not_count_a_diverged_trajectory_as_a_wrong_choice(monkeypatch):
    real, nf, _ = pitchfork_law(monkeypatch, lose(0.2, ("euler",)))
    law = construct.swept_write_check(real, nf, np.random.default_rng(0), n_traj=2000)
    assert law["measured"] == pytest.approx(0.8, abs=0.05)
    real, nf, _ = pitchfork_law(monkeypatch, lose(0.2))
    law = construct.swept_write_check(real, nf, np.random.default_rng(0), n_traj=400)
    assert "20 % of the trajectories" in law["unresolved"] and "measured" not in law


# -------------------------------------------------------------------- damping that the step removes without a divergence
def test_the_damping_that_eulers_step_removes_is_that_of_a_linear_rotation():
    for rate, w, dt in ((0.5, 6.0, 0.005), (1.0, 15.3, 0.01), (1.0, 0.0, 0.01)):
        real = equations({"x": f"-{rate}*x + {w}*y", "y": f"-{rate}*y - {w}*x"}, dt=dt)
        lost = an.euler_damping_lost(real, np.zeros(2), {}, dt)
        end = an.integrate(real, np.array([[1.0, 0.0]]), 400 * dt, 0.0, np.random.default_rng(0), over={}, dt=dt)[0]
        decay = -np.log(np.linalg.norm(end)) / (400 * dt)
        assert lost == pytest.approx(max(0.0, 1.0 - decay / rate), abs=1e-6)
    assert lost == 0.0                                         # without a rotation no damping is lost


def swept(name, index, param):
    """The sweep of the survey through one write point, and the stable states at its end."""
    real = load(f"quantum/semiclassical/{name}")
    ev, _ = an.distinct_write_points(real, an.locate_writes(real, np.random.default_rng(1), n_starts=12))
    nf = an.normal_form(real, ev[index]["q"], param, ev[index]["v"])
    sweep = cm.Sweep(real, nf, 0.02)
    return real, nf, sweep, cm.end_states(real, np.random.default_rng(1), sweep.over(sweep.T))


def schemes_of_the_full_dynamics(monkeypatch, real, nf, sweep, stable):
    """Which schemes and steps full_dynamics runs, and what it reports; the runs themselves are left out."""
    runs = []

    def integrate(real, q, T, D, rng, dt=None, scheme="euler", **k):
        runs.append((scheme, dt))
        return np.repeat(np.asarray(stable[0], float)[None], len(q), axis=0), None, None
    with monkeypatch.context() as m:
        m.setattr(an, "integrate", integrate)
        how = cm.full_dynamics(real, sweep, np.asarray(nf["state"], float), [stable[0]], [0.0], 1e-3, 40,
                               np.random.default_rng(0), stable)[1]
    return runs, how


def test_a_written_state_that_eulers_step_makes_unstable_is_integrated_by_heuns_scheme(monkeypatch):
    real, nf, sweep, stable = swept("po_amplitude_oscillator", 0, "eps")
    dt, over = an.safe_dt(real), sweep.over(sweep.T)
    assert len(stable) == 2 and cm.damping_lost_on_sweep(real, sweep, stable, dt) > 1.0
    q0 = (stable[0] + 0.01)[None]
    away = {s: float(np.linalg.norm(an.integrate(real, q0, 20.0, 0.0, np.random.default_rng(0), over=over, dt=dt,
                                                 scheme=s)[0] - stable[0])) for s in ("euler", "heun")}
    assert away["euler"] > 0.1 and away["heun"] < 1e-6        # a stable state of the model, unstable for the first scheme
    runs, how = schemes_of_the_full_dynamics(monkeypatch, real, nf, sweep, stable)
    assert runs == [("heun", dt), ("heun", dt / 2)] and how["because"] == "damping" and how["steps_agree"]


def test_a_state_that_keeps_nine_tenths_of_its_damping_stays_on_eulers_scheme(monkeypatch):
    real, nf, sweep, stable = swept("rfsquid_annealer", 0, "beta")
    assert 0.0 < cm.damping_lost_on_sweep(real, sweep, stable, an.safe_dt(real)) < an.DAMPING_LIMIT
    runs, how = schemes_of_the_full_dynamics(monkeypatch, real, nf, sweep, stable)
    assert runs == [("euler", an.safe_dt(real))] and "because" not in how
