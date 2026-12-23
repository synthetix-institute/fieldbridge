"""The search for the stable states among which a write chooses (completion._search, states_of_trajectories).

Forty Newton searches from random starts missed states. At the end of the sweep through the first degenerate write point of
the rf-SQUID triangle they found five of the six frustrated states, and the 4 % of the trajectories that ended in the
sixth were counted in the others. At declared parameters they found none of the eight states of the same model, none
of the four of a patch of colloids and one or two of the four of a pair of coupled epidemics."""
from pathlib import Path

import numpy as np
import pytest

from fieldbridge.memory import analysis as an
from fieldbridge.memory import completion as cm
from fieldbridge.memory import spec

EX = Path(__file__).resolve().parents[1] / "examples"
END = {"beta": 1.029371}   # the control of the rf-SQUID triangle at the end of the sweep through beta = 1.1765


def load(name):
    return spec.load(EX / f"{name}.json")


def patterns(states, columns):
    return sorted("".join("+" if v > 0 else "-" for v in np.asarray(q)[columns]) for q in states)


FRUSTRATED = sorted(["++-", "+-+", "-++", "--+", "-+-", "+--"])


@pytest.mark.parametrize("seed", range(4))   # 40 searches alone miss a state for the first three
def test_the_six_frustrated_states_are_found_for_every_seed(seed):
    real = load("quantum/semiclassical/rfsquid_triangle")
    found = cm.end_states(real, np.random.default_rng(seed), END)
    assert patterns(found, [0, 2, 4]) == FRUSTRATED
    for q in found:
        assert np.linalg.norm(real.F(q, **END)) < 1e-8 and an.n_unstable(an.kappa_spectrum(real, q, END)) == 0


def test_the_state_missed_at_the_first_write_point_is_found_from_the_five_others():
    real = load("quantum/semiclassical/rfsquid_triangle")
    all_six = cm.end_states(real, np.random.default_rng(3), END)
    five = [q for q in all_six if patterns([q], [0, 2, 4]) != ["-+-"]]
    assert len(five) == 5
    found = cm.end_states(real, np.random.default_rng(1), END, seeds=np.array(five))
    assert patterns(found, [0, 2, 4]) == FRUSTRATED
    assert np.allclose(found[:5], five, atol=1e-8)   # the states known before keep their places


@pytest.mark.parametrize("name, number", [("quantum/semiclassical/rfsquid_triangle", 8), ("memory/colloid_patch", 4),
                                          ("quantum/semiclassical/dissipative_cat", 2), ("changes/two_population_sis", 4)])
def test_states_that_newton_seldom_reaches_from_the_box_of_starts_are_found(name, number):
    real = load(name)
    for seed in (0, 2):
        found = cm.stable_states(real, np.random.default_rng(seed), {})
        assert len(found) == number
        assert all(np.linalg.norm(real.F(q)) < 1e-8 and an.n_unstable(an.kappa_spectrum(real, q)) == 0 for q in found)


def test_the_search_draws_from_the_generator_of_the_caller_only_the_first_starts():
    real = load("quantum/semiclassical/cim_triangle")
    a, b = np.random.default_rng(7), np.random.default_rng(7)
    cm.stable_states(real, a, {})
    real.carrier.sample(b, 40)
    assert a.standard_normal() == b.standard_normal()


def test_no_start_beyond_the_seeds_is_taken_when_none_is_asked_for():
    real = load("memory/pitchfork")
    q = cm.stable_states(real, np.random.default_rng(0), {}, n_starts=0, seeds=np.array([[1.0]]))
    assert len(q) == 1


def test_a_continuous_family_of_states_does_not_prolong_the_search():
    # every start ends at another point of the family: the number of points is that of the first starts
    real = load("memory/populations/kuramoto_population")
    limit = cm.SEARCH_LIMIT
    try:
        cm.SEARCH_LIMIT = 0
        first = cm.stable_states(real, np.random.default_rng(0), {})
    finally:
        cm.SEARCH_LIMIT = limit
    assert len(cm.stable_states(real, np.random.default_rng(0), {})) == len(first)


def test_a_state_that_holds_trajectories_is_added_and_nothing_else_is():
    real = load("quantum/semiclassical/rfsquid_triangle")
    six = cm.end_states(real, np.random.default_rng(3), END)
    rng = np.random.default_rng(0)
    finals = [np.concatenate([q + 0.03 * rng.standard_normal((n, 6)) for q, n in zip(six, (300, 300, 300, 300, 300, 40))])]
    new = cm.states_of_trajectories(real, finals, six[:5], END)
    assert len(new) == 1 and np.allclose(new[0], six[5], atol=1e-6)
    assert cm.states_of_trajectories(real, finals, six, END) == []
    # trajectories still at the unwritten state, which has lost its stability, and diverged ones belong to no state
    lost = [np.concatenate([0.01 * rng.standard_normal((50, 6)), np.full((5, 6), np.nan)])]
    assert cm.states_of_trajectories(real, lost, six, END) == []


def test_the_law_is_derived_with_a_state_that_only_the_trajectories_show(monkeypatch):
    """A search that misses one of the four states of the two-component square: the check of the law finds it, and the
    law and the full dynamics are given over all four."""
    real = load("memory/two_component_square")
    nf = an.normal_form(real, np.zeros(2), real.control, 0.0)
    search = cm.end_states
    monkeypatch.setattr(cm, "end_states", lambda *a, **k: search(*a, **k)[1:])
    law = cm.law_at(real, nf, np.random.default_rng(1), rate=0.1, n_samples=1000, n_traj=300, hold_always=False)
    assert law["states_found_from_trajectories"] == 1
    assert len({tuple(np.round(q, 6) + 0.0) for q in law["stable_states"]}) == 4
    for row in law["rows"]:
        assert len(row["law"]) == len(row["certificate"]) == 4
        assert sum(row["law"]) == pytest.approx(1.0) and row["deviation"] < 0.12


def test_the_unsettled_samples_of_the_law_are_told_apart_from_unsettled_trajectories():
    """On the rf-SQUID triangle 8 % of the samples of the law had not left the unwritten state at half a noise floor, and
    at most 4 % of the trajectories. The record gave the larger number alone, and it was read as one of trajectories."""
    real = load("memory/pitchfork")
    stable, zero = [np.array([-1.0]), np.array([1.0])], np.zeros(1)
    settled, waiting = np.ones((92, 1)), np.full((8, 1), 0.1)
    lin = [{"final": np.vstack([settled, waiting]), "reference_end": zero}, {"final": settled, "reference_end": zero}]
    parts = cm.unsettled_parts(real, lin, [np.vstack([settled, waiting[:4]]), settled], stable)
    assert abs(parts["law"] - 0.08) < 1e-12 and abs(parts["full_dynamics"] - 4 / 96) < 1e-12
    assert cm.unsettled_parts(real, lin, [], stable)["full_dynamics"] == 0.0            # no certificate was asked for
