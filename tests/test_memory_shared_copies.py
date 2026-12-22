"""N copies that all exchange one variable: two separate continuously, an uneven split of three or more jumps."""
import json
from pathlib import Path

import numpy as np
import pytest

from fieldbridge.memory import shared_copies as sc
from fieldbridge.memory import shared_state as ss
from fieldbridge.memory.spec import load

EX = Path(__file__).resolve().parents[1] / "examples" / "memory" / "shared_state"
FHN = EX / "fitzhugh_nagumo_units.json"


def test_two_copies_reproduce_the_pair():
    """Just above the onset the coefficients of the pair module and of the split 1 : 1 agree, and so do the solved states."""
    real = load(FHN)
    rate = 1.001 * sc.balance(real, "v", 3.0, 2, 0.6125)["onset_rate"]
    b = sc.balance(real, "v", rate, 2, 0.6125); pair = ss.balance(real, "v", rate, 0.6125, b["equal_state"])
    assert b["splits"][0]["onset"] == "continuous" and b["splits"][0]["c"] == pytest.approx(pair["g"], rel=5e-3)
    state = sc.branch(real, "v", 2, 1, sc.balance(real, "v", 3.0, 2, 0.6125), 0.6125)["states"]
    assert len(state) == 1 and state[0]["stable"]
    assert state[0]["size"] == pytest.approx(ss.integrate(real, "v", 3.0, 0.6125, b["equal_state"])["size"], rel=1e-6)


def test_three_copies_jump_and_stay_unequal_below_the_onset():
    real = load(FHN)
    b = sc.balance(real, "v", 0.5, 3, 0.6125); kc = b["onset_rate"]
    assert abs(b["quadratic"]) > 0.3 and b["splits"][0]["onset"] == "jump"
    below = sc.balance(real, "v", 0.98 * kc, 3, 0.6125); r = sc.branch(real, "v", 3, 1, below, 0.6125)
    assert below["growth_rate"] < 0 and r["last_rate"] < 0.98 * kc and r["growth_at_the_onset"] < 0
    small, large = sorted(r["states"], key=lambda x: x["size"])
    assert not small["stable"] and large["stable"] and large["size"] > 0.8 * r["jump"]
    # the full equations of three copies: equal stays equal, the unequal state stays unequal
    p = np.array(b["equal_state"])
    assert sc.integrate(real, "v", 0.98 * kc, 3, 0.6125, p)["size"] < 1e-6
    d = np.array(large["difference"]); end = sc.integrate(real, "v", 0.98 * kc, 3, 0.6125, p, start=[p + 2 * d / 3, p - d / 3, p - d / 3])
    assert end["groups"] == [1, 2] and end["size"] == pytest.approx(large["size"], rel=1e-5)


def test_the_expansion_becomes_exact_as_the_quadratic_term_vanishes():
    spec = json.loads(FHN.read_text()); errors = []
    for shift in (0.02, 0.01, 0.005):
        spec["parameters"]["b"] = shift; real = load(spec)
        b = sc.balance(real, "v", 0.5, 3, 0.6125); r = sc.branch(real, "v", 3, 1, b, 0.6125); x = b["splits"][0]
        errors.append((abs(x["predicted_jump"] / r["jump"] - 1),
                       abs((b["onset_rate"] - x["predicted_last_rate"]) / (b["onset_rate"] - r["last_rate"]) - 1)))
    assert errors[0][0] > errors[1][0] > errors[2][0] and max(errors[2]) < 0.02


def test_without_a_quadratic_term_every_split_is_continuous():
    """The onset lies at a rate that a grid of exchange rates meets exactly (N k = 2)."""
    real = load(EX / "second_variable_limit.json")
    b = sc.balance(real, "y", 0.51, 4, 1.0)
    assert b["onset_rate"] == pytest.approx(0.5, abs=1e-6) and b["quadratic"] == 0.0
    assert [x["onset"] for x in b["splits"]] == ["continuous", "continuous"]
    uneven, even = (sc.branch(real, "y", 4, m, b, 1.0) for m in (1, 2))
    assert "jump" not in uneven and even["states"][0]["stable"] and not any(x["stable"] for x in uneven["states"])


def test_command(tmp_path):
    from fieldbridge.cli import main
    assert main(["memory", "pair", str(FHN), "--exchange", "v", "--rate", "0.518", "--control", "0.6125", "--copies", "3",
                 "--out-dir", str(tmp_path)]) == 0
    text = (tmp_path / "pair.md").read_text(encoding="utf-8")
    assert "3 copies" in text and "| 1 : 2 | jump |" in text
