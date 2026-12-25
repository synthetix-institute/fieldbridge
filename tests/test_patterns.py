"""The patterns module: onset of a uniform state in space, amplitude equations, stripes and hexagons, integrations."""
import json
import subprocess
import sys
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("sympy")
pytest.importorskip("scipy")

from fieldbridge.patterns import SpecError, load  # noqa: E402
from fieldbridge.patterns import check, onset, planforms, simulate  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EX = ROOT / "examples" / "patterns"
BASE = json.loads((EX / "brusselator_pena2001.json").read_text())


def brusselator(A, D, lo=0.7, hi=1.5, at=0.9):
    s = json.loads(json.dumps(BASE))
    Bc = (1 + A / np.sqrt(D)) ** 2
    s["parameters"].update(A=A, D=D, B=at * Bc)
    s["control"]["range"] = [lo * Bc, hi * Bc]
    return load(s), Bc


def equations(reaction, transport, uniform, parameters, control):
    v = list(reaction)
    return load({"schema": "fieldbridge-patterns/1", "question": "-", "assumptions": [], "provenance": {},
                 "fields": {"variables": v, "reaction": reaction, "transport": transport, "uniform": uniform},
                 "parameters": parameters, "control": {"name": control[0], "range": list(control[1:])}})


def swift_hohenberg(b, lo=-0.3, hi=0.3):
    return equations({"u": "r*u + b*u**2 - u**3"}, {"u": "-(1 + lap)**2*u"}, {"u": "0"}, {"r": -0.1, "b": b},
                     ("r", lo, hi))


@pytest.mark.parametrize("A,D", [(4.5, 8.0), (2.0, 10.0), (3.0, 9.0)])
def test_brusselator_onset_and_published_coefficients(A, D):
    """Pena and Perez-Garcia, Phys. Rev. E 64, 056213 (2001), Eqs. (7) and (8), with phi scaled to 1 in X."""
    fl, Bc = brusselator(A, D)
    o, = onset.onsets(fl)
    e = D ** -0.5
    x = A * e
    assert o["kind"] == "pattern" and o["unstable"] == "above"
    assert o["control"] == pytest.approx(Bc, rel=1e-10) and o["k"] == pytest.approx(np.sqrt(x), rel=1e-6)
    p = onset.pattern(fl, o)
    m, s = (1 + x) / (1 - e * e), p["phi"][0]
    assert p["sigma_slope"] * Bc == pytest.approx(m, rel=1e-5)
    assert p["v"] / s == pytest.approx(m * 2 * (1 - x) / (A * (1 + x)), rel=1e-5, abs=1e-6)
    assert p["g"] / s ** 2 == pytest.approx(m * (-8 + 38 * x + 5 * x * x - 8 * x ** 3) / (9 * A ** 3 * e * (1 + x)), rel=1e-5)
    if x == 1:                       # the published h is the value at v = 0
        assert p["h"] / s ** 2 == pytest.approx(m * (-3 + 5 * x + 7 * x * x - 3 * x ** 3) / (A ** 3 * e * (1 + x)), rel=1e-5)


def test_cross_coefficient_from_the_growth_rates_on_a_stripe():
    """The pair of waves at 60 degrees grows on a stripe of amplitude S at (g - h) S^2 +- v S: their mean gives h."""
    fl, Bc = brusselator(2.0, 10.0)
    o, = onset.onsets(fl)
    o["pattern"] = p = onset.pattern(fl, o)
    br = planforms.Branch(fl, "stripes", o["k"], int(np.argmax(np.abs(p["phi"]))), 5)
    row = np.zeros(fl.n * br.m + 1)
    row[br.lead * br.m + 1] = 1.0
    S = 0.01
    z = np.zeros_like(row)
    a = z[:-1].reshape(fl.n, br.m)
    a[:, 0], a[:, 1], z[-1] = o["state"], S * p["phi"], o["control"] + p["g"] * S * S / p["sigma_slope"]
    z = br.newton(z, row, S)
    a, c = br.split(z)
    w = np.sort(br.lat.rates(fl, a @ br.B, fl.params(c)).real)
    up, down = p["v"] * S + (p["g"] - p["h"]) * S * S, -p["v"] * S + (p["g"] - p["h"]) * S * S
    near = lambda x: w[np.argmin(np.abs(w - x))]   # noqa: E731
    mean = (near(max(up, down)) + near(min(up, down))) / 2 / S ** 2
    assert mean == pytest.approx(p["g"] - p["h"], rel=5e-3)


def test_swift_hohenberg_coefficients_and_the_jump_of_stripes():
    for b in (0.0, 0.5, 1.0):
        fl = swift_hohenberg(b)
        o, = onset.onsets(fl)
        assert o["control"] == pytest.approx(0, abs=1e-10) and o["k"] == pytest.approx(1, abs=1e-5)
        p = onset.pattern(fl, o)
        assert p["v"] == pytest.approx(2 * b, abs=1e-8) and p["g"] == pytest.approx(3 - 38 * b * b / 9, abs=1e-6)
        assert p["h"] == pytest.approx(6 - 5 * b * b, abs=1e-6)
        assert p["stripes"] == ("jump" if b * b > 27 / 38 else "smooth")
    o["pattern"] = p                                      # b = 1: the computed stripes exist before the onset
    br = planforms.Branch(fl, "stripes", o["k"], 0, 5)
    pts = br.follow(o, 60)
    f = br.fold(pts, -1.0)
    assert -0.02 < f["c"] < -0.01
    # integration: just above the turning point the stripe stays, just below it the stripe is lost
    cell = simulate.Cell(fl, f["c"] + 0.003, (2 * np.pi, 1.0), (24, 1))
    x = 2 * np.pi * np.arange(24) / 24
    w = (2 * f["amplitude"] * 1.3 * np.cos(x) + f["z"][0])[None, :, None]
    assert np.ptp(cell.run(w, 400.0)["w"]) > 2 * f["amplitude"]
    lost = simulate.Cell(fl, f["c"] - 0.01, (2 * np.pi, 1.0), (24, 1)).run(w, 1500.0)["w"]
    assert np.ptp(lost) < 0.1 * f["amplitude"]


def test_other_first_instabilities():
    osc, = onset.onsets(load(EX / "brusselator_oscillating.json"))
    assert osc["kind"] == "uniform-oscillation" and osc["control"] == pytest.approx(5, abs=1e-9)
    assert osc["frequency"] == pytest.approx(2, abs=1e-6)
    le = load(EX / "lengyel_epstein.json")
    o, = onset.onsets(le)
    a, d = le.p["a"], le.p["d"]
    assert o["unstable"] == "below"
    assert o["control"] == pytest.approx(d / (5 * a) * (13 * a * a + 125 - 4 * a * np.sqrt(10 * (25 + a * a))), rel=1e-9)
    wave = equations({"u": "r*u - w*v - u*(u**2 + v**2)", "v": "r*v + w*u - v*(u**2 + v**2)"},
                     {"u": "-(1 + lap)**2*u", "v": "-(1 + lap)**2*v"}, {"u": "0", "v": "0"}, {"r": -0.1, "w": 0.7},
                     ("r", -0.3, 0.3))
    o, = onset.onsets(wave)
    assert o["kind"] == "wave" and o["frequency"] == pytest.approx(0.7) and o["k"] == pytest.approx(1, abs=1e-5)
    fold = equations({"u": "r*u - u**3"}, {"u": "lap*u"}, {"u": "0"}, {"r": -0.1}, ("r", -0.3, 0.3))
    o, = onset.onsets(fold)
    assert o["kind"] == "uniform" and o["k"] == 0 and o["control"] == pytest.approx(0, abs=1e-10)
    ends = equations({"u": "r - u**2"}, {"u": "lap*u"}, {"u": "sqrt(abs(r))"}, {"r": 1.0}, ("r", -1.0, 1.0))
    from fieldbridge.patterns.cli import summary          # the state ends at r = 0 in a turning point
    res = onset.analyse(ends)
    assert res["covered"][0] == pytest.approx(0, abs=0.02) and "followed only" in summary(res)[0]


def test_a_narrow_window_between_two_scan_values_is_found():
    fl = equations({"u": "(1e-6 - (q - 0.3337)**2)*u - u**3"}, {"u": "-(1 + lap)**2*u"}, {"u": "0"}, {"q": 0.0},
                   ("q", 0.0, 1.0))
    a, b = onset.onsets(fl)
    assert (a["control"], b["control"]) == pytest.approx((0.3327, 0.3347), abs=1e-7)
    assert (a["unstable"], b["unstable"]) == ("above", "below")


@pytest.mark.parametrize("A,D,lo,hi,at", [(4.5, 8.0, 0.85, 1.15, 0.95), (2.5, 16.0, 0.7, 1.3, 0.95),
                                          (4.5, 8.0, 0.85, 1.15, 1.0), (2.5, 16.0, 0.8, 1.3, 1.0)])
def test_an_onset_at_the_middle_of_the_range_or_at_the_supplied_value(A, D, lo, hi, at):
    """At a scanned value of the control the rate of an onset is zero to rounding, and its sign says nothing."""
    fl, Bc = brusselator(A, D, lo, hi, at)
    rows = onset.scan(fl)
    o, = onset.onsets(fl, rows=rows)
    assert o["kind"] == "pattern" and o["control"] == pytest.approx(Bc, rel=1e-10)
    q, = onset.interval(fl, 5 * np.pi / o["k"], rows)
    assert q["mode"] == 5 and q["control"] == pytest.approx(Bc, rel=1e-10)


@pytest.mark.parametrize("d", [20.0, 2.5])                    # for 2.5 the onset is at a = 2.00013, in the last scan step
def test_the_scan_ends_where_the_uniform_state_ends(d):
    # Gray-Scott: u w = 1 and u + 1/u = a, a state that turns back at a = 2; u = 0 exists for every a
    fl = equations({"u": "-u + u**2*w", "w": "a - w - u**2*w"}, {"u": "lap*u", "w": "d*lap*w"},
                   {"u": "(a + sqrt(a**2 - 4))/2", "w": "2/(a + sqrt(a**2 - 4))"}, {"a": 3.0, "d": d}, ("a", 0.99, 4.0))
    rows = onset.scan(fl)
    assert 2 - 1e-9 < rows[0]["c"] < 2 + 1e-5 and rows[-1]["c"] == 4.0
    assert all(g["u"][0] * g["u"][1] == pytest.approx(1, abs=1e-5) for g in rows)
    o, = onset.onsets(fl, rows=rows)
    # trace-determinant condition for diffusion ratio d: (d - 1 - u^2)^2 = 4 d (u^2 - 1)
    u2 = o["state"][0] ** 2
    assert o["kind"] == "pattern" and o["unstable"] == "below"
    assert (d - 1 - u2) ** 2 == pytest.approx(4 * d * (u2 - 1), rel=1e-6)


def test_a_point_without_a_derivative_does_not_stop_the_calculation():
    # u = v = 1 - a/2 passes zero at a = 2, a scanned value, where u v/(u + v) reads 0/0
    fl = equations({"u": "u*(1 - u) - a*u*v/(u + v)", "v": "u*v/(u + v) - v/2"}, {"u": "lap*u", "v": "10*lap*v"},
                   {"u": "1 - a/2", "v": "1 - a/2"}, {"a": 1.0}, ("a", 0.5, 2.5))
    rows = onset.scan(fl)
    assert rows[0]["c"] == 0.5 and 1.9999 < rows[-1]["c"] < 2
    assert all(g["u"][0] == pytest.approx(1 - g["c"] / 2, abs=1e-9) for g in rows)
    # rounding leaves 1e-160 in place of the zero of u = v = 0, and the derivative there has no meaning either
    assert onset.uniform_state(fl, 2.00001, np.array([1e-160, 2e-160])) is None
    # a field that is zero to rounding does not matter where the derivative exists: v = 0 with u = K = 2
    prey = equations({"u": "u*(1 - u/2) - u*v/(1 + u)", "v": "u*v/(1 + u) - b*v"}, {"u": "lap*u", "v": "lap*v"},
                     {"u": "2", "v": "0"}, {"b": 1.0}, ("b", 0.9, 1.1))
    assert onset.uniform_state(prey, 1.0, np.array([2.0, 1e-160])) == pytest.approx([2.0, 0.0], abs=1e-12)


def test_a_uniform_state_is_followed_to_a_distant_value():
    fl = equations({"u": "u*(a - u)"}, {"u": "lap*u"}, {"u": "0.1"}, {"a": 0.1}, ("a", 0.05, 3.0))
    assert abs(onset.uniform_state(fl, 2.0, np.array([0.1]))[0]) < 1e-9        # a search from the distant value: u = 0
    assert onset.followed(fl, [0.1], 0.1, 2.0)["u"][0] == pytest.approx(2.0)
    with pytest.raises(SpecError, match="ends before"):
        onset.followed(equations({"u": "a - u**2"}, {"u": "lap*u"}, {"u": "1"}, {"a": 1.0}, ("a", -1.0, 2.0)), [1.0], 1.0, -0.5)


def test_a_crossing_of_two_uniform_states_does_not_stop_the_search():
    # predators v die out at b = 1 + 1/K = 24/23, where the scan passes from the state with predators to the one without
    fl = equations({"u": "r*u*(1 - u/K) - b*u*v/(1 + u)", "v": "b*u*v/(1 + u) - v - m*v**2"}, {"u": "lap*u", "v": "45*lap*v"},
                   {"u": "3.80818395639", "v": "0.74069122671"}, {"r": 0.24, "K": 23.0, "m": 0.04, "b": 1.3},
                   ("b", 0.9906955291592285, 1.3403527747448387))
    a, b = onset.onsets(fl)
    assert (a["kind"], b["kind"], b["unstable"]) == ("uniform", "pattern", "above")
    assert a["control"] == pytest.approx(24 / 23, abs=1e-9)
    J = lambda c: onset.growth(fl, c, b["state"])["rates"].J    # noqa: E731
    j = J(b["control"])                                     # the condition of a two-variable system, D = 45
    assert (45 * j[0, 0] + j[1, 1]) ** 2 == pytest.approx(4 * 45 * np.linalg.det(j), rel=1e-6)


def test_what_the_module_does_not_treat_is_refused():
    mass = equations({"u": "a*v - u + u**2*v", "v": "-a*v + u - u**2*v"}, {"u": "lap*u", "v": "D*lap*v"},
                     {"u": "1", "v": "1/(1 + a)"}, {"a": 0.1, "D": 10.0}, ("a", 0.05, 0.5))
    with pytest.raises(SpecError):
        onset.onsets(mass)
    with pytest.raises(SpecError, match="linear in the fields"):
        equations({"u": "-u"}, {"u": "lap*u**2"}, {"u": "0"}, {"a": 1.0}, ("a", 0, 1))
    with pytest.raises(SpecError, match="well posed"):
        onset.onsets(equations({"u": "-a*u"}, {"u": "-lap*u"}, {"u": "0"}, {"a": 1.0}, ("a", 0.5, 1)))


def test_onset_on_an_interval():
    """No-flux walls: the threshold of n half waves is B(k) = (1 + k^2)(1 + A^2/(D k^2)) at k = n pi/L."""
    fl, Bc = brusselator(4.5, 8.0)
    rows = onset.scan(fl)
    for L in (2.4, 3.0, 7.0):
        k = np.pi * np.arange(1, 12) / L
        B = (1 + k ** 2) * (1 + 4.5 ** 2 / (8 * k ** 2))
        r = onset.interval(fl, L, rows)[0]
        assert r["control"] == pytest.approx(B.min(), rel=1e-9) and r["mode"] == np.argmin(B) + 1


def test_stripes_and_hexagons_of_the_brusselator_and_the_integrations():
    """A = 4.5, D = 8 (Fig. 1 of the source): hexagons at 0.04 and stripes at 0.30 above the onset."""
    fl, Bc = brusselator(4.5, 8.0, 0.9, 1.35, at=1.30)
    o, = onset.onsets(fl)
    o["pattern"] = onset.pattern(fl, o)
    pf = planforms.planforms(fl, o, waves=(5,))
    assert max(planforms.check_near_onset(o, pf).values()) < 0.03
    P = pf["planforms"]
    hexa, stripe = P["hexagons-"]["stable"][0], P["stripes"]["stable"][0]
    assert hexa["from"] / Bc - 1 == pytest.approx(-0.0079, abs=2e-4)
    assert P["hexagons-"]["exists_before_onset_from"] == pytest.approx(hexa["from"], abs=1e-4)
    assert hexa["to"] / Bc - 1 == pytest.approx(0.2278, abs=2e-3)
    assert stripe["from"] / Bc - 1 == pytest.approx(0.0396, abs=2e-4) and stripe["reaches_end_of_range"]
    rows = check.run(fl, o, pf)
    assert [r["end"] for r in rows] == ["uniform", "hexagons-", "hexagons-", "stripes"]
    assert all(r["agrees"] and r["stationary"] for r in rows)


def test_without_the_coupling_of_three_waves_stripes_come_first():
    """A eta = 1: v = 0, and stripes are stable from the onset on."""
    fl, Bc = brusselator(4.5, 20.25, 0.9, 1.2)
    o, = onset.onsets(fl)
    o["pattern"] = onset.pattern(fl, o)
    assert o["pattern"]["v"] == 0 and o["pattern"]["hexagons"] == "smooth"
    P = planforms.planforms(fl, o, waves=(5,))["planforms"]
    assert P["stripes"]["stable"][0]["from"] == pytest.approx(Bc, rel=1e-9) and P["hexagons-"]["stable"] == []


def test_growth_on_an_unstable_stripe_in_an_integration():
    fl, Bc = brusselator(4.5, 8.0, 0.9, 1.35)
    o, = onset.onsets(fl)
    o["pattern"] = onset.pattern(fl, o)
    lead = int(np.argmax(np.abs(o["pattern"]["phi"])))
    br = planforms.Branch(fl, "stripes", o["k"], lead, 5)
    p, = br.at(br.follow(o, 25), 1.02 * Bc)
    assert p["top"] > 0
    cell = simulate.Cell.hexagonal(fl, p["c"], o["k"])
    w = simulate.pattern_field(br, p["z"], cell)
    w = w + 1e-7 * np.random.default_rng(1).standard_normal(w.shape)
    a = cell.run(w, 6.0 / p["top"])["w"]
    b = cell.run(a, 2.0 / p["top"])
    x, y = (np.abs(cell.waves(q, lead))[1:].max() for q in (a, b["w"]))
    assert np.log(y / x) / b["time"] == pytest.approx(p["top"], rel=0.01)


def test_the_reentrant_hexagons_at_a_shorter_wavelength():
    """Fig. 1(c) of the source: hexagons with maxima of X at 0.98 above the onset; far from it the wavelength is
    shorter than the critical one, and at the critical one the calculation finds these hexagons unstable."""
    fl, Bc = brusselator(4.5, 8.0, 0.9, 2.1, at=1.98)
    o, = onset.onsets(fl)
    o["pattern"] = onset.pattern(fl, o)
    for k, stable in ((o["k"], False), (1.15 * o["k"], True)):
        at = planforms.onset_at(fl, o, k) if stable else o
        assert at["control"] == pytest.approx((1 + k * k) * (1 + 4.5 ** 2 / (8 * k * k)), rel=1e-9)
        lead = int(np.argmax(np.abs(at["pattern"]["phi"])))
        br = planforms.Branch(fl, "hexagons+", k, lead, 5)
        p = max(br.at(br.follow(at), 1.98 * Bc), key=lambda q: q["amplitude"])
        assert (p["top"] < 0) == stable
    w = simulate.pattern_field(br, p["z"], simulate.Cell.hexagonal(fl, 1.98 * Bc, k))
    r = simulate.from_noise(fl, 1.98 * Bc, k, lead, 1e-2, 60.0, start=w)      # stripes are stable there as well
    assert r["state"] == "hexagons+" and max(r["amplitudes"]) == pytest.approx(p["amplitude"], rel=2e-3)
    wide = simulate.Cell.hexagonal(fl, 1.028 * Bc, k, lattice=False)      # sqrt3 k / 2 grows faster there
    w = wide.run(1e-2 * np.random.default_rng(0).standard_normal((2, 24, 24)), 400.0)["w"]
    A = wide.waves(w, lead)
    assert simulate.classify(A, 0.03, np.ptp(w[lead])) == "another wavelength"


def test_every_example_and_the_command(tmp_path):
    for path in sorted(EX.glob("*.json")):
        load(path)
    run = lambda *a: subprocess.run([sys.executable, "-B", "-m", "fieldbridge", "patterns", *map(str, a)], cwd=ROOT,   # noqa: E731
                                    capture_output=True, text=True)
    r = run("onset", EX / "swift_hohenberg.json", "--no-planforms", "--length", 9, "--out-dir", tmp_path)
    assert r.returncode == 0, r.stderr
    rep = json.loads((tmp_path / "swift_hohenberg.json").read_text())
    assert rep["onsets"][0]["pattern"]["hexagons"] == "jump" and rep["intervals"][0]["onsets"][0]["mode"] == 3
    assert "Boundary" in (tmp_path / "swift_hohenberg.md").read_text()
    r = run("survey", EX, "--out-dir", tmp_path)
    assert r.returncode == 0 and "oscillating and uniform in space" in r.stdout and "hexagons, by a jump" in r.stdout
