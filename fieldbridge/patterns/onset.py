"""Loss of stability of a uniform state in space, and the first pattern (weakly nonlinear theory at the onset).

A small perturbation exp(i k x) of the uniform state u_s grows at the rates of L(k) = J + T(k), with the Jacobian J of
the reaction and the transport T(k). At an onset the largest rate, taken over all k, crosses zero. When the critical
mode is stationary and has a finite wavenumber k_c, the field near the onset is u_s + sum_j A_j phi exp(i k_j r) + c.c.,
and for three modes at 120 degrees

    dA_1/dt = sigma A_1 + v A_2* A_3* - g |A_1|^2 A_1 - h (|A_2|^2 + |A_3|^2) A_1 .

With the critical vectors L(k_c) phi = 0, psi L(k_c) = 0, psi phi = 1 and the second and third derivatives Q and C of
the reaction, the slaved fields are w_0 = -L(0)^-1 Q(phi, phi), w_2 = -L(2 k_c)^-1 Q(phi, phi) / 2 and
w_3 = -L(sqrt3 k_c)^-1 Q(phi, phi), and

    v = psi Q(phi, phi),   g = -psi [Q(phi, w_0) + Q(phi, w_2) + C(phi, phi, phi)/2],
    h = -psi [Q(phi, w_0) + Q(phi, w_3) + Q(phi, w_1) + C(phi, phi, phi)],

where w_1, the response at k_c itself, solves L(k_c) w_1 = -(Q(phi, phi) - v phi) with psi w_1 = 0.
"""
from __future__ import annotations

from typing import Dict, List, Optional

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from .spec import Fields, SpecError

KINDS = {"pattern": "stationary, with a finite wavelength", "uniform": "stationary and uniform in space",
         "uniform-oscillation": "oscillating and uniform in space", "wave": "oscillating, with a finite wavelength"}


# ------------------------------------------------------------------------------------------------ uniform state, rates
def uniform_state(fl: Fields, c: float, start: Optional[np.ndarray] = None) -> Optional[np.ndarray]:
    """The uniform state at control value c by Newton's method from ``start``; None when it does not converge or
    when the reaction has no finite derivative at the state."""
    p = fl.params(c)
    u = np.array(fl.guess(p) if start is None else start, float)
    T0 = fl.transport(0.0, p)
    for _ in range(60):
        r = fl.reaction(u, p) + T0 @ u
        M = fl.derivative(1, u, p) + T0
        if not (np.all(np.isfinite(r)) and np.all(np.isfinite(M))):
            return None
        # least squares: the matrix is singular where a uniform perturbation changes sign, also with the state present
        d = np.linalg.lstsq(M, -r, rcond=1e-14)[0]
        u = u + d
        small = 1e-13 * (1 + np.max(np.abs(u)))
        if np.max(np.abs(d)) <= small:
            # a value below the accuracy of the search is zero: a derivative that reads 0/0 at zero does not exist
            # there, also when rounding leaves 1e-160 in place of the zero
            zeroed = np.where(np.abs(u) <= small, 0.0, u)
            return u if np.all(np.isfinite(fl.derivative(1, zeroed, p))) else None
    return None


class Rates:
    """Growth rates of perturbations of one uniform state at one value of the control."""

    def __init__(self, fl: Fields, c: float, u: np.ndarray):
        self.fl, self.c, self.u, self.p = fl, float(c), np.asarray(u, float), fl.params(c)
        self.J = fl.derivative(1, self.u, self.p)
        if not np.all(np.isfinite(self.J)):
            raise SpecError(f"the reaction has no finite derivative at the uniform state for {fl.control} = {c:g}")

    def L(self, k) -> np.ndarray:
        return self.J + self.fl.transport(k, self.p)

    def rate(self, k: float) -> complex:
        """The eigenvalue of L(k) with the largest real part (with the positive imaginary part of a pair)."""
        w = np.linalg.eigvals(self.L(k))
        top = w[np.argmax(w.real)]
        return complex(top.real, abs(top.imag))

    def short_wave(self) -> float:
        """A wavenumber beyond which the transport of every transported field exceeds the reaction tenfold."""
        scale = 1.0 + np.abs(self.J).max() + np.abs(self.fl.transport(0.0, self.p)).max()
        ks = np.geomspace(1e-5, 1e7, 481)
        T = np.abs(np.diagonal(self.fl.transport(ks, self.p) - self.fl.transport(0.0, self.p), axis1=1, axis2=2))
        moving = T[-1] > 0
        if not moving.any():
            raise SpecError("no field is transported: there is no dependence on space")
        ok = np.where(np.all(T[:, moving] >= 10 * scale, axis=1))[0]
        return float(ks[ok[0]]) if len(ok) else float(ks[-1])

    def spectrum(self, n: int = 400):
        K = self.short_wave()
        ks = np.unique(np.r_[0.0, np.geomspace(1e-4 * K, K, n // 2), np.linspace(0, K, n)])
        return ks, np.linalg.eigvals(self.L(ks)).real.max(axis=1)

    def peaks(self) -> List[Dict]:
        """Local maxima of the growth rate over the wavenumber, largest first; k = 0 counts when the rate falls there."""
        ks, r = self.spectrum()
        far = [self.rate(ks[-1] * s).real for s in (1.0, 3.0, 10.0)]
        if far[2] > far[0] + 1e-9 * (1 + abs(far[0])) and far[2] > 0:
            raise SpecError(f"short waves grow without limit at {self.fl.control} = {self.c:g}: the equations are not "
                            "well posed there")
        out = []
        tol = 1e-12 * (1 + np.abs(r).max())
        if r[0] >= r[1] - tol:
            out.append((0.0, r[0]))
        for i in range(1, len(ks) - 1):
            if r[i] > r[i - 1] + tol and r[i] >= r[i + 1]:
                m = minimize_scalar(lambda k: -self.rate(k).real, bounds=(ks[i - 1], ks[i + 1]), method="bounded",
                                    options={"xatol": 1e-11 * ks[-1]})
                out.append((float(m.x), float(-m.fun)))
        if not out:
            out.append((float(ks[np.argmax(r)]), float(r.max())))
        return [{"k": k, "rate": v, "frequency": self.rate(k).imag} for k, v in sorted(out, key=lambda x: -x[1])]


def growth(fl: Fields, c: float, start=None) -> Optional[Dict]:
    u = uniform_state(fl, c, start)
    if u is None:
        return None
    r = Rates(fl, c, u)
    return {"c": float(c), "u": u, "peaks": r.peaks(), "rates": r}


# ------------------------------------------------------------------------------------------------ onsets
def conserved(fl: Fields, rows: List[Dict]) -> bool:
    """A zero rate at k = 0 for every value of the control (a conserved quantity or a free shift)."""
    top = [np.min(np.abs(np.linalg.eigvals(r["rates"].L(0.0)))) / (1 + np.abs(r["rates"].J).max()) for r in rows]
    return bool(np.max(top) < 1e-9)


def _step(fl: Fields, last: Dict, c: float, halvings: int = 20) -> Optional[Dict]:
    """The state of ``last`` continued to the control value c, or to the last value it reaches when it ends before c;
    None when it does not continue at all. Newton's method can land on another uniform state where the followed one
    turns back, so every step must lead back to the state it started from; otherwise it is halved."""
    here, u = last["c"], last["u"]
    size = 1e-300 + max(np.max(np.abs(u)), 1e-6)
    step, least = c - here, abs(c - here) / 2 ** halvings
    reached = [(here, u)] if here == c else []
    while abs(c - here) > 0:
        to = c if abs(c - here) <= abs(step) * (1 + 1e-12) else here + step
        w = uniform_state(fl, to, u)
        back = None if w is None else uniform_state(fl, here, w)
        if back is not None and np.max(np.abs(back - u)) <= 1e-5 * size:
            here, u = to, w
            reached.append((here, u))
            size = max(size, np.max(np.abs(u)))
        elif abs(step) / 2 < least:
            break
        else:
            step /= 2
    for here, u in reversed(reached):
        try:
            return growth(fl, here, u)
        except SpecError:                                # the reaction has no finite derivative there
            pass
    return None


def followed(fl: Fields, state, start: float, c: float, steps: int = 40) -> Dict:
    """The uniform state that has the value ``state`` at the control value ``start``, continued to c, with its growth
    rates. A search at c that begins from the distant value can end on another uniform state."""
    g = growth(fl, start, np.asarray(state, float))
    for x in np.linspace(start, c, steps + 1)[1:]:
        g = None if g is None else _step(fl, g, float(x))
        if g is None or g["c"] != x:
            raise SpecError(f"the uniform state ends before {fl.control} = {c:g}")
    if g is None:
        raise SpecError(f"no uniform state at {fl.control} = {start:g}")
    return g


def scan(fl: Fields, points: int = 121) -> List[Dict]:
    """The uniform state and its growth rates over the control, followed from the supplied value to both ends or to
    the last value that the state reaches."""
    lo, hi = fl.range
    c0 = min(max(fl.p[fl.control], lo), hi)
    first = growth(fl, c0)
    if first is None:
        raise SpecError(f"no uniform state found from fields.uniform at {fl.control} = {c0:g}")
    grid = np.linspace(lo, hi, points)
    # inner values off the round ones, at which onsets and crossings of two uniform states tend to lie
    grid[1:-1] += 0.0137 * (hi - lo) / (points - 1)
    rows = [first]
    for side in (grid[grid > c0], grid[grid < c0][::-1]):
        last = first
        for c in side:
            last = _step(fl, last, c)
            if last is not None:
                rows.append(last)
            if last is None or last["c"] != c:
                break
    return sorted(rows, key=lambda r: r["c"])


def _signs(values, scale) -> List[int]:
    """The sign of each rate, 0 when it vanishes to rounding: an onset can fall on the supplied value of the control."""
    return [0 if abs(v) <= 1e-11 * s else (1 if v > 0 else -1) for v, s in zip(values, scale)]


def _changes(signs: List[int]):
    """Neighbouring rows with opposite signs, as (i, j, nearest row to start from); rows with sign 0 are passed over."""
    last = None
    for j, s in enumerate(signs):
        if s == 0:
            continue
        if last is not None and s != signs[last]:
            yield last, j, last if j == last + 1 else last + 1
        last = j


def _root(f, a: float, b: float, xtol: float) -> Optional[float]:
    """The zero of f between a and b, or None when f has the same sign at both. The scan passes from one uniform state to
    another where the two cross; the rates of the followed state then need not change sign between the two values."""
    fa, fb = f(a), f(b)
    if fa * fb > 0:
        return None
    return float(brentq(f, a, b, xtol=xtol, rtol=1e-14))


def onsets(fl: Fields, points: int = 121, rows: Optional[List[Dict]] = None) -> List[Dict]:
    """Every value of the control at which the largest growth rate crosses zero, in increasing order."""
    rows = scan(fl, points) if rows is None else rows
    if conserved(fl, rows):
        raise SpecError("a perturbation with k = 0 neither grows nor decays at any value of the control: a conserved "
                        "quantity or a free shift couples to the pattern, and the amplitude equations used here do "
                        "not hold")
    def top(c, near):
        g = _step(fl, near, c)
        return g if g is not None and g["c"] == c else None
    rate = lambda g: g["peaks"][0]["rate"]           # noqa: E731
    size = lambda g: 1 + np.abs(g["rates"].J).max()  # noqa: E731
    pairs = [(rows[i], rows[j], rows[m]) for i, j, m in _changes(_signs(map(rate, rows), map(size, rows)))]
    # an onset and its return between two scan values: a maximum of the rate just below zero, or a minimum just above
    for i in range(1, len(rows) - 1):
        a, m, b = rows[i - 1:i + 2]
        zero = 1e-11 * size(m)
        for s in (1, -1):
            if max(s * rate(a), s * rate(b)) < -zero and s * rate(m) <= zero and \
                    s * rate(m) >= max(s * rate(a), s * rate(b)):
                best = minimize_scalar(lambda c: -s * rate(top(c, m) or m), bounds=(a["c"], b["c"]), method="bounded",
                                       options={"xatol": 1e-9 * (fl.range[1] - fl.range[0])})
                mid = top(best.x, m)
                if mid is not None and s * rate(mid) > zero:
                    pairs += [(a, mid, m), (mid, b, m)]
    out = []
    for a, b, near in pairs:
        def f(c, near=near):
            g = top(c, near)
            if g is None:
                raise SpecError(f"the uniform state is lost near {fl.control} = {c:g}")
            return rate(g)
        c = _root(f, a["c"], b["c"], 1e-14 * (1 + abs(b["c"])))
        if c is None:
            continue
        c = 0.0 if abs(c) < 1e-13 * (fl.range[1] - fl.range[0]) else c
        g = top(c, near)
        lead, K = g["peaks"][0], g["rates"].short_wave()
        finite = lead["k"] > 1e-4 * K
        moving = lead["frequency"] > 1e-7 * (1 + np.abs(g["rates"].J).max())
        kind = ("wave" if finite else "uniform-oscillation") if moving else ("pattern" if finite else "uniform")
        out.append({"control": float(c), "unstable": "above" if rate(b) > 0 else "below", "kind": kind,
                    "k": lead["k"] if finite else 0.0, "frequency": lead["frequency"] if moving else 0.0,
                    "state": g["u"], "rates": g["rates"], "other_peaks": g["peaks"][1:]})
    return sorted(out, key=lambda o: o["control"])


# ------------------------------------------------------------------------------------------------ amplitude equations
def coefficients(r: Rates, k: float) -> Dict:
    """v, g and h at the wavenumber k, with phi scaled to 1 in its largest component. At the onset the rate of the mode
    is zero; at another control value the slaved fields are those of the actual state."""
    n, fl = r.fl.n, r.fl
    w, V = np.linalg.eig(r.L(k))
    i = int(np.argmax(w.real))
    if abs(w[i].imag) > 1e-7 * (1 + np.abs(w).max()):
        raise SpecError("the mode oscillates: the amplitude equations of a stationary pattern do not apply")
    phi = V[:, i].real
    phi = phi / phi[int(np.argmax(np.abs(phi)))]
    wl, U = np.linalg.eig(r.L(k).T)
    psi = U[:, int(np.argmin(np.abs(wl - w[i])))].real
    psi = psi / (psi @ phi)
    H, C = fl.derivative(2, r.u, r.p), fl.derivative(3, r.u, r.p)
    Q = lambda a, b: np.einsum("iab,a,b->i", H, a, b)    # noqa: E731
    q = Q(phi, phi)
    c3 = np.einsum("iabc,a,b,c->i", C, phi, phi, phi)
    v = float(psi @ q)
    w0, w2 = -np.linalg.solve(r.L(0.0), q), -0.5 * np.linalg.solve(r.L(2 * k), q)
    w3 = -np.linalg.solve(r.L(np.sqrt(3) * k), q)
    # response at k_c orthogonal to the critical mode: bordered system
    M = np.block([[r.L(k) - w[i].real * np.eye(n), phi[:, None]], [psi[None, :], np.zeros((1, 1))]])
    w1 = np.linalg.solve(M, np.r_[-(q - v * phi), 0.0])[:n]
    g = -float(psi @ (Q(phi, w0) + Q(phi, w2) + 0.5 * c3))
    h = -float(psi @ (Q(phi, w0) + Q(phi, w3) + Q(phi, w1) + c3))
    slaved = {"0": float(np.max(np.linalg.eigvals(r.L(0.0)).real)), "2k": r.rate(2 * k).real,
              "sqrt3 k": r.rate(np.sqrt(3) * k).real}
    if n > 1:
        slaved["k, next mode"] = float(np.sort(w.real)[-2])
    return {"v": v, "g": g, "h": h, "phi": phi, "psi": psi, "rate": float(w[i].real), "slaved_rates": slaved}


def selection(v: float, g: float, h: float) -> Dict:
    """Existence and stability of stripes and hexagons against each other, in terms of the growth rate sigma of one
    mode (perfect patterns at the critical wavelength)."""
    out: Dict = {"stripes": "smooth" if g > 0 else "jump", "hexagons": None}
    if g + 2 * h > 0:
        out["hexagons"] = "jump" if v != 0 else "smooth"
        out["hexagons_from"] = -v * v / (4 * (g + 2 * h))
        out["hexagon_jump"] = abs(v) / (g + 2 * h)          # amplitude on the stable branch at sigma = 0
        out["hexagons_until"] = v * v * (2 * g + h) / (h - g) ** 2 if h > g else None
    if g > 0:
        out["stripes_from"] = v * v * g / (h - g) ** 2 if h > g else None
    return out


def amplitudes(v: float, g: float, h: float, sigma: float) -> Dict[str, Optional[float]]:
    d = v * v + 4 * (g + 2 * h) * sigma
    return {"stripes": float(np.sqrt(sigma / g)) if g > 0 and sigma > 0 else None,
            "hexagons": float((abs(v) + np.sqrt(d)) / (2 * (g + 2 * h))) if g + 2 * h > 0 and d >= 0 else None}


def pattern(fl: Fields, o: Dict) -> Dict:
    """Coefficients, verdicts and ranges of the control for one stationary onset with a finite wavelength."""
    r, k, c = o["rates"], o["k"], o["control"]
    co = coefficients(r, k)
    step = 1e-5 * (fl.range[1] - fl.range[0])
    s = [Rates(fl, c + d, uniform_state(fl, c + d, o["state"])).rate(k).real for d in (-step, step)]
    slope = (s[1] - s[0]) / (2 * step)
    near = min(abs(x) for x in co["slaved_rates"].values())
    if abs(co["v"]) < 1e-6 * np.sqrt(near * (abs(co["g"]) + abs(co["h"]))):      # zero to the accuracy of k and c
        co["v"] = 0.0
    sel = selection(co["v"], co["g"], co["h"])
    at = lambda sigma: None if sigma is None else c + sigma / slope   # noqa: E731
    out = {**co, **sel, "sigma_slope": float(slope), "wavelength": 2 * np.pi / k,
           "ranges": {x: at(sel.get(x)) for x in ("hexagons_from", "hexagons_until", "stripes_from")},
           "slowest_slaved_rate": float(near), "strip_without_hexagons": 2 * np.pi / (np.sqrt(3) * k)}
    # the ranges follow from the cubic equations and hold while sigma stays far below the rates of the slaved modes
    out["ranges_reliable"] = {x: abs(sel[x]) < 0.1 * near for x in out["ranges"] if sel.get(x) is not None}
    return out


# ------------------------------------------------------------------------------------------------ size of the domain
def interval(fl: Fields, length: float, rows: List[Dict]) -> List[Dict]:
    """Onsets on an interval of the given length with walls that let nothing through (modes n pi / length)."""
    out = []

    def lead(g):
        r = g["rates"]
        n = np.arange(0, int(r.short_wave() * length / np.pi) + 2)
        if len(n) > 4000:
            raise SpecError("the interval holds more than 4000 modes: use the onset of the infinite system")
        v = np.linalg.eigvals(r.L(n * np.pi / length)).real.max(axis=1)
        j = int(np.argmax(v))
        return float(v[j]), int(n[j])
    vals = [lead(g)[0] for g in rows]
    for i, j, m in _changes(_signs(vals, [1 + np.abs(g["rates"].J).max() for g in rows])):
        def f(c, near=rows[m]):
            g = _step(fl, near, c)
            if g is None or g["c"] != c:
                raise SpecError(f"the uniform state is lost near {fl.control} = {c:g}")
            return lead(g)
        c = _root(lambda x: f(x)[0], rows[i]["c"], rows[j]["c"], 1e-12 * (1 + abs(rows[i]["c"])))
        if c is None:
            continue
        out.append({"control": float(c), "mode": f(c)[1], "unstable": "above" if vals[j] > 0 else "below"})
    return out


def band(r: Rates) -> Optional[Dict]:
    """Wavenumbers that grow at this value of the control, and the shortest interval that holds a growing mode."""
    ks, v = r.spectrum()
    up = np.where(v > 0)[0]
    if not len(up):
        return None
    f = lambda k: r.rate(k).real   # noqa: E731
    lo = 0.0 if up[0] == 0 else float(brentq(f, ks[up[0] - 1], ks[up[0]]))
    hi = float(brentq(f, ks[up[-1]], ks[up[-1] + 1])) if up[-1] + 1 < len(ks) else float(ks[-1])
    return {"from": lo, "to": hi, "one_band": bool(np.all(np.diff(up) == 1)), "shortest_interval": np.pi / hi}


def analyse(fl: Fields, points: int = 121, lengths=()) -> Dict:
    rows = scan(fl, points)
    found = onsets(fl, rows=rows)
    for o in found:
        if o["kind"] == "pattern":
            o["pattern"] = pattern(fl, o)
    here = growth(fl, fl.p[fl.control])
    return {"name": fl.name, "control": fl.control, "range": list(fl.range),
            "covered": [rows[0]["c"], rows[-1]["c"]], "onsets": found,
            "at_supplied_value": {"control": fl.p[fl.control], "state": here["u"], "peaks": here["peaks"][:3],
                                  "band": band(here["rates"])},
            "intervals": [{"length": float(L), "onsets": interval(fl, float(L), rows)} for L in lengths]}
