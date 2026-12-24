"""Stripes and hexagons of finite amplitude, followed along the control, and their stability on the hexagonal lattice.

The amplitude equations of ``onset`` hold beside the onset. Here the stationary patterns themselves are computed: the
fields are expanded in the plane waves m1 b1 + m2 b2 of the hexagonal lattice with |b1| = |b2| = k_c, a stripe with the
waves (m, 0) and a hexagonal pattern with full sixfold stars. Newton's method and arclength continuation follow each
pattern from the onset, also around turning points. Its stability is the largest growth rate over all perturbations
on the same lattice, which contain the change from stripes to hexagons and back.
"""
from __future__ import annotations

from typing import Dict, List, Optional

import numpy as np

from scipy.optimize import brentq, minimize_scalar

from .onset import amplitudes, followed, pattern
from .spec import Fields, SpecError

NAMES = {"stripes": "stripes", "hexagons+": "hexagons, maxima of {v} on a triangular lattice",
         "hexagons-": "hexagons, minima of {v} on a triangular lattice"}


class Lattice:
    """Plane waves of the hexagonal lattice up to R k_c, on a grid of the unit cell."""

    def __init__(self, k: float, R: int):
        self.k, self.R = k, R
        self.N = N = 4 * ((3 * R) // 4 + 1)
        m = [(a, b) for a in range(-R - 2, R + 3) for b in range(-R - 2, R + 3) if a * a + b * b + a * b <= R * R]
        self.modes = np.array(m)
        self.k2 = k * k * (self.modes[:, 0] ** 2 + self.modes[:, 1] ** 2 + self.modes[:, 0] * self.modes[:, 1])
        th = 2 * np.pi * np.arange(N) / N
        self.th = np.array([x.ravel() for x in np.meshgrid(th, th, indexing="ij")])
        # half of the waves (the other half are their opposites) and the zero wave, for the even and odd perturbations
        keep = [i for i, (a, b) in enumerate(m) if (a, b) > (0, 0)]
        half = np.vstack([np.zeros((1, 2), int), self.modes[keep]])
        self._half2 = np.r_[0.0, self.k2[keep]]
        d, e = (half[:, None, :] - q * half[None, :, :] for q in (1, -1))
        self._d, self._e = ((x[..., 0] % N, x[..., 1] % N) for x in (d, e))

    def basis(self, planform: str):
        """Functions with the symmetry of the planform (rows), projection weights, and k^2 of each function."""
        def orbit(m):
            if planform == "stripes":
                return {m, (-m[0], -m[1])}
            o = set()
            for q in (m, (m[1], m[0])):
                for _ in range(6):
                    o.add(q)
                    q = (-q[1], q[0] + q[1])
            return o
        orbits, seen = [], set()
        for m, k2 in sorted(zip(map(tuple, self.modes.tolist()), self.k2), key=lambda x: (round(x[1], 9), x[0])):
            if m in seen or (planform == "stripes" and m[1] != 0):
                continue
            o = orbit(m)
            seen |= o
            orbits.append((o, k2))
        B = np.array([sum(np.cos(a * self.th[0] + b * self.th[1]) for a, b in o) for o, _ in orbits])
        W = B / (np.array([len(o) for o, _ in orbits])[:, None] * B.shape[1])
        return B, W, np.array([k2 for _, k2 in orbits])

    def rates(self, fl: Fields, U, p) -> np.ndarray:
        """Growth rates of all perturbations on the lattice around the stationary pattern U. The pattern is even, so
        even and odd perturbations separate."""
        n, M = fl.n, len(self._half2)
        J = fl.jacobian(U, p).reshape(n, n, self.N, self.N)
        F = np.fft.fft2(J).real / self.N ** 2
        D, E = F[:, :, self._d[0], self._d[1]], F[:, :, self._e[0], self._e[1]]
        T = np.moveaxis(fl.transport(np.sqrt(self._half2), p), 0, -1)
        out = []
        for s in (1, -1):
            A = D + s * E
            A[:, :, np.arange(M), np.arange(M)] += T
            if s == 1:
                A[:, :, :, 0] *= 0.5                         # the zero wave is its own opposite
                A[:, :, 0, 0] += 0.5 * T[:, :, 0]
                out.append(A.transpose(0, 2, 1, 3).reshape(n * M, n * M))
            else:
                out.append(A[:, :, 1:, 1:].transpose(0, 2, 1, 3).reshape(n * (M - 1), n * (M - 1)))
        return np.concatenate([np.linalg.eigvals(A) for A in out])


class Branch:
    def __init__(self, fl: Fields, planform: str, k: float, lead: int, R: int):
        self.fl, self.planform, self.lead = fl, planform, lead
        self.sign = -1.0 if planform == "hexagons-" else 1.0
        self.lat = Lattice(k, R)
        self.B, self.W, self.k2 = self.lat.basis("stripes" if planform == "stripes" else "hexagons")
        self.m = len(self.k2)
        self.shifts = 1 if planform == "stripes" else 2       # neutral translations

    def split(self, z):
        return z[:-1].reshape(self.fl.n, self.m), float(z[-1])

    def residual(self, z) -> np.ndarray:
        a, c = self.split(z)
        p = self.fl.params(c)
        T = self.fl.transport(np.sqrt(self.k2), p)
        return (self.fl.reaction(a @ self.B, p) @ self.W.T + np.einsum("mij,jm->im", T, a)).ravel()

    def matrix(self, z) -> np.ndarray:
        a, c = self.split(z)
        n, m = self.fl.n, self.m
        p = self.fl.params(c)
        J = self.fl.jacobian(a @ self.B, p)
        A = np.einsum("mx,ijx,lx->imjl", self.W, J, self.B, optimize=True)
        A[:, np.arange(m), :, np.arange(m)] += self.fl.transport(np.sqrt(self.k2), p)
        e = 1e-6 * (self.fl.range[1] - self.fl.range[0])
        dc = (self.residual(np.r_[z[:-1], c + e]) - self.residual(np.r_[z[:-1], c - e])) / (2 * e)
        return np.c_[A.reshape(n * m, n * m), dc]

    def newton(self, z, row, value) -> Optional[np.ndarray]:
        """Solve residual = 0 with the linear condition row z = value."""
        for i in range(12):
            r = np.r_[self.residual(z), row @ z - value]
            if not np.all(np.isfinite(r)):
                return None
            try:
                d = np.linalg.solve(np.r_[self.matrix(z), row[None, :]], -r)
            except np.linalg.LinAlgError:
                return None
            z = z + d
            if not np.all(np.isfinite(z)):
                return None
            if np.max(np.abs(d[:-1])) < 1e-10 * (1 + np.max(np.abs(z[:-1]))) and \
                    abs(d[-1]) < 1e-10 * (1 + abs(z[-1])):
                self.steps = i + 1
                return z
        return None

    def amplitude(self, z) -> float:
        """Half the coefficient of the critical wave in the leading field: A of the amplitude equations."""
        return float(self.split(z)[0][self.lead, 1])

    def top(self, z) -> float:
        """Largest growth rate on the lattice, without the neutral shifts of the pattern."""
        a, c = self.split(z)
        w = self.lat.rates(self.fl, a @ self.B, self.fl.params(c))
        w = w[np.argsort(np.abs(w))][self.shifts:]
        return float(w.real.max())

    def tail(self, z) -> float:
        a, _ = self.split(z)
        far = self.k2 > (0.8 * self.lat.R * self.lat.k) ** 2
        return float(np.max(np.abs(a[:, far])) / np.max(np.abs(a[:, 1:])))

    def follow(self, o: Dict, points: int = 90) -> List[Dict]:
        """From the onset to the end of the control range, by arclength."""
        co, n, m = o["pattern"], self.fl.n, self.m
        g, h, v = co["g"], co["h"], co["v"]
        lo, hi = self.fl.range
        beside = o["control"]
        # a first amplitude at which the cubic terms change the rate by a thousandth of the slaved rates
        S0 = 0.03 * np.sqrt(co["slowest_slaved_rate"] / (abs(g) + abs(h)))
        row = np.zeros(n * m + 1)
        row[self.lead * m + 1] = 1.0

        def first(S):
            z = np.zeros(n * m + 1)
            a = z[:-1].reshape(n, m)
            a[:, 0], a[:, 1] = o["state"], S * co["phi"]
            s = g * S * S if self.planform == "stripes" else (g + 2 * h) * S * S - v * S
            z[-1] = beside + s / co["sigma_slope"]
            return self.newton(z, row, S)
        z0, z1 = first(self.sign * S0), first(self.sign * 1.2 * S0)
        if z0 is None or z1 is None:
            return []
        out = [self.point(z0), self.point(z1)]
        w = np.r_[np.full(n * m, 1.0 / max(np.max(np.abs(o["state"])), np.sqrt(co["slowest_slaved_rate"]
                  / (abs(g) + abs(h))))), 1.0 / (hi - lo)]
        ds = np.linalg.norm((z1 - z0) * w)
        while len(out) < points:
            t = (z1 - z0) * w
            t = t / np.linalg.norm(t)
            z = None
            while ds > 1e-9:
                guess = z1 + ds * t / w
                z = self.newton(guess, t * w, (t * w) @ guess)
                if z is not None and np.linalg.norm((z - guess) * w) < 0.5 * ds:
                    break
                z, ds = None, ds / 2
            if z is None or not lo <= z[-1] <= hi:
                if z is None:
                    break
                e = np.zeros_like(row)
                e[-1] = 1.0
                z = self.newton(z, e, lo if z[-1] < lo else hi)
                if z is not None:
                    out.append(self.point(z))
                break
            if self.sign * self.amplitude(z) < 0.5 * S0:      # back at the uniform state
                break
            out.append(self.point(z))
            z0, z1 = z1, z
            ds = min(ds * (1.4 if self.steps <= 4 else 0.8), 0.04)
        return out

    def point(self, z) -> Dict:
        return {"c": float(z[-1]), "amplitude": self.amplitude(z), "tail": self.tail(z), "z": z}

    def at(self, pts: List[Dict], c: float) -> List[Dict]:
        """All points of a followed branch at the control value c."""
        out = []
        e = np.zeros(self.fl.n * self.m + 1)
        e[-1] = 1.0
        for a, b in zip(pts, pts[1:]):
            if (a["c"] - c) * (b["c"] - c) <= 0 and a["c"] != b["c"]:
                s = (c - a["c"]) / (b["c"] - a["c"])
                z = self.newton(a["z"] + s * (b["z"] - a["z"]), e, c)
                if z is not None:
                    out.append({**self.point(z), "top": self.top(z)})
        return out

    def fold(self, pts: List[Dict], before: float) -> Optional[Dict]:
        """The turning point of the branch farthest before the onset (before = -1 below, 1 above), or None."""
        i = int(np.argmax([before * p["c"] for p in pts]))
        if i in (0, len(pts) - 1):
            return pts[i] if i else None
        best = [pts[i]]
        t = pts[i + 1]["z"] - pts[i - 1]["z"]
        size = np.linalg.norm(t)

        def f(s):
            guess = pts[i - 1]["z"] + s * t
            z = self.newton(guess, t / size, t @ guess / size)
            if z is None:
                return -before * pts[i]["c"]
            if before * z[-1] > before * best[0]["c"]:
                best[0] = self.point(z)
            return -before * float(z[-1])
        minimize_scalar(f, bounds=(0.0, 1.0), method="bounded", options={"xatol": 1e-5})
        return best[0]

    def crossing(self, a: Dict, b: Dict) -> Dict:
        """The point between two neighbours of the branch at which the largest rate changes sign."""
        t = b["z"] - a["z"]
        size = np.linalg.norm(t)
        best = [a if abs(a["top"]) < abs(b["top"]) else b]

        def f(s):
            if s in (0.0, 1.0):
                return (a, b)[int(s)]["top"]
            guess = a["z"] + s * t
            z = self.newton(guess, t / size, t @ guess / size)
            if z is None:
                raise ValueError
            q = self.point(z)
            q["top"] = self.top(z)
            if abs(q["top"]) < abs(best[0]["top"]):
                best[0] = q
            return q["top"]
        try:
            brentq(f, 0.0, 1.0, xtol=1e-6)
        except ValueError:                                   # Newton failed between the two points: keep the nearer end
            pass
        return best[0]


def stable_pieces(br: Branch, pts: List[Dict], onset: float) -> List[Dict]:
    """Stable stretches of a branch, each with its two ends; one that includes the first point starts at the onset."""
    out, start = [], None
    for i, p in enumerate(pts):
        if p["top"] < 0 and start is None:
            start = {**p, "c": onset, "amplitude": 0.0} if i == 0 else br.crossing(pts[i - 1], p)
        if p["top"] >= 0 and start is not None:
            out.append((start, br.crossing(pts[i - 1], p)))
            start = None
    if start is not None:
        out.append((start, pts[-1]))
    lo, hi = br.fl.range
    rows = []
    for a, b in out:
        ends = sorted((a, b), key=lambda q: q["c"])
        rows.append({"from": ends[0]["c"], "to": ends[1]["c"], "amplitudes": [ends[0]["amplitude"], ends[1]["amplitude"]],
                     "reaches_end_of_range": bool(ends[1]["c"] >= hi - 1e-9 * (hi - lo)
                                                  or ends[0]["c"] <= lo + 1e-9 * (hi - lo))})
    return rows


def onset_at(fl: Fields, o: Dict, k: float) -> Dict:
    """The onset of the single wavenumber k beside the onset ``o`` of the infinite system."""
    s = 1.0 if o["unstable"] == "above" else -1.0
    end = fl.range[1] if s > 0 else fl.range[0]

    last = [o["control"], o["state"]]

    def rate(c):
        try:
            g = followed(fl, last[1], last[0], float(c), 1)
        except SpecError:
            return None
        last[:] = g["c"], g["u"]
        return g["rates"].rate(k).real
    a = o["control"]
    if rate(a) >= 0:
        raise SpecError(f"the wavenumber {k:g} does not become unstable after the critical one")
    for b in np.linspace(a, end, 61)[1:]:
        r = rate(b)
        if r is None:
            break
        if r > 0:
            c = brentq(rate, a, b, xtol=1e-13 * (1 + abs(b)))
            g = followed(fl, last[1], last[0], float(c), 1)
            new = {**o, "control": float(c), "k": float(k), "state": g["u"], "rates": g["rates"]}
            new["pattern"] = pattern(fl, new)
            return new
        a = b
    raise SpecError(f"the wavenumber {k:g} does not grow in the range of the control")


def planforms(fl: Fields, o: Dict, points: int = 90, waves=(5, 8, 11)) -> Dict:
    """Stripes and both kinds of hexagons from one stationary onset, with the ranges of the control in which each is
    stable against all perturbations on the hexagonal lattice of the same wavelength."""
    lead = int(np.argmax(np.abs(o["pattern"]["phi"])))
    out: Dict = {"leading_field": fl.variables[lead], "k": o["k"], "onset": o["control"], "planforms": {}}
    for name in NAMES:
        for R in waves:
            br = Branch(fl, name, o["k"], lead, R)
            pts = br.follow(o, points)
            if pts and max(p["tail"] for p in pts) < 2e-3:
                break
        for p in pts:
            p["top"] = br.top(p["z"])
        if not pts:
            out["planforms"][name] = {"points": [], "stable": [], "complete": False}
            continue
        before = -1.0 if o["unstable"] == "above" else 1.0
        fold = br.fold(pts, before)
        beyond = fold is not None and before * (fold["c"] - o["control"]) > 1e-9 * (fl.range[1] - fl.range[0])
        lo, hi = fl.range
        end = pts[-1]["c"]
        out["planforms"][name] = {
            "points": [{k: p[k] for k in ("c", "amplitude", "top")} for p in pts], "stable": stable_pieces(br, pts, o["control"]),
            "exists_before_onset_from": fold["c"] if beyond else None,
            "waves_up_to": R, "tail": max(p["tail"] for p in pts),
            "complete": bool(min(abs(end - lo), abs(end - hi)) < 1e-9 * (hi - lo)), "_branch": br, "_points": pts}
    return out


def check_near_onset(o: Dict, pf: Dict) -> Dict[str, float]:
    """Relative difference between the computed patterns and the amplitude equations at the smallest amplitudes."""
    co, out = o["pattern"], {}
    for name, b in pf["planforms"].items():
        if not b["points"] or name == "hexagons-":
            continue
        q = b["points"][1]
        S = q["amplitude"]
        s = co["g"] * S * S if name == "stripes" else (co["g"] + 2 * co["h"]) * S * S - co["v"] * S
        out[name] = float(abs((q["c"] - o["control"]) * co["sigma_slope"] - s) / max(abs(s), 1e-300))
    return out


__all__ = ["Branch", "Lattice", "NAMES", "amplitudes", "onset_at", "planforms", "stable_pieces", "check_near_onset"]
