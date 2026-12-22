"""N identical copies that all exchange one variable: how they become different, and why three differ from two.

Every copy exchanges the variable u_j with every other copy at the rate k:

    du_i/dt = F(u_i) - k E_j sum_l (u_i - u_l),        i = 1 .. N.

At an equal state p the N - 1 independent differences grow at one rate lam, the largest eigenvalue of J - K E_j with
K = N k. Write u_i = p + a_i v + ..., sum_i a_i = 0, <.> for the mean over the copies. To third order

    da_i/dt = lam a_i + Q (a_i^2 - <a^2>) + (g_own + h_diff)(a_i^3 - <a^3>) + (h_shared - h_diff) <a^2> a_i,

    Q        = w . H(v, v) / 2                  quadratic term of one copy along the growing direction,
    g_own    = w . T(v, v, v) / 6               its cubic term,
    h_shared = w . H(y_0, v),   J y_0 = -H(v, v)/2                                 back-action of the shared state,
    h_diff   = w . H(y_1, v),   (J - K E_j) y_1 = -(H(v, v)/2 - Q v),  w . y_1 = 0    of the other differences.

Two copies have a = (A, -A). Then a_i^2 = <a^2>, the quadratic term is absent whatever the material, and the copies
separate continuously (`shared_state`). For a split of n copies against N - n, a = x and -r x with r = n / (N - n),

    lam + q x + c x^2 = 0,   q = Q (1 - r),   c = (g_own + h_diff)(1 - r + r^2) + (h_shared - h_diff) r.

An even split has q = 0. An uneven split with q != 0 and c < 0 jumps: at the onset lam = 0 the copies already differ by
|u_a - u_b| = |q / c| (1 + r), and the unequal state exists down to lam = -q^2 / (4 |c|), below the onset. This is the
quadratic resonance that puts hexagons before stripes in extended systems.

`balance` computes these numbers from the equations of one copy. `branch` solves the full equations of the split without
the expansion, and `stable` takes the spectrum of all N copies. `integrate` follows N copies from the equal state. The
expansion is local: it needs |q| small against |c| times the amplitude at which higher terms enter. Only the exchange of
every copy with every other is covered, not a ring or a chain, and splits into more than two groups are seen only by the
integration.
"""
from __future__ import annotations

from typing import Dict, List, Optional

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from .shared_state import _f, _jac, equal_state


def _index(real, var: str) -> int:
    names = list(real.spec["carrier"]["variables"]) if getattr(real, "spec", None) else None
    return names.index(var) if names else int(var)


def _leading(J, j, K):
    L = J.copy(); L[j, j] -= K
    ev = np.linalg.eigvals(L)
    return ev[np.argmax(ev.real)]


def onset(J, j: int, K: float) -> Optional[float]:
    """The value of N k nearest to K (by ratio) at which the growth rate of the differences changes sign."""
    grid = K * np.geomspace(1e-3, 1e3, 1201)
    y = np.array([_leading(J, j, x).real for x in grid])
    hits = [float(grid[i]) for i in np.where(y == 0)[0]]
    hits += [brentq(lambda x: _leading(J, j, x).real, grid[i], grid[i + 1], xtol=1e-13 * K, rtol=1e-13)
             for i in np.where(y[:-1] * y[1:] < 0)[0]]
    return min(hits, key=lambda x: abs(np.log(x / K))) if hits else None


def balance(real, var: str, rate: float, copies: int, mu=None, p=None) -> Dict[str, object]:
    """Growth rate at this rate of exchange, the onset, and the coefficients at the onset for every split."""
    if copies < 2:
        raise ValueError("at least two copies are needed")
    j, f, s, N = _index(real, var), _f(real, mu), float(real.carrier.scale or 1.0), int(copies)
    p = equal_state(real, mu) if p is None else np.asarray(p, float)
    if p is None:
        return {"status": "no stable state of one copy found"}
    n = len(p); J = _jac(f, p, 1e-6 * s); K = N * rate; lam = _leading(J, j, K)
    out: Dict[str, object] = {"exchanged": var, "rate": rate, "copies": N, "control": mu, "equal_state": p.tolist(),
                              "growth_rate": float(lam.real), "slowest_rate_of_one_copy": float(np.linalg.eigvals(J).real.max())}
    Kc = onset(J, j, K)
    if Kc is None:
        return {**out, "status": "the differences do not change stability at any rate within a factor 1000"}
    L = J.copy(); L[j, j] -= Kc
    ev, V = np.linalg.eig(L); o = int(np.argmax(ev.real))
    if abs(ev[o].imag) > 1e-6 * np.abs(ev).max():
        return {**out, "status": "the differences grow as an oscillation", "onset_rate": Kc / N, "frequency": float(abs(ev[o].imag))}
    v = V[:, o].real; v /= np.linalg.norm(v)
    el, W = np.linalg.eig(L.T); w = W[:, int(np.argmin(np.abs(el - ev[o])))].real; w /= w @ v
    slope = -float(w[j] * v[j])                       # d lam / d K
    h = 3e-3 * s

    def H(a, b):
        return (f(p + h * (a + b)) - f(p + h * (a - b)) - f(p - h * (a - b)) + f(p - h * (a + b))) / (4 * h * h)

    Hv = H(v, v); Q = float(w @ Hv) / 2
    T3 = (f(p + 2 * h * v) - 2 * f(p + h * v) + 2 * f(p - h * v) - f(p - 2 * h * v)) / (2 * h ** 3)
    y0 = -np.linalg.solve(J, Hv) / 2
    y1 = np.linalg.lstsq(np.vstack([L, w[None]]), np.append(-(Hv / 2 - Q * v), 0.0), rcond=None)[0]
    own, h0, h1 = float(w @ T3) / 6, float(w @ H(y0, v)), float(w @ H(y1, v))
    if abs(Q) < 1e-6 * (np.linalg.norm(w) * np.linalg.norm(Hv) / 2 + 1e-300):
        Q = 0.0                                       # zero to the accuracy of the differences
    out.update({"status": "the differences grow" if lam.real > 0 else "the differences do not grow", "onset_rate": Kc / N,
                "slope_of_the_growth_rate": slope * N, "direction": v.tolist(), "left_direction": w.tolist(),
                "quadratic": Q, "g_own": own, "h_shared": h0, "h_diff": h1, "splits": []})
    for m in range(1, N // 2 + 1):
        r = m / (N - m); q = Q * (1 - r); c = (own + h1) * (1 - r + r * r) + (h0 - h1) * r
        row: Dict[str, object] = {"split": [m, N - m], "q": q, "c": c}
        if q == 0:
            row["onset"] = "continuous" if c < 0 else "no limit near the equal state"
        elif c < 0:
            fold = -q * q / (4 * -c)
            row.update({"onset": "jump", "predicted_jump": abs(q / c) * (1 + r), "predicted_last_rate": Kc / N + fold / (slope * N)})
        else:
            row["onset"] = "jump, no limit near the equal state"
        disc = q * q - 4 * c * lam.real               # the larger state at this rate
        if c < 0 and disc >= 0:
            row["predicted_difference"] = float((abs(q) + disc ** 0.5) / (2 * -c) * (1 + r)) if q or lam.real > 0 else None
        out["splits"].append(row)
    return out


def _jacobians(f, U, h):
    """The Jacobians of one copy at the rows of U, from one evaluation of the drift."""
    M, n = U.shape; E = h * np.eye(n)
    F = np.asarray(f(np.concatenate([(U[:, None] + E).reshape(-1, n), (U[:, None] - E).reshape(-1, n)])), float)
    return np.swapaxes((F[:M * n] - F[M * n:]).reshape(M, n, n) / (2 * h), 1, 2)


def _solve(f, j, N, m, y, row, value, s):
    """Newton for the states y = (u_a, u_b, k) of the split m : N - m, closed by the linear condition row . y = value."""
    n = (len(y) - 1) // 2; ia, ib = j, n + j
    for _ in range(40):
        U = y[:2 * n].reshape(2, n); k = y[-1]; d = y[ia] - y[ib]
        F = np.append(np.asarray(f(U), float).ravel(), row @ y - value)
        F[ia] -= k * (N - m) * d; F[ib] += k * m * d
        A = np.zeros((2 * n + 1, 2 * n + 1)); A[:n, :n], A[n:2 * n, n:2 * n] = _jacobians(f, U, 1e-6 * s)
        A[ia, ia] -= k * (N - m); A[ia, ib] += k * (N - m); A[ia, -1] = -(N - m) * d
        A[ib, ib] -= k * m; A[ib, ia] += k * m; A[ib, -1] = m * d
        A[-1] = row
        try:
            step = np.linalg.solve(A, F)
        except np.linalg.LinAlgError:
            return None
        y = y - step
        if not np.all(np.isfinite(y)):
            return None
        if np.abs(step).max() < 1e-10 * s:
            return y
    return None


def leading_rate(f, j: int, N: int, m: int, y, s: float) -> float:
    """The largest growth rate of all N copies at the state y = (u_a, u_b, k) with m copies at u_a."""
    n = (len(y) - 1) // 2; A = np.zeros((N * n, N * n)); J = _jacobians(f, y[:2 * n].reshape(2, n), 1e-6 * s)
    for i in range(N):
        A[i * n:(i + 1) * n, i * n:(i + 1) * n] = J[0 if i < m else 1]
    A[j::n, j::n] += y[-1] * (np.ones((N, N)) - N * np.eye(N))
    return float(np.linalg.eigvals(A).real.max())


def branch(real, var: str, copies: int, split: int, b: Dict[str, object], mu=None, steps: int = 160,
           largest: Optional[float] = None) -> Dict[str, object]:
    """The unequal states of one split from the full equations, followed from the onset in the difference
    D = w . (u_a - u_b) of both signs. Returns the difference at the onset, the last rate at which the unequal state
    exists, the largest growth rate of all copies in the larger state at the onset and just before the last rate
    (negative: stable), and the states at the rate of `b` with theirs."""
    j, f, s, N, m = _index(real, var), _f(real, mu), float(real.carrier.scale or 1.0), int(copies), int(split)
    p, v, w = np.asarray(b["equal_state"]), np.asarray(b["direction"]), np.asarray(b["left_direction"])
    kc, k0, up, n, r = float(b["onset_rate"]), float(b["rate"]), float(b["slope_of_the_growth_rate"]) > 0, len(p), m / (N - m)
    row = next(x for x in b["splits"] if x["split"][0] == m)
    guess = max([x for x in (row.get("predicted_jump"), row.get("predicted_difference")) if x] or [s])
    largest = 4 * guess if largest is None else largest
    out: Dict[str, object] = {"split": [m, N - m], "states": []}
    along, only_k = np.concatenate([w, -w, [0.0]]), np.eye(2 * n + 1)[-1]
    for sign in ((1,) if m == N - m else (1, -1)):
        ys: List[np.ndarray] = []
        for D in sign * largest * np.linspace(1 / steps, 1, steps):
            x = D / (1 + r)
            y = np.concatenate([p + x * v, p - r * x * v, [kc]]) if not ys else (
                2 * ys[-1] - ys[-2] if len(ys) > 1 else ys[-1] + (ys[-1] - np.concatenate([p, p, [kc]])))
            y = _solve(f, j, N, m, y, along, D, s)
            if y is None or y[-1] <= 0:
                break
            ys.append(y)
        if len(ys) < 3:
            continue
        Y = np.array(ys); below = (Y[:, -1] - kc) * (1 if up else -1)          # < 0: the equal state is stable

        def refine(i, k):
            t = (k - Y[i, -1]) / (Y[i + 1, -1] - Y[i, -1])
            return _solve(f, j, N, m, Y[i] + t * (Y[i + 1] - Y[i]), only_k, k, s)
        i = int(np.argmin(below))
        if below[i] < -1e-6 * kc and 0 < i < len(Y) - 1:
            a, c0, d = below[i - 1:i + 2]; t = 0.5 * (a - d) / (a - 2 * c0 + d)
            out["last_rate"] = float(kc + (c0 - 0.25 * (a - d) * t) * (1 if up else -1))
            out["growth_before_the_last_rate"] = leading_rate(f, j, N, m, Y[i + 1], s)
            for l in range(i, len(Y) - 1):
                if below[l] < 0 <= below[l + 1]:
                    y = refine(l, kc)
                    if y is not None:
                        out["jump"] = float(np.linalg.norm(y[:n] - y[n:2 * n]))
                        out["growth_at_the_onset"] = leading_rate(f, j, N, m, y, s)
                    break
        for l in np.where((Y[:-1, -1] - k0) * (Y[1:, -1] - k0) <= 0)[0]:
            y = refine(int(l), k0)
            if y is None:
                continue
            d, g = y[:n] - y[n:2 * n], leading_rate(f, j, N, m, y, s)
            out["states"].append({"difference": d.tolist(), "size": float(np.linalg.norm(d)), "growth_rate": g, "stable": g < 0})
    return out


def integrate(real, var: str, rate: float, copies: int, mu=None, p=None, seed: int = 0, T: float = 1e5,
              start=None) -> Dict[str, object]:
    """N copies from the equal state with small random differences (or from `start`, one row per copy) until they
    rest, or to the time T: the copies can drift slowly between states that differ only at high order."""
    j, f, s, N = _index(real, var), _f(real, mu), float(real.carrier.scale or 1.0), int(copies)
    p = equal_state(real, mu) if p is None else np.asarray(p, float); n = len(p)
    y0 = p + 1e-3 * s * np.random.default_rng(seed).standard_normal((N, n)) if start is None else np.asarray(start, float)

    def g(t, y):
        u = y.reshape(N, n); F = np.array(f(u), float)
        F[:, j] -= rate * (N * u[:, j] - u[:, j].sum())
        return F.ravel()
    far = lambda t, y: np.abs(y).max() - 1e3 * s   # noqa: E731
    far.terminal = True
    y, t, span = y0.ravel(), 0.0, min(1000.0, T)
    while t < T:
        sol = solve_ivp(g, (0, span), y, method="LSODA", rtol=1e-9, atol=1e-12 * s, events=far, t_eval=[span])
        if sol.status != 0:
            return {"endpoint": "runs away" if sol.status == 1 else "not integrated"}
        y = sol.y[:, -1]; t += span; span = min(3 * span, T - t) if T > t else span
        if np.abs(g(0, y)).max() < 1e-10 * s:
            break
    u = y.reshape(N, n); groups: List[List[int]] = []
    for i in range(N):
        g0 = next((x for x in groups if np.abs(u[x[0]] - u[i]).max() < 1e-4 * s), None)
        groups.append([i]) if g0 is None else g0.append(i)
    size = max(float(np.linalg.norm(u[a] - u[c])) for a in range(N) for c in range(N))
    return {"endpoint": "rest" if np.abs(g(0, y)).max() < 1e-8 * s else "not at rest", "size": size,
            "groups": sorted(len(x) for x in groups), "states": u.tolist()}


def report(real, var: str, rate: float, copies: int, mu=None) -> Dict[str, object]:
    b = balance(real, var, rate, copies, mu)
    out: Dict[str, object] = {"balance": b}
    if b.get("splits"):
        out["branches"] = [branch(real, var, copies, x["split"][0], b, mu) for x in b["splits"]]
        out["from_the_equal_state"] = integrate(real, var, rate, copies, mu, b["equal_state"])
    return out


def markdown(name: str, r: Dict[str, object]) -> str:
    b = r["balance"]; num = lambda x: "none" if x is None else f"{x:.4g}"   # noqa: E731
    lines = [f"# {b.get('copies')} copies of {name}, each exchanging {b.get('exchanged')} with every other at rate {num(b.get('rate'))}", "",
             f"- growth of the differences: {num(b.get('growth_rate'))} ({b.get('status')}); onset at rate {num(b.get('onset_rate'))}"]
    if "branches" not in r:
        return "\n".join(lines) + "\n"
    lines += [f"- quadratic coefficient Q = {num(b['quadratic'])}; cubic: the copy itself {num(b['g_own'])}, the shared state "
              f"{num(b['h_shared'])}, the other differences {num(b['h_diff'])}", "",
              "| split | how it separates | difference at the onset: predicted, solved | last rate of the unequal state: predicted, solved "
              "| larger state stable: at the onset, before the last rate | states at this rate (difference) |",
              "| --- | --- | --- | --- | --- | --- |"]
    for x, y in zip(b["splits"], r["branches"]):
        st = "; ".join(f"{num(z['size'])} {'stable' if z['stable'] else 'unstable'}" for z in y["states"]) or "none"
        jump = x["onset"].startswith("jump")
        yes = lambda g: "not found" if g is None else ("yes" if g < 0 else "no")   # noqa: E731
        lines.append(f"| {x['split'][0]} : {x['split'][1]} | {x['onset']} | "
                     + (f"{num(x.get('predicted_jump'))}, {num(y.get('jump'))} | {num(x.get('predicted_last_rate'))}, {num(y.get('last_rate'))} | "
                        f"{yes(y.get('growth_at_the_onset'))}, {yes(y.get('growth_before_the_last_rate'))}"
                        if jump else "0 | the onset | see the states") + f" | {st} |")
    e = r["from_the_equal_state"]
    lines += ["", f"- from the equal state with small random differences: {e.get('endpoint')}, largest difference {num(e.get('size'))}, "
              f"groups of {e.get('groups')}"]
    return "\n".join(lines) + "\n"
