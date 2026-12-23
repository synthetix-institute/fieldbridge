"""The construction step, run automatically on a target realization.

  1  carrier      the target's state space Xi_t (given by the realization).
  2  generator    where the target's drift supplies kappa < 0: write points located by continuation along its
                  control parameter and along a bounded write field; at each, the drift along the critical
                  direction reduced onto the slow manifold, ds/dt = a0 + a1 s + a2 s^2 + a3 s^3.
  3  obstruction  Delta, the difference between that drift and the pitchfork generator eps s - s^3 + h:
                  a quadratic term (a one-sided write), a bias carried by the control, a positive cubic (no
                  saturation near the write point), a vanishing cubic (saturation at a higher order, as in a Kerr
                  parametric oscillator at zero detuning), a rotating crossing (Hopf), or several directions that become
                  critical together (a degenerate critical mode, as in a ring that its symmetry makes degenerate,
                  where the critical eigenspace is not a line). -Delta is what the material must add. When the
                  realization names further material parameters, the point at which the quadratic term vanishes
                  (a cusp) is solved for, within the bounds the specification declares for the parameters, together
                  with the direction of a sweep through it that carries no bias;
                  the normal form along that sweep is then recomputed.

For a write point that realizes the generator, the swept-write law of the source,
P = Phi(pi^{1/4} h_s / (sqrt(D_s) r^{1/4})) (Kondepudi and Nelson), is transferred with h_s and D_s projected on
the critical direction and r the rate at which the sweep drives a1, and checked by simulating the target. Where no
symmetry forbids it, a sweep can itself favour one state (a straight sweep through a cusp does); the test is then run
with the bias toward each state, and the response to the bias (the law constant) is separated from that offset.
"""
from __future__ import annotations

from dataclasses import replace
from math import erf, sqrt
from typing import Dict, List, Optional, Sequence

import numpy as np

from . import analysis as an
from .identity import Realization

TOL = 0.1


def obstruction(nf: Dict) -> Dict[str, object]:
    """Difference between the target's reduced drift and the pitchfork generator, and what cancels it."""
    if nf.get("hopf"):
        return {"hopf": True, "asymmetric": False, "biased": False, "subcritical": False, "realizes_generator": False,
                "terms": {"rotation frequency": nf["omega"]},
                "required": ["The critical eigenvalues cross as a complex pair: the unwritten state starts to oscillate "
                             "and no state is chosen. A memory needs the loop of couplings to compose to a map with a "
                             "fixed point (a positive loop), or reciprocal couplings."]}
    k = int(nf.get("critical_dimension", 1))
    if k > 1:
        # the coefficients along one direction of the critical eigenspace do not decide the write
        terms = {"degenerate critical mode": k}
        lead = nf.get("leading_term")
        if (nf.get("critical_plane") or {}).get("cubic_vanishes"):
            terms["vanishing cubic" + (f" (leading term of order {lead['order']})" if lead else "")] = (
                float(lead["coefficient"]) if lead else 0.0)
        return {"hopf": False, "degenerate": True, "asymmetric": False, "biased": False, "subcritical": False,
                "realizes_generator": False, "terms": terms,
                "required": [f"{k} directions become critical together, as the twisted modes of a ring of an odd number "
                             f"of cells do by the symmetry of the ring: the write chooses a direction in a "
                             f"{k}-dimensional critical eigenspace, not one of two states, and the drift reduced to one "
                             f"coordinate does not describe it. A pitchfork of one component needs the degeneracy "
                             f"lifted, by a difference between the elements that splits the critical eigenvalues by "
                             f"more than the resolution of the continuation."]}
    kind = str(nf.get("kind", ""))
    if kind.startswith("degenerate:") or kind.startswith("degenerate cubic"):
        # neither the quadratic nor the cubic term is resolved: the cubic does not describe the write
        lead = nf.get("leading_term")
        base = {"hopf": False, "degenerate_cubic": True, "asymmetric": False, "biased": False, "subcritical": False,
                "realizes_generator": False}
        if lead is None:
            return {**base, "terms": {"vanishing drift along the critical direction": 0.0},
                    "required": ["The drift vanishes along the critical direction to the resolution of the reduction: "
                                 "the write point is a line of states and no state is chosen. A term that restores "
                                 "along that direction is required."]}
        n, c = int(lead["order"]), float(lead["coefficient"])
        grows = (f"saturates at order {n}, with an amplitude that grows as eps^(1/{n - 1})" if c < 0 and n % 2 else
                 f"does not saturate at order {n}, and the state leaves the write point")
        return {**base, "terms": {f"vanishing cubic (leading term of order {n})": c},
                "required": [f"The quadratic and cubic terms of the reduced drift vanish at the write point and the "
                             f"leading term is {c:.3g} s^{n}: the write {grows}. Its canonical form is not the pitchfork "
                             f"eps s - s^3 + h, and the swept-write test, which sets the noise by Gamma = D_s |a3| / r, "
                             f"is not defined. A parameter that makes the cubic coefficient negative restores the "
                             f"pitchfork."]}
    asym, biased = nf["asymmetry"] > TOL, nf["bias"] > TOL
    sub = (not asym) and nf["a3"] > 0
    terms, req = {}, []
    if asym:
        terms["quadratic a2"] = nf["a2"]
        req.append("A quadratic term makes the write one-sided (a threshold): the material must supply the mirror "
                   "term -a2 s^2, from a symmetric partner of the critical mode or a second parameter tuned to the cusp.")
    if biased:
        terms["bias per unit control"] = nf["bias_along_mode"]
        req.append("Changing the control also pushes the critical mode, so a sweep writes a fixed state: the protocol "
                   "must add the opposite field, or the material must be symmetric under reversal of the mode.")
    if sub:
        terms["cubic a3 > 0"] = nf["a3"]
        req.append("The cubic term does not saturate the instability, so the state jumps to a distant branch: a "
                   "saturating term (a finite resource, Hill saturation, an anisotropy) is required for a local write.")
    if not req:
        req.append("No obstruction: along the critical direction the target realizes the pitchfork generator "
                   "eps s - |a3| s^3 + h, with eps proportional to the distance of the control from its critical value.")
    return {"hopf": False, "asymmetric": asym, "biased": biased, "subcritical": sub,
            "realizes_generator": not (asym or biased or sub), "terms": terms, "required": req}


def along_path(real: Realization, origin: Dict[str, float], direction: Dict[str, float]) -> Realization:
    """The realization with its parameters moved together, p = origin + t direction; t is the new control."""
    base = real

    def drift(q, p):
        moved = {**p, **{k: origin[k] + p["t"] * direction[k] for k in origin}}
        return base.drift(q, moved)

    r = replace(real, name=real.name + " along a combined sweep", drift=drift, potential=None,
                params={**real.params, **origin, "t": 0.0}, control="t", control_range=(-1.0, 1.0))
    return r


def along_curved_path(real: Realization, origin: Dict[str, float], direction: Dict[str, float], curvature: float,
                      normal: Optional[Dict[str, float]] = None) -> Realization:
    """The realization with its parameters moved together along a curve through `origin`,
    p = origin + t direction + curvature t^2 normal; t is the new control. For two parameters the normal is the
    direction turned by a right angle in their plane, (-d_2, d_1), unless one is given."""
    keys = list(origin)
    if normal is None:
        if len(keys) != 2:
            raise ValueError("a curved path needs a normal direction when more than two parameters move")
        a_, b_ = keys
        normal = {a_: -float(direction[b_]), b_: float(direction[a_])}
    base = real

    def drift(q, p):
        t = p["t"]
        moved = {**p, **{k: origin[k] + t * direction[k] + curvature * t * t * normal[k] for k in origin}}
        return base.drift(q, moved)

    return replace(real, name=real.name + f" along a curved sweep (curvature {curvature:g})", drift=drift,
                   potential=None, params={**real.params, **origin, "t": 0.0}, control="t", control_range=(-1.0, 1.0))


def _null_vectors(J):
    if not np.all(np.isfinite(J)):
        raise np.linalg.LinAlgError("non-finite Jacobian")
    U, S, Vt = np.linalg.svd(J)
    vec, w = Vt[-1], U[:, -1]
    if float(w @ vec) < 0:
        w = -w
    return vec, w


def domain(real: Realization, name: str):
    """The interval a parameter may take (Realization.bounds), (-inf, inf) where none is declared."""
    lo, hi = real.bounds.get(name, (None, None))
    return (-np.inf if lo is None else float(lo)), (np.inf if hi is None else float(hi))


def bound_text(real: Realization, name: str) -> str:
    """The bound of a parameter as an inequality, "kappa >= 0"."""
    lo, hi = real.bounds.get(name, (None, None))
    if lo is not None and hi is not None:
        return f"{lo:g} <= {name} <= {hi:g}"
    return f"{name} >= {lo:g}" if lo is not None else f"{name} <= {hi:g}"


def _fold_equations(real, param, second, h):
    """Residuals of a write point (F = 0, det J = 0) and its quadratic coefficient a2 along the null direction."""
    def a2_of(q, over, vec_ref=None):
        J = an.jacobian(real, q, over)
        vec, w = _null_vectors(J)
        if vec_ref is not None and float(vec @ vec_ref) < 0:
            vec, w = -vec, -w
        F = real.F(q, **over)
        d2 = (real.F(q + h * vec, **over) + real.F(q - h * vec, **over) - 2 * F) / h ** 2
        return 0.5 * float(w @ d2) / max(abs(float(w @ vec)), 1e-12), vec

    def fold(y, pv):
        n = y.size - 1
        q, over = y[:n], {param: y[n], second: pv}
        res = np.concatenate([real.F(q, **over), [np.linalg.det(an.jacobian(real, q, over))]])
        return res if np.all(np.isfinite(res)) else np.full(n + 1, 1e3)

    return fold, a2_of


CUSP_TIE = 1e-2  # |a2| relative to its start below which a direction counts as having reached a cusp
FOLD_RANGE = 4.0  # a fold is followed over this change of the second parameter, in units of max(|p0|, 1), before the
                  # two directions are compared ...
FAR_RANGE = 100.0  # ... and over this one where neither direction has reached a cusp by then. A parameter that starts at
                   # zero, as a detuning, gives no scale of its own, and its cusp can lie at the scale of another rate.
                   # The steps grow by 1.3, so that the longer range costs some ten steps more
SAME_DISTANCE = 1e-2  # two cusps whose distances from the starting value differ by less than this share are at equal distance


def _follow_fold(real, param, second, q0, v0, p0, h, max_steps: int = 400, stops: Optional[List[Dict]] = None,
                 bounded: bool = True):
    """Follow the write point (a fold) as the second parameter changes, in both directions, until its quadratic
    coefficient a2 changes sign or nearly vanishes. |a2| need not fall at the first step, so each direction is
    followed over its whole range before the directions are compared. Returns the point nearest the cusp.

    The range is FOLD_RANGE. Where no direction has reached a cusp within it, the directions that ended at the range
    are continued to FAR_RANGE. Over that distance a2 can also decay without a cusp, so a continued direction counts
    only where a2 changes sign or where the fold ends, with |a2| below CUSP_TIE times its value at the start; if none
    does, the point reached within FOLD_RANGE stands. A change of sign counts only where a2 is that small on both sides
    of it: the two folds that meet at a cusp have a2 of opposite sign, and a long step can land on the other one.

    Where both directions reach a cusp, that is, end with |a2| below CUSP_TIE times its value at the start, the
    smaller |a2| decides nothing: next to a cusp the fold equations turn singular, so one direction can step across
    a2 = 0 while the other stalls just short of it, and which ends nearer zero is set by the steps and by rounding.
    This happens wherever the second parameter enters the steady states only through its square (a loss rate, a
    detuning), which places two mirror cusps at +-p*. The cusp reached by the smaller change of the second parameter
    from its starting value is then returned, and of two at equal distance (SAME_DISTANCE) the one at the larger value
    (for mirror cusps, the non-negative parameter).

    The bounds of the realization are not crossed: a step past a bound of the second parameter is shortened to end on
    it, and the direction stops there; a direction also stops before a step that would take the control past its
    bound. Each direction that stops at a bound without a change of sign of a2 is appended to `stops`, with the last
    point of the fold it reached. With bounded=False the bounds are ignored."""
    from scipy.optimize import root
    fold, a2_of = _fold_equations(real, param, second, h)
    y = np.concatenate([np.asarray(q0, float), [v0]])
    n = y.size - 1
    try:
        a2_0, vec0 = a2_of(y[:n], {param: v0, second: p0})
    except np.linalg.LinAlgError:
        return None
    lo, hi = domain(real, second) if bounded else (-np.inf, np.inf)
    c_lo, c_hi = domain(real, param) if bounded else (-np.inf, np.inf)
    scale, tie = max(abs(p0), 1.0), CUSP_TIE * abs(a2_0)

    def follow(d, reach):
        """Continue the direction d until the second parameter has changed by more than `reach`, or the fold ends.
        d["end"] says how it ended: "range", "stalled", "bound", "crossed" (a2 through zero) or "lost"."""
        yy, pv, a2p, vref, dp, best = d["y"], d["p"], d["a2"], d["vec"], d["dp"], d["best"]
        path, stop, end = d["path"], None, "lost"
        while d["steps"] < max_steps:
            d["steps"] += 1
            if abs(dp) < 1e-7 * scale:
                end = "stalled"
                break
            if abs(pv - p0) > reach:
                end = "range"
                break
            trial = pv + dp
            onto = trial < lo or trial > hi
            if onto:
                trial = lo if trial < lo else hi
                stop = {"parameter": second, "bound": trial}
                if trial == pv:
                    end = "bound"
                    break  # the fold is already on the bound
            sol = root(fold, yy, args=(trial,), method="hybr")
            if not (sol.success and np.all(np.isfinite(sol.x)) and np.max(np.abs(sol.fun)) < 1e-7
                    and np.linalg.norm(sol.x - yy) < 0.2 * an.base_length(real) * max(1.0, np.sqrt(n))):
                dp = (trial - pv) / 2 if onto else dp / 2
                continue
            if not c_lo <= sol.x[n] <= c_hi:
                stop = {"parameter": param, "bound": c_lo if sol.x[n] < c_lo else c_hi}
                end = "bound"
                break  # the next point of the fold lies beyond the bound of the control
            try:
                a2n, vn = a2_of(sol.x[:n], {param: sol.x[n], second: trial}, vref)
            except np.linalg.LinAlgError:
                dp = (trial - pv) / 2 if onto else dp / 2
                continue
            if real.carrier.kind == "orthant" and np.min(sol.x[:n]) < 1e-3 * real.carrier.scale:
                break  # the fold reached the boundary of the orthant, where the drift need not be smooth
            if np.sign(a2n) != np.sign(a2p):
                stop = None
                if max(abs(a2n), abs(a2p)) >= tie:
                    # the two folds that meet at a cusp have a2 of opposite sign, and a long step lands on the other one
                    # before the cusp. A shorter step stays on this fold; through a singularity no step is short enough
                    dp = (trial - pv) / 2
                    continue
                end = "crossed"
                path.append((trial, float(sol.x[n]), a2n))
                if best is None or min(abs(a2n), abs(a2p)) < abs(best["a2"]):
                    closer = abs(a2n) < abs(a2p)
                    best = {"y": sol.x if closer else yy, "p": trial if closer else pv, "path": list(path),
                            "a2": min(abs(a2n), abs(a2p))}
                break
            path.append((trial, float(sol.x[n]), a2n))
            if best is None or abs(a2n) < abs(best["a2"]):
                best = {"y": sol.x, "p": trial, "path": list(path), "a2": a2n}
            yy, pv, a2p, vref = sol.x, trial, a2n, vn
            if onto:
                end = "bound"
                break  # the fold is on the bound of the second parameter
            dp *= 1.3
        if stop is not None and stops is not None:
            lower = stop["bound"] == (lo if stop["parameter"] == second else c_lo)
            stops.append({**stop, "side": "lower" if lower else "upper", "text": bound_text(real, stop["parameter"]),
                          second: float(pv), param: float(yy[n]), "state": yy[:n].tolist(), "a2": float(a2p)})
        return {"y": yy, "p": pv, "a2": a2p, "vec": vref, "dp": dp, "best": best, "path": path, "end": end,
                "steps": d["steps"]}

    def nearest(points):
        """The cusp nearest the starting value, the one at the larger value among those at equal distance."""
        near = min(abs(e["p"] - p0) for e in points)
        return max((e for e in points if abs(e["p"] - p0) <= (1 + SAME_DISTANCE) * near), key=lambda e: e["p"])

    directions = [follow({"y": y.copy(), "p": p0, "a2": a2_0, "vec": vec0, "dp": 0.01 * scale * sign, "best": None,
                          "path": [(p0, float(y[n]), a2_0)], "steps": 0}, FOLD_RANGE * scale) for sign in (+1.0, -1.0)]
    ends = [d["best"] for d in directions if d["best"] is not None]
    reached = [e for e in ends if abs(e["a2"]) < tie]
    if not reached:
        for d in directions:
            if d["end"] == "range":
                far = follow({**d, "path": list(d["path"])}, FAR_RANGE * scale)
                if far["end"] == "crossed" or far["end"] == "stalled" and abs(far["best"]["a2"]) < tie:
                    reached.append(far["best"])
    if reached:
        return nearest(reached)
    if not ends:
        return None
    least = min(abs(e["a2"]) for e in ends)
    best = max((e for e in ends if abs(e["a2"]) <= (1 + 1e-6) * least), key=lambda e: e["p"])
    return best if least < 0.2 * abs(a2_0) else None


# a sweep direction whose cosine with the growth gradient of the critical mode is at most this crosses no critical line
TANGENT_COSINE = 1e-3


def cancel_asymmetry(real: Realization, nf: Dict, second: str) -> Dict[str, object]:
    """Cancel a one-sided write by a second material parameter. The write point (F = 0, det J = 0) is followed
    as the second parameter changes until its quadratic coefficient a2 vanishes: the cusp, where the write becomes
    symmetric. The cusp is then refined from F = 0, det J = 0, a2 = 0, and the direction in (control, second)
    that keeps the bias zero and makes kappa negative is computed; the normal form along it is recomputed
    (sweep_normal_form).

    Where the realization bounds the second parameter or the control, the fold is not followed past the bound
    (bounds_reached lists where it stops) and a cusp outside the bounds is not returned: it is reported under
    cusp_beyond_bound, and bound_note states why no cusp was found within the bounds. Where the fold stops at a bound
    and the refinement from the write point finds no cusp beyond it, the fold is followed again with the bounds
    ignored, so that a cusp beyond a bound is reported whatever the start at the write point converges to.

    Where the fold reaches a cusp in both directions of the second parameter, the cusp nearer its starting value is
    the one returned (_follow_fold states the rule).

    A cusp at which another direction of the state grows joins unstable states and writes nothing. It is not returned:
    it is reported under cusp_of_unstable_states, with the rate of that direction."""
    from scipy.optimize import least_squares, root
    param = nf["param"]
    q0 = np.asarray(nf["state"], float)
    n = q0.size
    h = 1e-3 * an.base_length(real)
    p0 = float(real.params[second])

    def eqs(x):
        q, over = x[:n], {param: x[n], second: x[n + 1]}
        try:
            F = real.F(q, **over)
            J = an.jacobian(real, q, over)
            vec, w = _null_vectors(J)
        except np.linalg.LinAlgError:
            return np.full(n + 2, 1e3)
        d2 = (real.F(q + h * vec, **over) + real.F(q - h * vec, **over) - 2 * F) / h ** 2
        a2 = 0.5 * float(w @ d2) / max(abs(float(w @ vec)), 1e-12)
        res = np.concatenate([F, [np.linalg.det(J)], [a2]])
        return res if np.all(np.isfinite(res)) else np.full(n + 2, 1e3)

    out: Dict[str, object] = {"second": second, "success": False}
    stops: List[Dict] = []
    (c_lo, c_hi), (lo, hi) = domain(real, param), domain(real, second)
    lb = np.concatenate([np.full(n, 1e-9 if real.carrier.kind == "orthant" else -np.inf), [c_lo, lo]])
    ub = np.concatenate([np.full(n, np.inf), [c_hi, hi]])

    def starts_from(followed):
        starts = []
        if followed is not None:
            path = followed["path"]
            y_end = np.asarray(followed["y"], float)
            if len(path) >= 3:
                # continuation stalls where the fold equations turn singular, next to the cusp: extrapolate a2 -> 0
                P, V, A = (np.array([r[i] for r in path[-3:]]) for i in range(3))
                if np.ptp(A) > 0:
                    k = np.polyfit(A, P, 1)
                    p_star = float(np.polyval(k, 0.0))
                    v_star = float(np.polyval(np.polyfit(P, V, 1), p_star))
                    starts.append(np.concatenate([y_end[:n], [v_star, p_star]]))
            starts.append(np.concatenate([y_end, [followed["p"]]]))
            for a, b, _ in path[-4:-1][::-1]:
                starts.append(np.concatenate([y_end[:n], [b, a]]))
        return starts

    def refine(starts):
        for x0 in starts:
            for method in ("hybr", "lsq"):
                try:
                    if method == "hybr":
                        sol = root(eqs, x0, method="hybr", options={"xtol": 1e-12})
                    else:
                        sol = least_squares(eqs, np.minimum(np.maximum(x0, lb + 1e-9), ub - 1e-9), bounds=(lb, ub),
                                            xtol=1e-15, ftol=1e-15, gtol=1e-15)
                except (np.linalg.LinAlgError, ValueError):
                    continue
                ok = bool(np.all(np.isfinite(sol.x)) and np.max(np.abs(sol.fun)) < 1e-7
                          and (real.carrier.kind != "orthant" or np.all(sol.x[:n] > 1e-3 * real.carrier.scale)))
                if ok and not (c_lo <= sol.x[n] <= c_hi and lo <= sol.x[n + 1] <= hi):
                    # a cusp of the equations outside the domain of the parameters is no setting of the material
                    out.setdefault("cusp_beyond_bound", {param: float(sol.x[n]), second: float(sol.x[n + 1]),
                                                         "state": sol.x[:n].tolist(),
                                                         "bound": bound_text(real, second if not lo <= sol.x[n + 1]
                                                                             <= hi else param)})
                    ok = False
                if ok:
                    J = an.jacobian(real, sol.x[:n], {param: sol.x[n], second: sol.x[n + 1]})
                    ev = np.linalg.eigvals(J)
                    others = np.delete(ev, int(np.argmin(np.abs(ev)))).real
                    if others.size and others.max() > 1e-6 * (1.0 + np.abs(J).max()):
                        out.setdefault("cusp_of_unstable_states", {param: float(sol.x[n]), second: float(sol.x[n + 1]),
                                                                   "state": sol.x[:n].tolist(),
                                                                   "growing_rate": float(others.max())})
                        ok = False
                if ok:
                    return sol.x
        return None

    with np.errstate(all="ignore"):
        followed = _follow_fold(real, param, second, q0, nf["value"], p0, h, stops=stops)
        if stops:
            out["bounds_reached"] = stops
        if followed is not None:
            out["fold_path"] = [{"second": a, "control": b, "a2": c} for a, b, c in followed["path"]]
        x = refine(starts_from(followed) + [np.concatenate([q0, [nf["value"], p0]])])
        if x is None and stops and "cusp_beyond_bound" not in out:
            # the fold stopped at a bound: follow it past the bound, to tell whether a cusp lies beyond it
            past = _follow_fold(real, param, second, q0, nf["value"], p0, h, bounded=False)
            if past is not None:
                refine(starts_from(past))
    if x is None:
        beyond, loose = out.get("cusp_beyond_bound"), out.get("cusp_of_unstable_states")
        if loose:
            out["bound_note"] = (f"the cusp {second} = {loose[second]:.4g}, {param} = {loose[param]:.4g} joins unstable "
                                 f"states: another direction grows there at the rate {loose['growing_rate']:.3g}")
        elif beyond:
            out["bound_note"] = (f"the cusp {second} = {beyond[second]:.4g}, {param} = {beyond[param]:.4g} lies "
                                 f"beyond the bound {beyond['bound']}")
        elif stops:
            s = stops[0]
            out["bound_note"] = (f"the fold reaches the bound {s['text']} at {second} = {s[second]:.4g}, "
                                 f"{param} = {s[param]:.4g} before its quadratic coefficient vanishes: a cusp along "
                                 f"{second}, if there is one, lies beyond the bound")
        return out
    q, v, pv = x[:n], float(x[n]), float(x[n + 1])
    over = {param: v, second: pv}
    vec, w = _null_vectors(an.jacobian(real, q, over))
    w = w / float(w @ vec)
    e = 1e-6 * max(1.0, abs(v), abs(pv))
    dF = {k: (real.F(q, **{**over, k: over[k] + e}) - real.F(q, **{**over, k: over[k] - e})) / (2 * e) for k in over}
    dJ = {k: (an.jacobian(real, q, {**over, k: over[k] + e}) - an.jacobian(real, q, {**over, k: over[k] - e})) / (2 * e)
          for k in over}
    g = np.array([float(w @ dF[param]), float(w @ dF[second])])
    grow = np.array([float(w @ dJ[param] @ vec), float(w @ dJ[second] @ vec)])
    d = np.array([-g[1], g[0]]) if np.linalg.norm(g) > 1e-9 * max(1.0, np.linalg.norm(grow)) else grow.copy()
    if abs(float(d @ grow)) <= TANGENT_COSINE * np.linalg.norm(d) * np.linalg.norm(grow):
        # the direction that keeps the bias zero runs along the critical line, so that the critical mode never grows
        # along it: the bias gradient is parallel to the growth gradient. At a cusp of a symmetric realization the
        # bias gradient vanishes, and what is left of it is the distance of the refined cusp from the symmetric point
        # (1e-6 in the control); its normal is then a direction of rounding. The sweep crosses the critical line along
        # the growth gradient instead, and the normal form along it tells whether a bias is left.
        d = grow.copy()
    if float(d @ grow) < 0:
        d = -d
    d = d / max(np.linalg.norm(d), 1e-300)
    path = along_path(real, {param: v, second: pv}, {param: float(d[0]), second: float(d[1])})
    nf_path = an.normal_form(path, q, "t", 0.0)
    keys = ("kind", "a2", "a3", "asymmetry", "bias", "kappa_slope")
    out.update(success=True, state=q.tolist(), control=v, value=pv,
               direction={param: float(d[0]), second: float(d[1])},
               normal_form_along_sweep={k: nf_path[k] for k in keys if k in nf_path},
               obstruction_along_sweep=obstruction(nf_path))
    return out


def _phi(x: float) -> float:
    return 0.5 * (1.0 + erf(x / sqrt(2.0)))


# e-folds that an oscillation of the state gets to decay on each side of the crossing. An element started from rest with
# the bias on rings at half its damping, and with fewer e-folds the constant of its write depends on the phase of that
# ringing: 1 % low at a damping of 0.2 and 12 % at 0.1, with 4/sqrt(rate) (examples/quantum/semiclassical/survey/phase_qubit_start.py)
RING_EFOLDS = 6.0
RUN_UP_STEPS = 200  # Newton steps along the unwritten state over the longest run-up
RING_LONGEST = 8.0  # the longest sweep, in units of 4/sqrt(rate): an element that rings longer is undamped on this time


def sweep_half_time(real: Realization, nf: Dict, rate: float = 0.02) -> float:
    """The time for which the write check's sweep runs on each side of the crossing: 4/sqrt(rate), in which the critical
    mode itself gets rate t^2 / 2 = 8 e-folds, or longer where the state rings at the start of the sweep. A pair that
    grows there is no ringing to wait for: a sweep that starts beyond another instability does not end by waiting."""
    t_half = 4.0 / sqrt(rate)
    g = abs(nf["kappa_slope"])
    if g <= 0:
        return t_half
    start = nf["value"] - np.sign(-nf["kappa_slope"]) * rate / g * t_half
    ev = np.linalg.eigvals(an.jacobian(real, np.asarray(nf["state"], float), {nf["param"]: float(start)}))
    scale = max(float(np.max(np.abs(ev))), 1e-300)
    decay = [-z.real for z in ev if z.real < -1e-9 * scale and abs(z.imag) > 1e-6 * scale]   # a pair undamped to rounding does not decay
    if not decay:
        return t_half
    t_want = min(max(t_half, RING_EFOLDS / min(decay)), RING_LONGEST * t_half)
    return t_half if t_want <= t_half else _stable_run_up(real, nf, rate, t_half, t_want)


def _stable_run_up(real: Realization, nf: Dict, rate: float, t_half: float, t_want: float) -> float:
    """The longest run-up, between t_half and t_want, over which the unwritten state stays stable. The state is followed
    back from the write point by Newton steps; where an eigenvalue of its Jacobian turns positive (a Hopf point of the
    ringing pair, or a mode that loses stability), the run-up ends at the last step before it. A sweep lengthened past
    that point would start on a state that the noise leaves, and no start on the unwritten branch would exist."""
    g = abs(nf["kappa_slope"])
    sgn = np.sign(-nf["kappa_slope"])
    q = np.asarray(nf["state"], float)
    ts = np.linspace(0.0, t_want, RUN_UP_STEPS + 1)[1:]
    last = t_half
    for t in ts:
        over = {nf["param"]: float(nf["value"] - sgn * rate / g * t)}
        qn, ok = an.newton(real, q, over)
        if not ok or not np.all(np.isfinite(qn)):
            break
        q = np.asarray(qn, float)
        if t <= t_half:
            continue
        ev = np.linalg.eigvals(an.jacobian(real, q, over))
        if float(np.max(ev.real)) >= -1e-9 * max(float(np.max(np.abs(ev))), 1e-300):
            break
        last = float(t)
    return last


def sweep_ends(nf: Dict, rate: float = 0.02, t_half: Optional[float] = None) -> "tuple[float, float]":
    """The values of the control at which the write check's sweep starts and ends: the control is swept through the
    write point so that the linear coefficient of the critical mode grows at `rate`, for t_half (sweep_half_time;
    4/sqrt(rate) if not given) on each side, toward the side where the state loses stability."""
    g = abs(nf["kappa_slope"])
    dv = float(np.sign(-nf["kappa_slope"]) * rate / g)
    t_half = 4.0 / sqrt(rate) if t_half is None else t_half
    return float(nf["value"] - dv * t_half), float(nf["value"] + dv * t_half)


RESOLVED_SAMPLES = 400   # values of the control tested on each side of the crossing
RESOLVED_STEP = 0.3      # the largest rate times the time step that an explicit step resolves (the bound of safe_dt)
# the most by which a weakly damped focus on the path of the write may shorten the Euler step of the check below the
# step of the fastest rate; beyond it the check is not run (on the spin-ensemble cavity the focus on the path of the write
# asks for 200 times the steps, some forty hours of Euler-Maruyama, and at the step of the fastest rate the trajectories
# grow at that focus)
MAX_WRITE_REFINEMENT = 20.0


def sweep_window(real: Realization, nf: Dict, path, t_half: float,
                 n: int = RESOLVED_SAMPLES) -> Optional["tuple[float, float]"]:
    """The times between which the write check moves its control, or None where it moves it over the whole sweep.

    The sweep runs for t_half on each side of the crossing whatever the realization, and can leave the range of the
    control in which the drift is regular. A temperature swept through zero is the example: as T -> 0+ the rates near
    the critical state grow as 1/T, and beyond it 1/T changes sign, the state that lost its stability regains it and
    the choice is erased. The time step of the check is resolved (rate_dt, the step of the fastest rate, the criterion
    tested here) over the declared range of the control, not beyond it. From the crossing outward on each side, the control is moved only while the Jacobian at the
    critical state is finite and its fastest rate times the time step stays at most RESOLVED_STEP; beyond the last
    such sample the control is held. A realization regular along its whole sweep is swept as before."""
    qc = np.asarray(nf["state"], float)
    dt = an.rate_dt(real)
    ends = []
    with np.errstate(all="ignore"):
        for side in (-1, 1):
            end = None
            for k in range(1, n + 1):
                J = an.jacobian(real, qc, {real.control: path(t_half * (1.0 + side * k / n))})
                if not np.all(np.isfinite(J)) or dt * float(np.max(np.abs(np.linalg.eigvals(J)))) > RESOLVED_STEP:
                    end = t_half * (1.0 + side * (k - 1) / n)
                    break
            ends.append(end)
    if ends == [None, None]:
        return None
    return (0.0 if ends[0] is None else ends[0], 2.0 * t_half if ends[1] is None else ends[1])


def write_step(real: Realization, nf: Dict, path, t_half: float, n: int = 40) -> float:
    """The Euler-Maruyama step of the write check: the step of the fastest rate (rate_dt), bounded where a stable focus
    on the states the write passes through would not keep half its decay under Euler, dt <= |a| / |l|^2 as in safe_dt.

    safe_dt takes that bound over six random states of the carrier and the ends of the control range (correction 34 of
    the discovery engine); there a focus that turns much faster than it decays may lie far from any trajectory of the
    write, and it shortened the step of the check by 50 to 100 on the bright-state resonator, the two optomechanical
    elements and the spin ensemble, and by 48 on the magnon-Kerr element. The states of the write are the critical
    state at n values of the control along the sweep and n states of each of two noiseless sweeps started from it,
    displaced by a tenth of the base length along the critical mode either way, which lead to the written states. The
    pilot sweeps run at the step of the fastest rate on their own random stream, so the check's stream is unchanged; a
    run at a finer resolution (analysis.refine_steps) divides the bound with the other steps."""
    step = an.rate_dt(real)
    qc, vec = np.asarray(nf["state"], float), np.asarray(nf["mode"], float)
    pairs = [(qc, {real.control: path(t)}) for t in np.linspace(0.0, 2 * t_half, n)]
    b = an.base_length(real)
    with np.errstate(all="ignore"):
        for sg in (1, -1):
            q0 = real.carrier.wrap(qc + sg * 0.1 * b * vec)[None]
            _, ts, rec = an.integrate(real, q0, 2 * t_half, 0.0, np.random.default_rng(0), over={},
                                      control_path=path, record=lambda x: x[0].copy(), n_record=n, dt=step)
            pairs += [(np.asarray(q, float), {real.control: path(float(t))}) for t, q in zip(ts, rec)]
        focus = np.inf
        for q, over in pairs:
            if not np.all(np.isfinite(q)):
                continue
            J = an.jacobian(real, q, over)
            if not np.all(np.isfinite(J)):
                continue
            ev = np.linalg.eigvals(J)
            stable = ev[ev.real < -1e-3]
            if stable.size:
                focus = min(focus, float(np.min(np.abs(stable.real) / np.abs(stable) ** 2)))
    return float(min(step, focus / getattr(real, "_refined", 1.0)))


def swept_write_check(real: Realization, nf: Dict, rng, target_p: float = 0.8, rate: float = 0.02,
                      gamma: float = 0.05, n_traj: int = 400, replicates: int = 1,
                      signs: Sequence[int] = (1,)) -> Dict[str, float]:
    """Transfer the swept-write law of the pitchfork to the target and test it. The control is swept through its
    critical value so that the linear coefficient of the critical mode grows at `rate`; a bias of fixed size
    along the critical direction is chosen so that the transferred law, P = Phi(pi^{1/4} h_s / (sqrt(D_s) r^{1/4})),
    predicts target_p. It is tested at a noise set by Gamma = D_s |a3| / r (the noise relative to the growth of
    the barrier behind the choice) and at the material's own noise.

    signs are the directions of the bias along the critical mode, +1 toward +mode and -1 toward -mode; the accuracy
    for each is the fraction of trajectories that end on the side of its bias. With one sign an offset of the write
    that does not depend on the bias (a sweep that itself favours one state) is part of the measured accuracy; with
    (1, -1) the trajectories are divided between the signs, which are reported under by_sign, and law_constant
    separates the response to the bias from the offset. measured and stderr are then the mean over the signs.

    With replicates > 1 the trajectories of the test are split into that many runs, each on its own random stream
    spawned from rng, and the standard error of the accuracy is the larger of the scatter of the runs and the
    binomial error. `signature` is the drift along the sweep at fixed probe states, with the bias toward +mode and
    the noise: two realizations with the same signature simulate the same equations."""
    from statistics import NormalDist
    signs = tuple(int(sg) for sg in signs)
    if signs[0] != 1 or len(set(signs)) != len(signs) or not set(signs) <= {1, -1}:
        raise ValueError("signs must be (1,) or (1, -1)")
    if not obstruction(nf)["realizes_generator"]:
        return {}
    vc = nf["value"]
    qc, vec = np.asarray(nf["state"], float), np.asarray(nf["mode"], float)
    w = np.asarray(nf["left_mode"], float)
    g, a3 = abs(nf["kappa_slope"]), abs(nf["a3"])
    if g <= 0 or a3 <= 0:
        return {}
    # the law assumes a bias of fixed size along the critical direction: on R^n or R_+^n the write points at a
    # distant target along that direction, so that its direction does not turn while the state moves
    far = 0.5 * nf["half"] if real.carrier.kind == "torus" else 1e3 * an.base_length(real)
    targets = {sg: qc + sg * far * vec if real.carrier.kind != "torus" else real.carrier.wrap(qc + sg * far * vec)
               for sg in signs}
    h_per = {sg: float(w @ real.write_force(qc, targets[sg], 1.0)) for sg in signs}
    if min(abs(v) for v in h_per.values()) < 1e-12:
        return {}
    target = targets[1]
    rv = rate / g
    t_half = sweep_half_time(real, nf, rate)
    dv = np.sign(-nf["kappa_slope"]) * rv
    v_start, _ = sweep_ends(nf, rate, t_half)
    window = sweep_window(real, nf, lambda t: v_start + dv * t, t_half)
    path = ((lambda t: v_start + dv * t) if window is None
            else (lambda t: v_start + dv * min(max(t, window[0]), window[1])))
    z = NormalDist().inv_cdf(target_p)
    dt = write_step(real, nf, path, t_half)
    shortening = an.rate_dt(real) / dt
    if shortening > MAX_WRITE_REFINEMENT:
        return {"unresolved": (f"the law was not measured: a weakly damped focus on the path of the write needs an Euler "
                               f"step {shortening:.0f} times shorter than the step of the fastest rate ({dt:.3g}), more "
                               f"than the {MAX_WRITE_REFINEMENT:.0f} the check takes"),
                "dt": dt, "rate_dt": an.rate_dt(real)}

    def run(sg, D, gen, n):
        D_s = D * float(w @ w)
        h_s = z * sqrt(D_s) * rate ** 0.25 / np.pi ** 0.25
        strength = h_s / h_per[1] if sg > 0 else -h_s / h_per[sg]

        def sweep(scheme, step):
            return an.integrate(real, np.repeat(qc[None], n, axis=0), 2 * t_half, D, gen, over={},
                                write=(targets[sg], strength), control_path=path, dt=step, scheme=scheme)[0]

        def on_its_side(x):
            s = real.carrier.diff(np.repeat(qc[None], len(x), axis=0), x) @ w
            return s > 0 if sg > 0 else s < 0

        with np.errstate(all="ignore"):
            q = sweep("euler", dt)
        how: Dict[str, object] = {}
        if an.diverged(q) > an.DIVERGED_LIMIT:
            # the scheme and not the model may have lost them: Heun's scheme, at a step whose half gives the same outcome
            q, how = an.halved_until_stable(lambda step: sweep("heun", step), lambda x: [float(np.mean(
                on_its_side(x[np.all(np.isfinite(x), axis=1)]))) if np.any(np.all(np.isfinite(x), axis=1)) else 0.0], dt)
        lost = an.diverged(q)
        if lost > 0:
            how["diverged"] = lost
        # a trajectory that diverged ended on neither side
        ends = q[np.all(np.isfinite(q), axis=1)]
        m = float(np.mean(on_its_side(ends))) if len(ends) else float("nan")
        return {**({"integration": how} if how else {}), "D": float(D), "D_along_mode": D_s, "gamma": D_s * a3 / rate, "h": float(strength),
                "h_along_mode": float(h_s), "measured": m, "stderr": float(sqrt(m * (1 - m) / n))}

    D_law = gamma * rate / (a3 * float(w @ w))
    n_sign = max(1, n_traj // len(signs))
    inside: Dict[int, Dict] = {}
    extra: Dict[int, Dict] = {sg: {} for sg in signs}
    lost_in_runs: List[float] = []
    if replicates > 1:
        # independent streams, not consecutive stretches of one stream: a stretch shifted by a few draws assigns
        # nearly the same noise to the trajectories in another order and repeats the count. The streams of the
        # bias toward +mode are the first `replicates` children, as with one sign.
        seeds = np.random.SeedSequence(int(rng.integers(2 ** 63))).spawn(replicates * len(signs))
        n_each = max(1, n_sign // replicates)
        for i, sg in enumerate(signs):
            parts = [run(sg, D_law, np.random.default_rng(s), n_each)
                     for s in seeds[i * replicates:(i + 1) * replicates]]
            ms = np.array([p["measured"] for p in parts])
            lost_in_runs += [(p.get("integration") or {}).get("diverged", 0.0) for p in parts]
            m = float(ms.mean())
            se_binomial = sqrt(m * (1 - m) / (n_each * replicates))
            se_runs = float(ms.std(ddof=1) / sqrt(replicates))
            inside[sg] = dict(parts[0], measured=m, stderr=max(se_binomial, se_runs))
            extra[sg] = {"replicates": replicates, "trajectories_per_run": n_each, "runs": [float(v) for v in ms],
                         "stderr_binomial": se_binomial, "stderr_runs": se_runs}
    else:
        for sg in signs:
            inside[sg] = run(sg, D_law, rng, n_sign)
    lost = max([(r.get("integration") or {}).get("diverged", 0.0) for r in inside.values()] + lost_in_runs)
    if lost > an.DIVERGED_LIMIT:
        return {"unresolved": f"the law was not measured: {100 * lost:.0f} % of the trajectories of its check diverge, also "
                              "by Heun's scheme at a halved step", "dt": dt, "diverged": lost}
    own = {sg: run(sg, real.noise, rng, n_sign) for sg in signs}
    # the equations simulated: drift at three probe states at the start, middle and end of the sweep, the bias toward
    # +mode and the noise of the test
    probes = real.carrier.wrap(qc[None] + 0.05 * an.base_length(real)
                               * np.random.default_rng(0).standard_normal((3, qc.size)))
    signature = np.concatenate([np.asarray(real.F(probes, **{real.control: path(t)}), float).ravel()
                                for t in (0.0, t_half, 2 * t_half)]
                               + [inside[1]["h"] * np.asarray(real.write_force(probes, target, 1.0), float).ravel(),
                                  [D_law]])
    first = inside[1]
    out = {"rate": rate, "sweep_rate_control": float(rv), "predicted": float(target_p), "dt": dt,
           "measured": first["measured"], "stderr": first["stderr"], "gamma": first["gamma"],
           "h_along_mode": first["h_along_mode"], "D_along_mode": first["D_along_mode"],
           "at_material_noise": own[1], "signature": [float(f"{v:.10g}") for v in signature], **extra[1]}
    if window is not None:
        # the control is held outside the window: the values it is held at and those the whole sweep would reach
        out["control_held"] = {"window": [float(window[0]), float(window[1])],
                               "values": [float(path(0.0)), float(path(2 * t_half))],
                               "unheld": [float(v_start), float(v_start + dv * 2 * t_half)]}
    if len(signs) > 1:
        mean = lambda key, rows: float(np.mean([r[key] for r in rows]))
        rows = [inside[sg] for sg in signs]
        out.update(measured=mean("measured", rows),
                   stderr=float(sqrt(sum(r["stderr"] ** 2 for r in rows)) / len(rows)),
                   at_material_noise={**{k: v for k, v in own[1].items() if k != "h"},
                                      "measured": mean("measured", list(own.values())),
                                      "stderr": float(sqrt(sum(r["stderr"] ** 2 for r in own.values())) / len(own))},
                   by_sign=[{"sign": sg, "measured": inside[sg]["measured"], "stderr": inside[sg]["stderr"],
                             "h": inside[sg]["h"], "at_material_noise": {k: own[sg][k] for k in ("measured", "stderr")},
                             **extra[sg]} for sg in signs],
                   trajectories_per_sign=n_sign)
        for k in ("runs", "stderr_binomial", "stderr_runs"):
            out.pop(k, None)
    return out


def same_equations(signatures: List[Optional[List[float]]], rtol: float = 1e-4) -> List[int]:
    """For each signature of swept_write_check, the index of the first signature equal to it (itself if none is):
    realizations with equal signatures simulate the same equations, and their law constants are replicates of one
    model rather than separate models. The tolerance allows for the located write point, accurate to about 1e-6 in
    the control; distinct models differ by per cent."""
    first: List[int] = []
    for i, s in enumerate(signatures):
        match = i
        for j in range(i):
            t = signatures[j]
            if s is not None and t is not None and len(s) == len(t) and first[j] == j and np.allclose(
                    s, t, rtol=rtol, atol=rtol * max(1e-12, float(np.max(np.abs(t))))):
                match = j
                break
        first.append(match)
    return first


def construct(real: Realization, rng, states: Optional[List[np.ndarray]] = None, n_scan: int = 7,
              max_dim: int = 12, check_write: bool = True) -> Dict[str, object]:
    """Write points along the control and along a write field, with their normal forms and obstructions. The search
    along the control is the continuation C of codiscovery (the same scan and starts) at every dimension of the
    carrier, so that a card and a derivation find the same write points; max_dim limits only the write field."""
    out: Dict[str, object] = {"events": []}
    scale = an.is_scale_control(real, rng)
    if scale:
        out["control_role"] = (f"{real.control} multiplies the whole drift: it changes no state, only the depth of "
                               "the landscape against the noise (an inverse temperature)")
    if real.control and not scale:
        values = np.linspace(*real.control_range, n_scan)
        for ev in an.locate_writes(real, rng, real.control, values, n_starts=24 if real.carrier.dim <= 4 else 12):
            nf = an.normal_form(real, ev["q"], real.control, ev["v"])
            nf.update(event=ev["type"], source="control")
            nf["obstruction"] = obstruction(nf)
            ob = nf["obstruction"]
            if (ob["asymmetric"] or ob["biased"]) and real.material:
                for second in real.material:
                    try:
                        with np.errstate(all="ignore"):
                            c = cancel_asymmetry(real, nf, second)
                    except np.linalg.LinAlgError:
                        c = {"second": second, "success": False}
                    if c.get("success"):
                        nf["cancellation"] = c
                        break
            if ob["realizes_generator"] and check_write:
                nf["write_law"] = swept_write_check(real, nf, rng)
            out["events"].append(nf)
    if states is not None and len(states) >= 2 and real.carrier.dim <= max_dim:
        thr = an.restoring_threshold(real, states[0], states[1])
        h_max = 3.0 * thr
        rw = an.with_write_field(real, states[1], (0.0, h_max))
        branch, ev = an.track(rw, an.WRITE_FIELD, states[0], 0.0, h_max)
        # the restoring force on the straight path sets the first range of the field. Where the flow is not normal it
        # can vanish: the drift of a driven Kerr resonator, of the laser and of the convection roll never opposes the
        # straight move from the first state to the second, and the threshold is its floor. The range is then raised
        # fourfold until the occupied state is lost, as the threshold write raises it (codiscovery._field_fold); a
        # field that exerts no force on the occupied state is not raised
        if ev is None and float(np.linalg.norm(real.write_force(states[0], states[1], 1.0))) >= 1e-8:
            for _ in range(13):
                h_max *= 4.0
                rw = an.with_write_field(real, states[1], (0.0, h_max))
                branch, ev = an.track(rw, an.WRITE_FIELD, states[0], 0.0, h_max)
                if ev is not None:
                    break
        wf: Dict[str, object] = {"threshold": thr, "branch": [
            {"h": b["v"], "kappa_min": b["kappa_min"],
             "overlap": float(real.overlap(np.asarray(b["q"]), states[1]))} for b in branch]}
        if h_max > 3.0 * thr:
            wf["range"] = float(h_max)
        if ev is not None:
            nf = an.normal_form(rw, ev["q"], an.WRITE_FIELD, ev["v"])
            nf.update(event=ev["type"], source="write field")
            nf["obstruction"] = obstruction(nf)
            wf["h_c"] = float(ev["v"])
            out["events"].append(nf)
            fine, _ = an.track(rw, an.WRITE_FIELD, states[0], 0.0, 0.999 * float(ev["v"]), n_init=24)
            wf["branch"] = [{"h": b["v"], "kappa_min": b["kappa_min"],
                             "overlap": float(real.overlap(np.asarray(b["q"]), states[1]))} for b in fine]
        out["write_field"] = wf
    return out
