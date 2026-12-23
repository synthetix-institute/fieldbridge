"""The law at an obstruction: complete the reduction that the obstruction names and derive the write law of the
completed model.

The derivation of a write stops at an obstruction when the drift at the write point does not reduce to the pitchfork
eps s - s^3 + h on one critical line (construct.obstruction). The obstruction says what the one-coordinate reduction
discarded:

  degenerate critical mode   k directions become critical together: keep all k (the critical space);
  vanishing cubic            the cubic coefficient is zero: keep the leading term of higher order;
  subcritical                the cubic does not saturate: keep the distant branch to which the state jumps;
  one-sided write            a quadratic term or a bias (a fold, a transcritical or an imperfect pitchfork): keep a
                             second parameter and sweep through the point where the quadratic term vanishes (a cusp);
  rotating crossing (Hopf)   keep the phase (the phase-locking derivation, not this module).

The completed model is not reduced to a canonical form whose law is known in advance; its write law is derived from
the sweep itself, in the same way for every completion:

  linear stage   the exact Gaussian moments of the drift linearized about the state the sweep really follows, with the
                 bias and the noise, up to the time at which the spread reaches a small fraction of the distance to the
                 written states (the end of the linear stage). The modes that relax follow the drift and lag behind
                 the static branch; a lag changes the critical rate, and where it grows along the sweep the rate
                 at the crossing is not the declared one;
  outcome map    the deterministic flow of the full drift from samples of that Gaussian, carried back by the linear
                 propagator of the critical space to one e-fold after the crossing, to the end of the sweep; each final
                 state is assigned to the nearest stable state there. In one direction only the sign of the sample
                 matters, and the samples start at a small size that keeps it (a flow from the size the linear
                 stage gives them can turn a sample to the other state); in several, the direction keeps turning
                 toward the fastest mode as long as the dynamics is linear, and the flow stops that turning at each
                 sample's own saturation. Where the deviation has already reached the written amplitude at that time
                 (the noise rule of this module puts every pitchfork there), the choice is made there and each sample
                 goes to the written state nearest in direction: the sector law of the critical space at the mapping
                 time, in one direction the sign.

A sweep starts on the unwritten branch, followed back from the write point to the start, wherever it is stable there.
A sweep has a law only if it comes to the write point: where the unwritten branch does not reach the start and the state
relaxed from the write point lies on another stable state, nothing crosses and no law is reported. Through the crossing
the branch is followed from a secant predictor, so that it does not slide onto a written state where the Jacobian is
singular.

The probabilities of the stable states are the law. It is tested against a simulation of the full stochastic
dynamics over the whole sweep (the certificate), which is then continued during a hold at the end value of the control.
A hold in which the trajectories exchange the written states makes it an equilibrium write, whether or not the law agrees
with the certificate, since nothing is retained. Otherwise a deviation beyond the statistical error is itself an
obstruction: the choice is not complete at the end of the linear stage (noise acts during the nonlinear stage, or the
nonlinear stage brings another mode into play), and it is reported as such.

For one critical direction the law is reported in the units of the swept pitchfork: with the bias toward either
state, z(+-h) = Phi^-1(P(state of the bias)); the response constant c = (z(+h) + z(-h)) / 2 * sqrt(D_s) r^(1/4) / h_s
(pi^(1/4) for the pitchfork) and the offset z0 = (z(+h) - z(-h)) / 2 (zero where a symmetry reverses the critical
mode). For k critical directions the law is the table of probabilities for biases in several directions of the
critical space.
"""
from __future__ import annotations

from math import erf, pi, sqrt
from statistics import NormalDist
from typing import Callable, Dict, List, Optional, Sequence, Tuple

import numpy as np

from . import analysis as an
from . import construct
from .identity import Realization

ND = NormalDist()
GROWTH_STOP = 5.0           # the linear stage ends once the critical rate integrated since the crossing reaches this
                            # (the fluctuations then present are amplified e^5-fold, later noise no longer counts) ...
GROWTH_MAP = 1.0            # the outcome map starts once the critical deviation grows (one e-fold since the
                            # crossing), close to where the choice is made, before terms that grow along the sweep act
LINEAR_FRACTION = 0.2       # the size (3 sigma) of the deviation, as a fraction of the distance from the unwritten
                            # state to the nearest written state, beyond which the linear stage no longer describes it
                            # (reached before the crossing: linear_size_before_crossing)
SAME_DIRECTION = 0.999      # two written states whose directions from the unwritten state have a cosine above this
                            # are not told apart by the direction of a sample (no sector law)
SATURATION_FRACTION = 1.0   # in two or more directions, the pulled-back spread (3 sigma) at the mapping time, as a fraction of the written
                            # amplitude there, at or above which the deviation has reached the written states and the
                            # sector law at the mapping time is the outcome map; below it the flow from the mapping time
                            # is (exact at a quarter; at two thirds, the crossover, it is off by 2 to 8 errors on two and
                            # three pitchforks where the sector law is off by 11 to 12, and the sector law at one e-fold
                            # puts a pair at x = 0.35, Gamma = 0.002 at 0.365 against 0.261; at three the sector law
                            # holds to a few percent and the flow starts samples where no trajectory is)
SATURATION_FRACTION_ONE = 0.5  # in one direction, where the saturated map is the sign of the sample (commit 70f8590:
                               # the rescaled flow read 1.19 on the rf-SQUID pair where the sign gives 1.296 against
                               # a full 1.299)
SETTLE_MARGIN = 1.0         # in two or more directions the sweep runs at least this far, in scaled time, past the
                            # saturation time: the direction read at the end of a shorter sweep is still turning
UNSETTLED_LIMIT = 0.05      # above this fraction of final states still at the unwritten state the sweep ended before
                            # the choice, and agreement between the law and the certificate says nothing
HOLD_BEFORE = 1.5           # the reference is held along the crossing directions from this many passage times 1 / sqrt(rate)
                            # before the crossing. Earlier the free flow is stable and there is nothing to hold, and bases read
                            # at the write point no longer describe the state: a flow held along them can be unstable where the
                            # free flow is stable, by up to exp(HOLD_BEFORE^2 / 2) over this window and far more before it. A
                            # later start lets the lag along the crossing direction, which is a forcing, enter the Jacobian
BRANCH_SMOOTH = 10.0        # a Newton correction larger than this many times the branch's own motion over the last step is a
                            # step onto another branch: at a pitchfork the written branches leave the unwritten one with a speed
                            # that diverges as (t - t_c)^(-1/2), while the unwritten branch moves smoothly through the crossing
REACH_FRACTION = 0.5        # the branch followed from the start of the sweep comes to the write point when it arrives there
                            # within this fraction of the distance from the write point to the nearest written state
DEVIATION_SIGMA = 4.0       # law and certificate differ when a probability differs by more than this many errors ...
DEVIATION_FLOOR = 0.02      # ... and by more than this absolute amount (the law has its own sampling and time-step
                            # error; near-certain outcomes have binomial errors far below it)
CURVATURES = (-0.15, -0.1, -0.05, 0.0, 0.05)  # curvatures of the sweep through a cusp tried by
                            # zero_offset_curvature (on the cusp of a driven Kerr resonator its offset
                            # is close to linear in the curvature over this range)
CURVATURE_REFINEMENTS = 3       # secant steps after the first check of the zero-offset curvature
CURVATURE_TOLERANCE = 0.1       # an offset below this (or three standard errors) counts as cancelled
REDUCED_REACH = 1.25          # the reduced law tabulates its drift out to this multiple of the farthest written state
REDUCED_POINTS = 81           # amplitudes at which the reduced law's drift is tabulated
REDUCED_TRANSVERSE = 1e-6     # a slow manifold whose transverse drift stays above this (relative) is not solved
REDUCED_SLOW = 1.0            # the reduction to one coordinate holds where the rate of the drift along the slow manifold
                              # stays below the slowest relaxation of the eliminated directions (reductions that hold have
                              # ratios up to 0.48, failed ones from 2 up)


# ------------------------------------------------------------------------------------------------ the completion
def completion_kind(nf: Dict, ob: Dict) -> str:
    """What the obstruction says must be kept."""
    if nf.get("hopf"):
        return "phase"
    if ob.get("degenerate") or int(nf.get("critical_dimension", 1)) > 1:
        return "critical space"
    if ob.get("degenerate_cubic"):
        return "leading order"
    if ob.get("asymmetric") or ob.get("biased"):
        return "second parameter"
    if ob.get("subcritical"):
        return "distant branch"
    return "none"


def critical_space(real: Realization, nf: Dict, k: int) -> Tuple[np.ndarray, np.ndarray]:
    """Real bases R (n x k) of the critical eigenspace at the write point and L of its dual (L^T R = I)."""
    q = np.asarray(nf["state"], float)
    over = {nf["param"]: nf["value"]}
    J = an.jacobian(real, q, over)
    def basis(M):
        ev, V = np.linalg.eig(M)
        idx = np.argsort(np.abs(ev.real))[:k]
        B = np.concatenate([np.real(V[:, idx]), np.imag(V[:, idx])], axis=1)
        U, s, _ = np.linalg.svd(B, full_matrices=False)
        return U[:, :k]
    R, L = basis(J), basis(J.T)
    return R, L @ np.linalg.inv(R.T @ L)         # dual basis: L^T R = I


def _relaxed(real: Realization, q: np.ndarray, over: Dict) -> np.ndarray:
    """The unwritten state at the start of the sweep (relaxed from the write point)."""
    qq, _ = an.relax(real, q, over)
    return np.asarray(qq, float)[0]


REACHED_OFTEN = 10    # a search for stable states goes on until its starts have reached every state it knows this often
SEARCH_BATCH = 40     # relaxed starts added at a time, at least one batch
SEARCH_LIMIT = 320    # ... and at most this many
SEARCH_STEPS = 4000   # Runge-Kutta steps of a relaxed start: they take it near a state, and Newton does the rest
SEARCH_SEED = 20261223   # the relaxed starts have their own generator: they do not move the caller's
MARGINAL = 1e-6       # a state whose slowest rate is below this times its fastest belongs to a family of states


def _marginal(kappa: np.ndarray) -> bool:
    return float(np.min(np.abs(np.real(kappa)))) <= MARGINAL * max(float(np.max(np.abs(kappa))), 1e-12)


def _relaxed_starts(real: Realization, rng, over: Dict) -> List[np.ndarray]:
    """SEARCH_BATCH random states after a noise-free relaxation of at most SEARCH_STEPS steps of the fastest rate
    (analysis.rate_dt). It need not settle: a weakly damped state would take minutes to."""
    q, dt = real.carrier.sample(rng, SEARCH_BATCH), an.rate_dt(real)
    with np.errstate(all="ignore"):
        for i in range(SEARCH_STEPS):
            q = real.carrier.wrap(_rk4_step(lambda x, _: real.F(x, **over), q, 0.0, dt))
            if i % 200 == 199:
                q = q[np.all(np.isfinite(q), axis=1)]
                if not len(q) or float(np.max(np.linalg.norm(real.F(q, **over), axis=1))) < 1e-6:
                    break
    return [x for x in q if np.all(np.isfinite(x))]


def _search(real: Realization, rng, over: Dict, n_starts: int, seeds, same) -> List[np.ndarray]:
    """The stable zeros of the drift, each once, in the order in which they are found; same(q, kappa, s, kappa_s) says
    whether two zeros are one. Damped Newton starts first from the seeds and from n_starts random states, and then from
    the ends of noise-free relaxations of further random states.

    A fixed number of Newton searches misses states, for two reasons. Newton follows the inverse Jacobian and not the
    dynamics, and prefers saddles where they are many: on the triangle of rf-SQUIDs at beta = 1.5, whose eight states lie
    outside the box of the starts, 2 of 300 searches end at a stable state, while relaxations from 60 of the same starts
    reach all eight. And a state that is found seldom can be missed by chance: at the end of the sweep through beta =
    1.177 each of the six frustrated states is found by 0 to 10 of 40 searches, and the one that was missed holds 4 % of
    the trajectories.

    How often the known states have been reached says how likely a miss is: a state as easy to reach as the one reached
    least, n times, is missed with probability about exp(-n), and one half as easy with exp(-n / 2). After a first batch
    of relaxed starts the search therefore goes on until every known state, those found from the seeds included, has been
    reached REACHED_OFTEN times, or until SEARCH_LIMIT relaxed starts. States with a marginal direction are left out of
    this count and are not added by the relaxed starts, since on a continuous family of states every start ends at another
    point."""
    found: List[Tuple[np.ndarray, np.ndarray]] = []
    hits: List[int] = []

    def add(starts, count: int, isolated_only: bool = False) -> None:
        for q in starts:
            q, ok = an.newton(real, q, over)
            if not ok or not np.all(np.isfinite(q)):
                continue
            kappa = an.kappa_spectrum(real, q, over)
            if an.n_unstable(kappa) != 0:
                continue
            j = next((i for i, (s, ks) in enumerate(found) if same(q, kappa, s, ks)), None)
            if j is None:
                if isolated_only and _marginal(kappa):
                    continue
                found.append((np.asarray(q, float), kappa))
                hits.append(0)
                j = len(found) - 1
            hits[j] += count

    first = real.carrier.sample(rng, n_starts)
    if seeds is not None and len(seeds):
        add(np.atleast_2d(np.asarray(seeds, float)), 0)
    add(first, 1)
    own, relaxed = np.random.default_rng(SEARCH_SEED), 0
    while n_starts > 0 and relaxed < SEARCH_LIMIT and (
            relaxed == 0 or any(h < REACHED_OFTEN and not _marginal(k) for h, (_, k) in zip(hits, found))):
        add(_relaxed_starts(real, own, over), 1, isolated_only=True)
        relaxed += SEARCH_BATCH
    return [q for q, _ in found]


def stable_states(real: Realization, rng, over: Dict, n_starts: int = 40, seeds=None) -> List[np.ndarray]:
    """Stable fixed points at `over`, from random starts and from the given seeds (states that a sweep reaches: the
    written states can lie outside the box from which random starts are drawn), each zero once (analysis.same_zero).
    How the search decides that no state is missing is described in _search."""
    return _search(real, rng, over, n_starts, seeds, lambda q, kq, s, ks: an.same_zero(real, q, kq, s, ks, over))


def stable_zeros(real: Realization, rng, over: Dict, n_starts: int = 40, seeds=None) -> List[np.ndarray]:
    """Every stable zero of the drift that damped Newton reaches from random starts and from the seeds, each taken by
    itself. stable_states merges zeros that lie closer than the tolerance of stored states, keeping the first one found;
    shortly after a crossing the written states lie closer than that to the unwritten branch, which is found first from
    the seeds of a sweep, and they are merged into it (on an underdamped mass at the mapping time the written states lay
    0.19 from the branch against a tolerance of 0.28, and none was found)."""
    starts = real.carrier.sample(rng, n_starts)
    if seeds is not None and len(seeds):
        starts = np.concatenate([np.atleast_2d(np.asarray(seeds, float)), starts])
    out = []
    for q in starts:
        q, ok = an.newton(real, q, over)
        if ok and np.all(np.isfinite(q)) and an.n_unstable(an.kappa_spectrum(real, q, over)) == 0:
            out.append(np.asarray(q, float))
    return out


ROOT_MERGE = 1e-4   # zeros of the drift closer than this times the base length (times sqrt of the coordinates) are one
                    # root: the accuracy of a damped-Newton zero, not the size of a stored state


def end_states(real: Realization, rng, over: Dict, n_starts: int = 40, seeds=None) -> List[np.ndarray]:
    """The stable states at the end of the sweep, among which the final states are assigned: the stable zeros that damped
    Newton reaches from random starts and from the seeds, with zeros merged only where they are the same root to within
    ROOT_MERGE of the base length. stable_states merges zeros within the tolerance of stored states, 0.05 of the base
    length; where the written states at the end of the sweep lie closer together than that, as on a narrow pitchfork
    (states at +-0.023 on a carrier of scale 3, against a tolerance of 0.15), they are taken as one state and the write
    is reported as having no choice."""
    tol = ROOT_MERGE * an.base_length(real) * np.sqrt(real.carrier.dim)
    return _search(real, rng, over, n_starts, seeds,
                   lambda q, kq, s, ks: real.carrier.distance(an._canon(real, q), an._canon(real, s)) < tol)


STATE_CHECKS = 32   # final states of each bias from which Newton looks for a state that the search missed: this many
                    # farthest from every known state, and as many evenly spaced


def states_of_trajectories(real: Realization, finals: Sequence[np.ndarray], stable: List[np.ndarray],
                           over: Dict) -> List[np.ndarray]:
    """The stable states that trajectories have reached and that `stable` does not hold. A final state belongs to such a
    state when Newton from it converges to a stable zero that is none of the known ones and is nearer to it than all of
    them. The random starts of the search need not reach every state; this check asks the trajectories themselves, so
    that none is assigned to a state it is not in for want of its own."""
    tol = ROOT_MERGE * an.base_length(real) * np.sqrt(real.carrier.dim)
    known, new = list(stable), []

    def nearest(q: np.ndarray) -> np.ndarray:
        return np.min(np.linalg.norm(real.carrier.diff(q[:, None, :], np.array(known)[None, :, :]), axis=-1), axis=1)

    for q in finals:
        q = q[np.all(np.isfinite(q), axis=1)]
        if not len(q):
            continue
        far = np.argsort(-nearest(q), kind="stable")[:STATE_CHECKS]
        even = np.linspace(0, len(q) - 1, min(STATE_CHECKS, len(q))).astype(int)
        for i in dict.fromkeys(np.concatenate([far, even]).tolist()):
            z, ok = an.newton(real, q[i], over)
            if not ok or not np.all(np.isfinite(z)):
                continue
            kappa = an.kappa_spectrum(real, z, over)
            if an.n_unstable(kappa) != 0 or _marginal(kappa):
                continue
            if any(real.carrier.distance(an._canon(real, z), an._canon(real, s)) < tol for s in known):
                continue
            if float(np.linalg.norm(real.carrier.diff(q[i], z))) < float(nearest(q[i][None])[0]):
                known.append(np.asarray(z, float))
                new.append(known[-1])
    return new


def _space_directions(k: int) -> List[np.ndarray]:
    """Directions in the critical space: +-each axis for k = 1; 8 directions on the unit circle of the first two axes
    and +-each further axis otherwise."""
    if k == 1:
        return [np.array([1.0]), np.array([-1.0])]
    dirs = []
    for j in range(8):
        e = np.zeros(k); e[0], e[1] = np.cos(j * pi / 4), np.sin(j * pi / 4)
        dirs.append(e)
    for a in range(2, k):
        for sg in (1, -1):
            e = np.zeros(k); e[a] = sg; dirs.append(e)
    return dirs


def swept_seeds(real: Realization, sweep: "Sweep", q0: np.ndarray, R: np.ndarray, t_end: float,
                dt: Optional[float] = None) -> np.ndarray:
    """End states of deterministic sweeps started from the unwritten state displaced along each direction of the critical
    space that law_at biases, by several amplitudes, at the crossing and half-way after it: the states a write can reach.
    (A sweep that itself favours one state carries small displacements to that state; larger ones reach the other. The
    axes of a critical plane alone reach four of the six frustrated states of a triangle, and the others were found only
    by a random start.)"""
    # fourth-order Runge-Kutta: the step of the fastest rate (analysis.rate_dt), which keeps a weakly damped focus stable
    dt = dt or 0.5 * an.rate_dt(real)
    b = an.base_length(real)
    out = []
    for t0 in (sweep.t_cross, 0.5 * (sweep.t_cross + t_end)):
        if t0 >= t_end:
            continue
        q_ref = q0.copy(); t = 0.0
        while t < t0 - 1e-12:
            h = min(dt, t0 - t)
            q_ref = _rk4_step(lambda x, s_: real.F(x, **sweep.over(s_)), q_ref, t, h)
            t += h
        q = np.array([q_ref + a * b * (R @ e) / np.linalg.norm(R @ e) for e in _space_directions(R.shape[1])
                      for a in (0.01, 0.1, 0.5, 2.0)])
        t = t0
        while t < t_end - 1e-12:
            h = min(dt, t_end - t)
            q = real.carrier.wrap(_rk4_step(lambda x, s_: real.F(x, **sweep.over(s_)), q, t, h))
            t += h
        out.append(q[np.all(np.isfinite(q), axis=1)])
    return np.concatenate(out) if out else np.zeros((0, q0.size))


# ------------------------------------------------------------------------------------------------ the sweep
class Sweep:
    """The control swept through the write point so that the critical rate grows at `rate` (as in
    construct.swept_write_check), from construct.sweep_half_time before the crossing to as long after it."""

    def __init__(self, real: Realization, nf: Dict, rate: float):
        g = abs(nf["kappa_slope"])
        if g <= 0:
            raise ValueError("the critical rate does not change along the control")
        self.real, self.param, self.vc, self.rate = real, nf["param"], float(nf["value"]), rate
        self.dv = float(np.sign(-nf["kappa_slope"]) * rate / g)
        self.t_cross = construct.sweep_half_time(real, nf, rate)
        self.T = 2 * self.t_cross

    def value(self, t: float) -> float:
        return self.vc - self.dv * self.t_cross + self.dv * t

    def over(self, t: float) -> Dict[str, float]:
        return {self.param: self.value(t)}


def saturation_time(gamma: float) -> Optional[float]:
    """The scaled time tau = sqrt(rate) (t - t_cross) at which the fluctuation of a swept pitchfork reaches the written
    amplitude, for the noise Gamma = D_s |a3| / rate: the variance Gamma sqrt(pi) exp(tau^2) (1 + erf tau) of the linear
    stage equals the squared amplitude tau. It grows as sqrt(ln(1/Gamma)) at weak noise. None above Gamma of about 0.147,
    where the fluctuation already spans the written states at the crossing."""
    if gamma <= 0:
        return None
    grid = np.linspace(1e-3, 12.0, 12000)
    excess = np.log(gamma * sqrt(pi)) + grid ** 2 + np.log1p(np.vectorize(erf)(grid)) - np.log(grid)
    below = np.nonzero(excess < 0)[0]
    return float(grid[below[-1]]) if below.size else None


def unsettled_fraction(real: Realization, finals: np.ndarray, stable: List[np.ndarray], reference: np.ndarray) -> float:
    """The fraction of finite final states that have not left the unwritten state: nearer to it than half the distance
    from it to their nearest stable state. Such a state has not made its choice, and assign() labels it by where the
    noise happens to have left it."""
    ok = np.all(np.isfinite(finals), axis=1)
    if not np.any(ok):
        return 0.0
    q = finals[ok]
    S = np.array(stable)
    lab = np.argmin(np.linalg.norm(real.carrier.diff(q[:, None, :], S[None, :, :]), axis=-1), axis=1)
    from_ref = np.linalg.norm(real.carrier.diff(reference[None], q), axis=-1)
    amplitude = np.linalg.norm(real.carrier.diff(reference[None], S[lab]), axis=-1)
    return float(np.mean(from_ref < 0.5 * amplitude))


def unsettled_parts(real: Realization, lin: List[Dict], sims: List[np.ndarray], stable: List[np.ndarray]) -> Dict[str, float]:
    """The largest fraction, over the biases, that has not left the unwritten state at the end of the sweep: of the samples
    of the law and of the trajectories of the full dynamics. The two differ. Where the outcome map is a flow without noise,
    a sample near the unwritten state leaves it more slowly than a trajectory, which the noise keeps moving."""
    return {"law": max([unsettled_fraction(real, r["final"], stable, r["reference_end"]) for r in lin], default=0.0),
            "full_dynamics": max([unsettled_fraction(real, q, stable, r["reference_end"]) for q, r in zip(sims, lin)], default=0.0)}


def _rk4_step(f, q, t, h):
    k1 = f(q, t); k2 = f(q + 0.5 * h * k1, t + 0.5 * h); k3 = f(q + 0.5 * h * k2, t + 0.5 * h); k4 = f(q + h * k3, t + h)
    return q + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)


# ------------------------------------------------------------------------------------------------ the law
def branch_step(real: Realization, q: np.ndarray, q_prev: Optional[np.ndarray], over: Dict[str, float],
                crossing: Tuple[np.ndarray, np.ndarray], max_step: Optional[float] = None) -> Tuple[np.ndarray, bool]:
    """One step along the unwritten branch: Newton from the secant predictor through the last two points.

    Near a pitchfork the Jacobian is singular along the crossing direction, and the written branches leave the unwritten
    one there with a speed that diverges as (t - t_c)^(-1/2). Newton started from the last point lands a little off the
    unwritten branch and converges to the nearest root, which just after the crossing can be a written one: step by step
    the followed branch then slides onto a written state. The secant predictor lies on the unwritten branch to second
    order in the step, and a correction larger than BRANCH_SMOOTH times the branch's own motion over the last step keeps
    only its part across the crossing directions, since along them it would be a step onto a written branch. Returns the
    new point and whether Newton converged within the bound on a step, `max_step` (a tenth of the base length by
    default, for the fine step of the reference; a coarse grid on which the branch moves further between points passes
    its own)."""
    Rx, Lx = crossing
    pred = q if q_prev is None else q + real.carrier.diff(q_prev, q)
    q_next, ok = an.newton(real, pred, over)
    q_next = np.asarray(q_next, float)
    bound = 0.1 * an.base_length(real) if max_step is None else max_step
    if not (ok and np.all(np.isfinite(q_next)) and np.linalg.norm(real.carrier.diff(q, q_next)) <= bound):
        return q_next, False
    own = 0.0 if q_prev is None else float(np.linalg.norm(real.carrier.diff(q_prev, q)))
    move = real.carrier.diff(pred, q_next)
    # a branch that has not yet moved gives no scale for its motion, and a correction there is the branch setting off
    if q_prev is not None and own > 0.0 and float(np.linalg.norm(move)) > BRANCH_SMOOTH * own + 1e-9 * an.base_length(real):
        q_next = pred + move - Rx @ (Lx.T @ move)
    return q_next, True


def branch_at_crossing(real: Realization, sweep: Sweep, q0: np.ndarray, crossing: Tuple[np.ndarray, np.ndarray],
                       n_steps: int = 400) -> np.ndarray:
    """The branch followed by Newton from the start of the sweep to the crossing, with the flow carrying the state where
    the branch ends. A start on the branch of the write arrives at the write point, whatever the lag of the sweep behind
    the branch; a start on another stable state stays there."""
    F = lambda q, s: real.F(q, **sweep.over(s))    # noqa: E731
    h = sweep.t_cross / n_steps
    q, q_prev, t = q0.copy(), None, 0.0
    for _ in range(n_steps):
        q_next, ok = branch_step(real, q, q_prev, sweep.over(t + h), crossing)
        if ok:
            q, q_prev = q_next, q
        else:
            q, q_prev = real.carrier.wrap(_rk4_step(F, q, t, h)), None
        t += h
    return q


def start_of_sweep(real: Realization, sweep: Sweep, qc: np.ndarray, crossing: Tuple[np.ndarray, np.ndarray],
                   n_steps: int = 400) -> Tuple[np.ndarray, str]:
    """The unwritten state at the start of the sweep: the branch followed back from the write point, where it reaches the
    start and is stable there; otherwise the state relaxed from the write point at the start, which can be another stable
    state (the branch ends in a fold before the start) or none, since the write point need not lie in the basin of the
    unwritten state at the start."""
    h = sweep.t_cross / n_steps
    q, q_prev, t = qc.copy(), None, sweep.t_cross
    for _ in range(n_steps):
        q_next, ok = branch_step(real, q, q_prev, sweep.over(t - h), crossing)
        if not ok:
            break
        q, q_prev, t = q_next, q, t - h
    else:
        rate = float(np.max(np.linalg.eigvals(an.jacobian(real, q, sweep.over(0.0))).real))
        if rate < 0.0:
            return q, "the unwritten branch followed back from the write point"
    return _relaxed(real, qc, sweep.over(0.0)), "relaxed from the write point"


def noise_curvature_drift(real: Realization, q: np.ndarray, over: Dict, R: np.ndarray, D: float) -> np.ndarray:
    """The drift 1/2 F''[C_perp] that the fluctuations across the critical space give the mean state through the
    curvature of the drift, at a point q of the path. C is the stationary covariance of the linear drift under the noise
    2D, from the modes of the Jacobian, without the pairs of modes that both lie in the critical space (the k modes of
    largest overlap with R), as fast_noise_drift does for one slow mode; C_perp is its part in the directions orthogonal to
    the critical space. A linear stage carries the noise to first order and leaves this drift out: on the driven Kerr
    resonators, where the second quadrature relaxes slowly and the reduced law is withdrawn, its omission put the offset
    of the write about 0.2 from the full dynamics, the shift between the noise of the fast direction on and off.

    Only the fluctuations across the critical space enter. The linear stage also leaves out the curvature along the
    critical direction itself (a2 <s^2>), and where the modes are far from orthogonal the part of the critical coordinate's
    own fluctuation that a split by modes assigns to a relaxing mode is not separable from it: on weakly damped masses,
    whose relaxing mode (1, -g) lies almost along the critical one (1, 0), the covariance of the relaxing modes and its
    correlation with the critical one, bent by the force along x, moved the offset of the underdamped Gaussian trap to
    -1.52 (all pairs but the critical one) or +0.17 (the relaxing pairs alone) against -0.70; across the critical space
    the velocity fluctuations meet no curvature, and the offset is -0.70. (The covariance that the linear stage itself
    carries does not serve either: where the relaxing direction is slow, its correlation with the critical mode grows after
    the crossing, and the drift from it sent every sample to one state.) Zero in one dimension or without noise.

    This drift is the stationary, unconditioned estimate of the second-order shift. A write in one direction takes the
    shift from second_order_selection instead, which uses the covariance the sweep generates and conditions it on the
    undecided samples; this drift remains the correction of writes in two or more directions."""
    q = np.asarray(q, float)
    n, k = q.size, R.shape[1]
    if n <= k or D <= 0:
        return np.zeros(n)
    J = an.jacobian(real, q, over)
    ev, VR = np.linalg.eig(J)
    VL = np.linalg.inv(VR)
    Qr, _ = np.linalg.qr(R)
    overlap = np.linalg.norm(Qr.T @ VR, axis=0) / np.linalg.norm(VR, axis=0)
    crit = set(np.argsort(-overlap)[:k].tolist())
    C = np.zeros((n, n), complex)
    for i in range(n):
        for j in range(n):
            den = -(ev[i] + np.conj(ev[j]))
            if (i in crit and j in crit) or den.real <= 0:
                continue
            C += np.outer(VR[:, i], VR[:, j].conj()) * 2.0 * D * (VL[i] @ VL[j].conj()) / den
    Pp = np.eye(n) - Qr @ Qr.T
    Cp = Pp @ (0.5 * (C.real + C.real.T)) @ Pp
    lam, U = np.linalg.eigh(0.5 * (Cp + Cp.T))
    f0 = np.asarray(real.F(q, **over), float)
    eps = 1e-3 * an.base_length(real)
    out = np.zeros(n)
    for l_, u in zip(lam, U.T):
        fp = np.asarray(real.F(real.carrier.wrap(q + eps * u), **over), float)
        fm = np.asarray(real.F(real.carrier.wrap(q - eps * u), **over), float)
        out += 0.5 * l_ * (fp + fm - 2.0 * f0) / eps ** 2
    return out


SECOND_ORDER_SAMPLES = 0      # samples of the first-order deviation for a sampled check of the shift and of its spread (the
                              # law takes the spread in closed form from next_order_selection); 0: none
SECOND_ORDER_SEED = 12345     # their own generator: the estimate does not move the stream of the law or of the certificate


def half_curvature_along(real: Realization, q: np.ndarray, over: Dict, lam: np.ndarray, eps: float) -> np.ndarray:
    """The matrix M with delta^T M delta = lam . (1/2) F''[delta, delta] at q: half the Hessian of the scalar lam . F,
    by central differences."""
    n = q.size
    E = np.eye(n) * eps
    pts = [q]
    for a in range(n):
        pts += [q + E[a], q - E[a]]
    pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
    for a, b in pairs:
        pts += [q + E[a] + E[b], q + E[a] - E[b], q - E[a] + E[b], q - E[a] - E[b]]
    g = np.array([np.asarray(real.F(real.carrier.wrap(p), **over), float) @ lam for p in pts])
    M = np.zeros((n, n))
    for a in range(n):
        M[a, a] = (g[1 + 2 * a] + g[2 + 2 * a] - 2.0 * g[0]) / eps ** 2
    base = 1 + 2 * n
    for i, (a, b) in enumerate(pairs):
        v = (g[base + 4 * i] - g[base + 4 * i + 1] - g[base + 4 * i + 2] + g[base + 4 * i + 3]) / (4.0 * eps ** 2)
        M[a, b] = M[b, a] = v
    return 0.5 * M


def second_order_selection(real: Realization, sweep: Sweep, ts: np.ndarray, qs: np.ndarray, Js: np.ndarray, C: np.ndarray,
                           m: np.ndarray, ell: np.ndarray, d_end: float, D: float,
                           n_mc: int = SECOND_ORDER_SAMPLES, seed: int = SECOND_ORDER_SEED) -> Dict[str, object]:
    """The selection of a write in one direction to second order in the deviation from the path of the sweep.

    To first order the deviation delta is Gaussian, with the mean m (the forcing of the sweep and the bias) and the
    covariance C that the sweep generates, and the critical coordinate at the end of the linear stage, s1 = l . delta,
    has the mean mu and the spread sigma: the write goes to one state with the probability Phi(mu / sigma). The
    curvature of the drift adds to the critical coordinate the second-order term
        s2 = int lam(t) . (1/2) F''[delta(t), delta(t)] dt,
    where lam is the adjoint that carries a push at the time t to the critical coordinate at the end
    (d lam / dt = -J^T lam, lam(t*) = l). The sign of s1 + s2 is decided by the samples whose s1 ends near zero, so the
    statistic is shifted by the mean of s2 among those samples, not among all:
        z = mu / sigma + Delta,   Delta = (1 / sigma) int tr(M (Sigma + nu nu^T)) dt,
    with M = half the Hessian of lam . F, c = C lam the covariance of delta with s1, Sigma = C - c c^T / sigma^2 the
    covariance of delta given s1, and nu = m - c mu / sigma^2 its mean given s1 = 0. The condition removes the
    fluctuation along the growing critical direction, which the unconditioned mean (Delta_unconditioned, and the
    stationary drift of noise_curvature_drift) counts in full: on the Rydberg ensemble the unconditioned shift is -52.9
    and the conditioned one -0.128, and the offset of the write is 0.087 against 0.086 in the full dynamics.

    A shift of the mean describes the selection where s2 varies little among the undecided samples. eta is the variance
    of s2 at s1 = 0 over sigma^2, from n_mc samples of the first-order deviation (for a Gaussian first order the
    conditional mean and variance of s2 are quadratic in s1, and both are fitted). On ten carriers held out from the
    development the response constant and the offset were within the gate of the full dynamics at all eight write
    points with eta below 0.1; on the three with eta at or above it (a slow partner at the edge of the
    limit, a slow variable that pumps strongly, one that shifts the rate) the offset of two was still right and the
    response constant of all three was 0.07 to 0.12 above the full dynamics: a spread of the push among the undecided
    samples lowers the response to a bias, which no shift of the mean gives.

    ts, qs, Js: the times, states and Jacobians of the path; C[i]: the covariance in all variables; m[i, j]: the mean
    under bias j; ell: the left critical vector; d_end: the lag of the path behind the branch along it at the end."""
    N, n, nb = len(ts) - 1, qs.shape[1], m.shape[1]
    lam = np.zeros((N + 1, n))
    lam[N] = ell
    for i in range(N - 1, -1, -1):
        dt = ts[i + 1] - ts[i]
        d1 = Js[i + 1].T @ lam[i + 1]
        lam[i] = lam[i + 1] + 0.5 * dt * (d1 + Js[i].T @ (lam[i + 1] + dt * d1))
    var = float(ell @ C[N] @ ell)
    sigma = sqrt(var)
    mu = m[N] @ ell + d_end                                    # one per bias
    w = np.zeros(N + 1)
    w[:-1] += 0.5 * np.diff(ts)
    w[1:] += 0.5 * np.diff(ts)
    eps = 1e-3 * an.base_length(real)
    M = np.array([half_curvature_along(real, qs[i], sweep.over(ts[i]), lam[i], eps) for i in range(N + 1)])
    c = np.einsum("tij,tj->ti", C, lam)
    Sig = C - np.einsum("ti,tj->tij", c, c) / var
    f_sig = np.einsum("tij,tij->t", M, Sig)                     # the part from the covariance given s1
    f_unc = np.einsum("tij,tij->t", M, C)                       # the same with the covariance of the sweep, unconditioned
    nu = m - c[:, None, :] * (mu / var)[None, :, None]
    f_nu = np.einsum("tij,tbi,tbj->tb", M, nu, nu)
    out: Dict[str, object] = {"sigma": sigma, "mu": mu.tolist(), "d_end": d_end,
                              "Delta_cov": float(np.sum(w * f_sig)) / sigma,
                              "Delta_mean": (np.sum(w[:, None] * f_nu, axis=0) / sigma).tolist(),
                              "Delta_unconditioned": float(np.sum(w * f_unc)) / sigma}
    out["Delta"] = [out["Delta_cov"] + v for v in out["Delta_mean"]]
    out["z_linear"] = (mu / sigma).tolist()
    out["z"] = [z + d for z, d in zip(out["z_linear"], out["Delta"])]
    if n_mc > 0:
        rng = np.random.default_rng(seed)
        xi = np.zeros((n_mc, n))
        s2 = np.zeros((nb, n_mc))
        for i in range(N + 1):
            if w[i] > 0:
                # (xi + m)^T M (xi + m) for every bias from one product xi M (M is symmetric)
                xM = xi @ M[i]
                quad = np.einsum("si,si->s", xM, xi)
                for j in range(nb):
                    s2[j] += w[i] * (quad + 2.0 * (xM @ m[i, j]) + m[i, j] @ M[i] @ m[i, j])
            if i < N:
                dt = ts[i + 1] - ts[i]
                d1 = xi @ Js[i].T
                xi = xi + 0.5 * dt * (d1 + (xi + dt * d1) @ Js[i + 1].T) + sqrt(2 * D * dt) * rng.standard_normal((n_mc, n))
        s1c = xi @ ell
        out["sampled"] = {"samples": n_mc, "sigma": float(np.std(s1c)), "rows": []}
        for j in range(nb):
            s1 = s1c + mu[j]
            X = np.stack([np.ones(n_mc), s1 / sigma, (s1 / sigma) ** 2], axis=1)
            coef, *_ = np.linalg.lstsq(X, s2[j], rcond=None)
            res = s2[j] - X @ coef
            vcoef, *_ = np.linalg.lstsq(X, res ** 2, rcond=None)
            out["sampled"]["rows"].append({"conditional_mean_over_sigma": float(coef[0]) / sigma,
                                           "eta": float(max(vcoef[0], 0.0)) / var,
                                           "eta_unconditional": float(np.var(s2[j])) / var})
        out["eta"] = max(r["eta"] for r in out["sampled"]["rows"])
    return out


SELECTION_WHOLE_LIMIT = 0.1   # the push is kept whole where each expanded term (third order, slope of the push, slope of the spread)
                              # corrects the offset and the response (per unit of the first-order response) by less than this
SELECTION_WRONG_SIGN = 1e-3   # and where the linear form in s1 reverses the decision for less than this fraction of samples
SELECTION_THETA_NODES = 96    # Gauss-Legendre nodes of the inversion of the characteristic function
SELECTION_THETA_RANGE = 10.0  # its range in theta sigma
NEXT_ORDER_LIMIT = 0.1        # the next order of the selection is claimed where the larger of its corrections of the offset and
                              # of the response is below this: an expansion is claimed where its last term is small


def _hessian_stencil(n: int):
    """Offsets (in units of eps) of the points of a central-difference Hessian, and the pairs they belong to."""
    E = np.eye(n)
    pts = [np.zeros(n)]
    for a in range(n):
        pts += [E[a], -E[a]]
    pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
    for a, b in pairs:
        pts += [E[a] + E[b], E[a] - E[b], -E[a] + E[b], -E[a] - E[b]]
    return np.array(pts), pairs


def _hessian_from(vals: np.ndarray, n: int, pairs, eps: float) -> np.ndarray:
    """H[a, b, c] = d^2 F_a / dx_b dx_c from the values of F (points, n) on the stencil."""
    H = np.zeros((n, n, n))
    for b in range(n):
        H[:, b, b] = (vals[1 + 2 * b] + vals[2 + 2 * b] - 2.0 * vals[0]) / eps ** 2
    base = 1 + 2 * n
    for i, (b, c) in enumerate(pairs):
        v = (vals[base + 4 * i] - vals[base + 4 * i + 1] - vals[base + 4 * i + 2] + vals[base + 4 * i + 3]) / (4.0 * eps ** 2)
        H[:, b, c] = H[:, c, b] = v
    return H


def curvature_tensors(real, q: np.ndarray, over: Dict, lam: np.ndarray, eps: float, eps3: float):
    """The second derivative of the drift at q, H[a, b, c], and the third derivative of lam . F, T[b, c, d], by central
    differences (the third from the Hessians at q +- eps3 e_d), in one call of the drift."""
    n = q.size
    off, pairs = _hessian_stencil(n)
    k = len(off)
    centres = [q] + [q + s * eps3 * np.eye(n)[d] for d in range(n) for s in (1.0, -1.0)]
    pts = np.concatenate([c[None] + eps * off for c in centres])
    vals = np.asarray(real.F(real.carrier.wrap(pts), **over), float)
    Hs = [_hessian_from(vals[i * k:(i + 1) * k], n, pairs, eps) for i in range(len(centres))]
    T = np.zeros((n, n, n))
    for d in range(n):
        T[:, :, d] = np.einsum("a,abc->bc", lam, Hs[1 + 2 * d] - Hs[2 + 2 * d]) / (2.0 * eps3)
    # symmetrise over the three indices: the mixed differences agree only to the accuracy of the stencil
    T = (T + T.transpose(0, 2, 1) + T.transpose(1, 0, 2) + T.transpose(1, 2, 0) + T.transpose(2, 0, 1) + T.transpose(2, 1, 0)) / 6.0
    return Hs[0], T


def next_order_selection(real: Realization, sweep: Sweep, ts: np.ndarray, qs: np.ndarray, Js: np.ndarray, C: np.ndarray,
                         m: np.ndarray, ell: np.ndarray, d_end: float, D: float, null_bias: bool = False) -> Dict[str, object]:
    """The selection of a write in one direction one order beyond second_order_selection.

    With s1, s2, s3 the critical coordinate at the end of the linear stage to first, second and third order in the
    deviation, g(s) = E[s2 | s1 = s] and v(s) = Var(s2 | s1 = s), the statistic is z = mu / sigma + Delta + delta2 with
        delta2 = E[s3 | s1 = 0] / sigma - Delta g'(0) - v'(0) / (2 sigma) - (1/2) (mu / sigma) eta,    eta = v(0) / sigma^2.
    The first term is the mean of the third-order coordinate among undecided samples (the curvature acting on the
    second-order deviation, and the third derivative of the drift on the first). The second corrects where the
    undecided samples are: the second-order push depends on the first-order coordinate, so the samples that end on the
    boundary are not those with s1 = 0. The third is the same for the spread of the push. The fourth is a loss of
    sharpness: a push that varies among undecided samples widens the distribution of the critical coordinate.

    Every term is odd in the forcing: for a sweep without forcing and without bias delta2 vanishes. It is therefore the
    sum of a correction of the offset and one of the response, where the shift of second_order_selection, which is
    even, moves offsets only. On ten carriers held out from its development, the response constant of version 13 was
    above the full dynamics by 0.034 on average over the eleven write points where the correction is below
    NEXT_ORDER_LIMIT, and by 0.005 with these terms; three of those points have a spread eta above 0.1 (a rate
    modulated by a slow oscillator, 0.36). On the one case with a larger correction (two strong slow pumps whose mean
    pushes cancel, 0.38) the terms overshoot as far as the second order undershoots. The offsets of that set do not
    move; the offset of the magnon swept through its cusp, 0.07 beyond the full dynamics to second order, is repaired
    in part only (0.02 beyond) and not at other strengths of the noise.

    How the terms are computed. Each is a moment of a Gaussian process and is given in closed form; nothing is
    sampled (the held-out set was run with estimates from samples conditioned on s1, with which these agree within the
    sampling errors on every carrier of the sets). Every conditional moment is the difference of two unconditioned
    ones that grow with the critical mode: on the Rydberg ensemble the unconditioned spread is a million times the
    conditioned one. Integrated as differential equations and subtracted from integrals taken by another rule, they
    differ by more than their difference, and the spread came out negative. The first-order deviation is therefore
    taken as the discrete process of the scheme,
        xi_{i+1} = A_i xi_i + sqrt(2 D dt) N,        A_i = I + dt (J_i + J_{i+1}) / 2 + dt^2 J_{i+1} J_i / 2,
    with its own covariance C_i, adjoint lam_i = A_i^T lam_{i+1} and c_i = C_i lam_i, and every integral as the sum with
    the trapezoid weights w. Each conditional moment is then an identity between finite sums and loses only rounding.
    var is the variance of s1; among the samples with s1 = s the deviation has the mean nu_i + c_i s / var and a
    fluctuation with K(i, i') = A_{i-1} ... A_{i'} C_{i'} - c_i c_i'^T / var for i > i'. M is half the Hessian of
    lam . F, L2 = 2 M, H the second derivative of the drift, T the third derivative of lam . F. Then
        g'(0) = (2 / var) sum w nu^T M c,    v(0) = V0 + 4 Q(nu, nu),    v'(0) = (8 / var) Q(c, nu),
        Q(a, b) = Q_G(a, b) - (sum w a^T M c)(sum w c^T M b) / var,
        Q_G(a, b) = sum w [a^T M P_b + b^T M P_a] + sum w^2 a^T M C M b,        P_b(i+1) = A_i (P_b(i) + w_i C M b),
        V0 = 2 [S - (2 / var) Q_G(c, c) + (sum w c^T M c)^2 / var^2],
        S = 2 sum w tr(M Z) + sum w^2 tr(M C M C),        Z(i+1) = A_i (Z(i) + w_i C M C) A_i^T,
        E[s3 | s1 = 0] = sum w { nu^T L2 dbar2 + tr(L2 X) + T[nu, Sigma] / 2 + T[nu, nu, nu] / 6 },    X = Y - a c^T / var,
    where the second-order deviation follows the scheme with its source S = H[d1, d1] / 2,
        d2_{i+1} = A_i d2_i + dt [(I + dt J_{i+1}) S_i + S_{i+1}] / 2,
    dbar2 is its mean (source H[Sigma + nu nu^T] / 2), Y = E[d2 xi^T] (sources N_jd = H_jbc nu_b C_cd, the first of a
    step carried by A_i^T) and a = E[d2 s1] (sources H[nu, c]). With `null_bias` one more bias is carried, without the
    forcing of the sweep and without bias, on which every term vanishes. The arguments are those of
    second_order_selection; `C`, the covariance integrated along the path, is not used."""
    base_length = an.base_length(real)
    ts, qs, Js, m, ell = (np.asarray(x, float) for x in (ts, qs, Js, m, ell))
    N, n, nb = len(ts) - 1, qs.shape[1], m.shape[1]
    Id = np.eye(n)
    dts = np.diff(ts)
    A = np.array([Id + 0.5 * dts[i] * (Js[i] + Js[i + 1]) + 0.5 * dts[i] ** 2 * Js[i + 1] @ Js[i] for i in range(N)])
    Cd = np.zeros((N + 1, n, n))
    for i in range(N):
        Cd[i + 1] = A[i] @ Cd[i] @ A[i].T + 2 * D * dts[i] * Id
    lam = np.zeros((N + 1, n))
    lam[N] = ell
    for i in range(N - 1, -1, -1):
        lam[i] = A[i].T @ lam[i + 1]
    var = float(ell @ Cd[N] @ ell)
    sigma = sqrt(var)
    mu = m[N] @ ell + d_end
    w = np.zeros(N + 1)
    w[:-1] += 0.5 * dts
    w[1:] += 0.5 * dts
    c = np.einsum("tij,tj->ti", Cd, lam)
    eps, eps3 = 1e-3 * base_length, 1e-2 * base_length
    means = [m[:, j, :] for j in range(nb)] + ([np.zeros((N + 1, n))] if null_bias else [])
    mus = list(mu) + ([0.0] if null_bias else [])
    nB = len(means)
    nus = [means[j] - c * (mus[j] / var) for j in range(nB)]

    def sources(i):
        H, T = curvature_tensors(real, qs[i], sweep.over(ts[i]), lam[i], eps, eps3)
        L2 = np.einsum("a,abc->bc", lam[i], H)
        M = 0.5 * L2
        Ci = Cd[i]
        Sig = Ci - np.outer(c[i], c[i]) / var
        out = {"T": T, "L2": L2, "M": M, "Sig": Sig, "CMC": Ci @ M @ Ci, "CMc": Ci @ M @ c[i], "bias": []}
        for j in range(nB):
            nu = nus[j][i]
            out["bias"].append({"CMnu": Ci @ M @ nu,
                                "S": 0.5 * np.einsum("abc,bc->a", H, Sig + np.outer(nu, nu)),
                                "N": np.einsum("jbc,b,cd->jd", H, nu, Ci),
                                "h": np.einsum("jbc,b,c->j", H, nu, c[i])})
        return out

    Z, Pc = np.zeros((n, n)), np.zeros(n)
    st = [{"P": np.zeros(n), "d2": np.zeros(n), "Y": np.zeros((n, n)), "a": np.zeros(n)} for _ in range(nB)]
    I = {"cMc": 0.0, "S": 0.0, "QGcc": 0.0, "cov": 0.0}
    Ij = [{"nuMc": 0.0, "nuMnu": 0.0, "QGcnu": 0.0, "QGnunu": 0.0, "third": 0.0} for _ in range(nB)]
    s = sources(0)
    Ms = []
    for i in range(N + 1):
        M, L2, T, Sig, wi, ci = s["M"], s["L2"], s["T"], s["Sig"], w[i], c[i]
        Ms.append(M)
        I["cMc"] += wi * float(ci @ M @ ci)
        I["S"] += 2.0 * wi * float(np.sum(M * Z)) + wi ** 2 * float(np.sum(M * s["CMC"].T))
        I["QGcc"] += 2.0 * wi * float(ci @ M @ Pc) + wi ** 2 * float(ci @ M @ s["CMc"])
        I["cov"] += wi * float(np.sum(M * Sig))
        for j in range(nB):
            nu, x, bj = nus[j][i], st[j], s["bias"][j]
            X = x["Y"] - np.outer(x["a"], ci) / var
            Ij[j]["nuMc"] += wi * float(nu @ M @ ci)
            Ij[j]["nuMnu"] += wi * float(nu @ M @ nu)
            Ij[j]["QGcnu"] += wi * float(ci @ M @ x["P"] + nu @ M @ Pc) + wi ** 2 * float(ci @ M @ bj["CMnu"])
            Ij[j]["QGnunu"] += 2.0 * wi * float(nu @ M @ x["P"]) + wi ** 2 * float(nu @ M @ bj["CMnu"])
            Ij[j]["third"] += wi * float(nu @ L2 @ x["d2"] + np.sum(L2 * X.T) + 0.5 * np.einsum("bcd,b,cd->", T, nu, Sig)
                                         + np.einsum("bcd,b,c,d->", T, nu, nu, nu) / 6.0)
        if i == N:
            break
        dt, Ai = dts[i], A[i]
        B = 0.5 * dt * (Id + dt * Js[i + 1])                  # what a source at the start of the step adds
        sn = sources(i + 1)
        Z = Ai @ (Z + wi * s["CMC"]) @ Ai.T
        Pc = Ai @ (Pc + wi * s["CMc"])
        for j in range(nB):
            b0, b1, x = s["bias"][j], sn["bias"][j], st[j]
            x["P"] = Ai @ (x["P"] + wi * b0["CMnu"])
            x["d2"] = Ai @ x["d2"] + B @ b0["S"] + 0.5 * dt * b1["S"]
            x["a"] = Ai @ x["a"] + B @ b0["h"] + 0.5 * dt * b1["h"]
            x["Y"] = Ai @ x["Y"] @ Ai.T + B @ b0["N"] @ Ai.T + 0.5 * dt * b1["N"]
        s = sn
    V0 = 2.0 * (I["S"] - (2.0 / var) * I["QGcc"] + I["cMc"] ** 2 / var ** 2)
    rows = []
    for j in range(nB):
        z0 = mus[j] / sigma
        Q_nunu = Ij[j]["QGnunu"] - Ij[j]["nuMc"] ** 2 / var
        Q_cnu = Ij[j]["QGcnu"] - I["cMc"] * Ij[j]["nuMc"] / var
        Delta = (I["cov"] + Ij[j]["nuMnu"]) / sigma
        eta = (V0 + 4.0 * Q_nunu) / var
        gp = 2.0 * Ij[j]["nuMc"] / var
        vp_over_2sigma = (8.0 / var) * Q_cnu / (2.0 * sigma)
        parts = {"third_order": Ij[j]["third"] / sigma, "slope_of_push": -Delta * gp, "slope_of_spread": -vp_over_2sigma,
                 "sharpness": -0.5 * z0 * eta}
        rows.append({"bias": "none" if (null_bias and j == nB - 1) else j, "z0": z0, "Delta": Delta, "eta": eta, "g_slope": gp,
                     "v_slope_over_2sigma": vp_over_2sigma, **parts, "delta2": sum(parts.values())})
    out: Dict[str, object] = {"sigma": sigma, "unconditioned_spread": float(2.0 * I["S"] / var),
                              "rows": [{k: (float(v) if not isinstance(v, (str, int)) else v) for k, v in r.items()} for r in rows]}
    if nb == 2:
        a, b = rows[0], rows[1]
        out["R_f"] = float(0.5 * (a["delta2"] + b["delta2"]))
        out["R_b"] = float(0.5 * (a["delta2"] - b["delta2"]))
    out["push_kept_whole"] = push_kept_whole(A, dts, D, w, np.array(Ms), lam, c, var, nus[:nb], mus[:nb],
                                             [rows[j]["third_order"] for j in range(nb)])
    if CONSISTENT_EXPANSION:
        try:
            out["consistent"] = consistent_selection(A, dts, D, w, np.array(Ms), lam, c, var, m, nus[:nb], mus[:nb], d_end, rows[:nb])
        except (ValueError, np.linalg.LinAlgError, FloatingPointError) as e:
            out["consistent"] = {"applied": False, "reason": f"{type(e).__name__}: {e}"}
    return out


def selection_choice(no: Dict, so: Dict) -> Optional[List[float]]:
    """The shift of the statistic from push_kept_whole, where its regime holds; None where it does not.

    The regime is stated on what push_kept_whole expands: each of the third-order mean, the slope of the push and the
    slope of the spread corrects the offset and the response, per unit of the first-order response, by less than
    SELECTION_WHOLE_LIMIT, and the linear form reverses the decision for less than SELECTION_WRONG_SIGN of the
    samples. The biases come in pairs toward the two sides, as law_at builds them."""
    pk = no.get("push_kept_whole")
    rows = [r for r in no.get("rows", []) if r["bias"] != "none"]
    if not pk or len(rows) < 2 or len(rows) % 2:
        return None
    rho = 0.0
    for f in range(len(rows) // 2):
        ra, rb = rows[2 * f], rows[2 * f + 1]
        half = 0.5 * (ra["z0"] - rb["z0"])
        for term in ("third_order", "slope_of_push", "slope_of_spread"):
            rho = max(rho, abs(0.5 * (ra[term] + rb[term])), abs(0.5 * (ra[term] - rb[term]) / half) if half else float("inf"))
    pk["size_expanded"] = rho
    pk["in_regime"] = bool(rho < SELECTION_WHOLE_LIMIT and max(pk["weight_wrong_sign"]) < SELECTION_WRONG_SIGN
                           and np.all(np.isfinite(pk["z"])))
    if not pk["in_regime"]:
        return None
    return [float(z) - float(mu) / float(so["sigma"]) for z, mu in zip(pk["z"], so["mu"])]


CONSISTENT_EXPANSION = False   # formula (9) in the law: off by default. It costs minutes per write point (six seeds of
                               # CONSISTENT_SAMPLES samples) and moves the response only where a slow outside fluctuation or a
                               # large push is present; with it off the law selects as before (push kept whole or the expansion).
                               # Read at the call: set completion.CONSISTENT_EXPANSION = True to use it.
CONSISTENT_SEEDS = (1, 2, 3, 4, 5, 6)   # independent sample seeds of formula (9): its value is the mean over them, its error
                                        # their standard error
CONSISTENT_SAMPLES = 16000    # samples of the first-order deviation per seed
CONSISTENT_BATCHES = 10       # generator streams per seed (the samples of a seed are drawn in this many batches)
CONSISTENT_LIMIT = 0.1        # formula (9) is claimed where each term it expands (third order, slope of the push and of the
                              # spread from the mean part of the slope) corrects the offset and the response by less than this
CONSISTENT_KXI = 1e-3         # and where the outside fluctuation's rate factor K_xi is not positive for less than this fraction


def _outside_fluctuation_sums(A, Ms, lam, c, var, m, nu, w, D, dts, n_mc, seed, batches=CONSISTENT_BATCHES):
    """Sums over samples of the first-order deviation along the discrete process, for formula (9) of consistent_selection.

    The deviation is split into the part that enters the critical coordinate (injected along lam_i / |lam_i|^2 at each
    node) and the outside part xi_perp. For each sample and bias: W = sum w d^T M d, the push on a sample at the
    boundary; V = 2 sum w d^T M c / var, its slope in the critical coordinate; V_xi = 2 sum w xi_perp^T M c / var, the
    part of that slope from the zero-mean outside fluctuation; K_xi, the factor by which the outside fluctuation
    multiplies the growth of the critical coordinate (1 + its rate, propagated); S0, the push that does not depend on s1
    with the outside fluctuation's rate kept whole; O2, the overlap of that push with the third-order mean, which
    E[s3 | s1 = 0] already holds. Each sample is drawn twice from the same generator: once for s1 and once for the
    path."""
    N, n = A.shape[0], A.shape[1]
    nb = nu.shape[1]
    g = c / var
    injK = np.array([g[i + 1] - A[i] @ g[i] for i in range(N)])
    lam2 = np.einsum("ti,ti->t", lam, lam)
    qn = lam / np.where(lam2 > 0, lam2, 1.0)[:, None]
    mpar = np.zeros_like(m)
    for i in range(N):
        f = m[i + 1] - np.einsum("ij,bj->bi", A[i], m[i])
        mpar[i + 1] = np.einsum("ij,bj->bi", A[i], mpar[i]) + np.outer(f @ lam[i + 1], qn[i + 1])
    mperp = m - mpar
    keys = ("Kxi", "Vxi", "V", "S0", "O2", "W")
    out = {k: [] for k in keys}
    per = [n_mc // batches + (1 if b < n_mc % batches else 0) for b in range(batches)]
    ell = lam[N]
    for b, nm in enumerate(per):
        noise = [sqrt(2 * D * dts[i]) for i in range(N)]
        rng = np.random.default_rng([seed, b])
        xi = np.zeros((nm, n))
        for i in range(N):
            xi = xi @ A[i].T + noise[i] * rng.standard_normal((nm, n))
        s1c = xi @ ell
        rng = np.random.default_rng([seed, b])
        xi = np.zeros((nm, n))
        xpar = np.zeros((nm, n))
        eK = np.zeros((nb, nm, n)); eB = np.zeros((nb, nm, n)); e1 = np.zeros((nb, nm, n)); e2 = np.zeros((nb, nm, n))
        Vxi = np.zeros((nb, nm)); V = np.zeros((nb, nm)); W = np.zeros((nb, nm))
        for i in range(N + 1):
            zeta = xi - np.outer(s1c / var, c[i])
            xperp = xi - xpar
            d = zeta[None] + nu[i][:, None, :]
            dperp = xperp[None] + mperp[i][:, None, :]
            dpar = d - dperp
            if i == 0:
                eB[:] = dpar
            Mxi = xperp @ Ms[i]
            dens = lambda e: 2.0 * np.einsum("si,bsi->bs", Mxi, e)    # noqa: E731
            dMd = np.einsum("bsi,ij,bsj->bs", d, Ms[i], d)
            p = dMd - dens(dpar)
            W += w[i] * dMd
            V += w[i] * 2.0 * np.einsum("bsi,ij,j->bs", d, Ms[i], g[i])
            Vxi += w[i] * 2.0 * (Mxi @ g[i])[None, :]
            # e1 carries the push of the critical part injected so far; O2 is its overlap with the outside fluctuation
            rK, rB, r1, r2 = dens(eK), dens(eB) + p, dens(dpar) + p, dens(e1)
            eK += w[i] * rK[..., None] * qn[i]
            eB += w[i] * rB[..., None] * qn[i]
            e2 += w[i] * r2[..., None] * qn[i]
            e1 += w[i] * r1[..., None] * qn[i]
            if i < N:
                nz = noise[i] * rng.standard_normal((nm, n))
                xi_next = xi @ A[i].T + nz
                xpar = xpar @ A[i].T + np.outer(nz @ lam[i + 1], qn[i + 1])
                xi = xi_next
                zeta_n = xi - np.outer(s1c / var, c[i + 1])
                d_n = zeta_n[None] + nu[i + 1][:, None, :]
                dpar_n = d_n - ((xi - xpar)[None] + mperp[i + 1][:, None, :])
                AT = A[i].T
                eB = eB @ AT + (dpar_n - dpar @ AT)
                eK = eK @ AT + injK[i]
                e1 = e1 @ AT
                e2 = e2 @ AT
        out["Kxi"].append(eK @ ell); out["Vxi"].append(Vxi); out["V"].append(V)
        out["S0"].append(eB @ ell); out["O2"].append(e2 @ ell); out["W"].append(W)
    return {k: np.concatenate(v, axis=1) for k, v in out.items()}


def consistent_selection(A: np.ndarray, dts: np.ndarray, D: float, w: np.ndarray, Ms: np.ndarray, lam: np.ndarray,
                         c: np.ndarray, var: float, m: np.ndarray, nus, mus, d_end: float, rows: List[Dict],
                         seeds: Sequence[int] = CONSISTENT_SEEDS, n_mc: Optional[int] = None) -> Dict[str, object]:
    """The selection of a write in one direction by the expansion of next_order_selection with the exact remainders of
    its two parts that are known whole (formula (9) of the completed write law, version 21; estimated as in version 22):

        z = z14 + (z_B - z_B14),
        z_B   = Phi^-1( E Phi( (mu + E[s3 | s1 = 0] - O + (d_end + S0) / K_xi) / sigma ) ),
        z_B14 = mu/sigma + E[s3 | s1 = 0]/sigma + E[W]/sigma - (mu/sigma) Var(W)/(2 sigma^2) - (E[W] E[V_xi] + Cov(W, V_xi))/sigma,

    with z14 the statistic of next_order_selection (its rows). z_B keeps whole the push that does not depend on s1 and
    the rate from the zero-mean outside fluctuation, the two parts that are exact at second order; z_B14 is its
    expansion to the order of z14, so the bracket is the remainder beyond that order. Every mean part of the slope
    (the curvature on the lag, the critical side, a mean the bias drives) keeps the expanded form of z14. On a pump
    this is formula (3) of push_kept_whole; with no mean slope it is the outside rate kept whole; with neither large
    push nor outside fluctuation it is next_order_selection.

    Two estimators are equal in expectation: "cv", z14 + z_B - z_B14 with z_B14 from the samples, and "direct",
    z_B - (E[W] E[V_m] + Cov(W, V_m))/sigma with V_m = V - V_xi, which has no sampled copy of the push terms. Each is
    computed at every seed of `seeds` from n_mc samples. The biases come in pairs toward the two sides, as law_at builds
    them; for each pair the half-difference and the mean of the two statistics (the response and the offset) each take
    the estimator with the smaller standard error over the seeds, and the mean over the seeds. On the development
    carriers of versions 14 to 22 and four held-out sets (rate modulations, pumps, slaved cells, a magnon swept through
    its cusp, decoupled slow modulators) this held within four combined errors plus 0.02 at every point inside the
    regime (CONSISTENT_LIMIT, CONSISTENT_KXI), and on the decoupled slow modulators of the last set at every point
    outside it too, with a response below the full dynamics by up to 0.03 where the modulation is slow and strong."""
    from scipy.special import ndtr
    n_mc = CONSISTENT_SAMPLES if n_mc is None else int(n_mc)    # read at the call, so that a test can lower it
    nb = len(mus)
    if nb < 2 or nb % 2:
        return {"applied": False, "reason": "the biases do not come in pairs"}
    sigma = sqrt(var)
    nu = np.stack([np.asarray(x, float) for x in nus[:nb]], axis=1)
    mu = np.asarray(mus[:nb], float)
    third = np.array([float(r["third_order"]) for r in rows[:nb]])
    z14 = np.array([float(r["z0"] + r["Delta"] + r["delta2"]) for r in rows[:nb]])
    z0 = mu / sigma
    cv = np.zeros((len(seeds), nb)); direct = np.zeros((len(seeds), nb))
    first: List[Dict] = []
    for si, seed in enumerate(seeds):
        S = _outside_fluctuation_sums(A, Ms, lam, c, var, m, nu, w, D, dts, n_mc, seed)
        for j in range(nb):
            Wj, Vj, Vxi, Kxi, S0 = S["W"][j], S["V"][j], S["Vxi"][j], S["Kxi"][j], S["S0"][j]
            Vm = Vj - Vxi
            O = float(np.mean(S["O2"][j]))
            x = (mu[j] + third[j] * sigma - O + (d_end + S0) / Kxi) / sigma
            zB = ND.inv_cdf(min(max(float(np.mean(ndtr(x))), 1e-12), 1 - 1e-12))
            zB14 = (z0[j] + third[j] + Wj.mean() / sigma - 0.5 * z0[j] * Wj.var() / var
                    - (Wj.mean() * Vxi.mean() + np.cov(Wj, Vxi, bias=True)[0, 1]) / sigma)
            mslope = -(Wj.mean() * Vm.mean() + np.cov(Wj, Vm, bias=True)[0, 1]) / sigma
            cv[si, j] = z14[j] + zB - zB14
            direct[si, j] = zB + mslope
            if si == 0:
                first.append({"third_order": float(third[j]), "slope_of_push_m": float(-(Wj.mean() / sigma) * Vm.mean()),
                              "slope_of_spread_m": float(-np.cov(Wj, Vm, bias=True)[0, 1] / sigma),
                              "weight_Kxi_nonpositive": float(np.mean(Kxi <= 0))})
    if not (np.all(np.isfinite(cv)) and np.all(np.isfinite(direct))):
        return {"applied": False, "reason": "a statistic is not finite"}
    ns = len(seeds)
    z = np.zeros(nb); pairs = []
    for f in range(nb // 2):
        a, b = 2 * f, 2 * f + 1
        rec = {}
        for q, fn in (("half_difference", lambda X: 0.5 * (X[:, a] - X[:, b])), ("mean", lambda X: 0.5 * (X[:, a] + X[:, b]))):
            ests = {e: fn(X) for e, X in (("cv", cv), ("direct", direct))}
            err = {e: float(v.std(ddof=1) / sqrt(ns)) if ns > 1 else 0.0 for e, v in ests.items()}
            pick = min(err, key=lambda e: err[e])
            rec[q] = {"value": float(ests[pick].mean()), "error": err[pick], "estimator": pick,
                      "values": {e: v.tolist() for e, v in ests.items()}}
        z[a] = rec["mean"]["value"] + rec["half_difference"]["value"]
        z[b] = rec["mean"]["value"] - rec["half_difference"]["value"]
        pairs.append(rec)
    return {"applied": True, "z": z.tolist(), "z14": z14.tolist(), "pairs": pairs, "seeds": list(seeds), "samples": n_mc,
            "first_seed_terms": first}


def consistent_regime(cs: Dict, floors: Sequence[float]) -> List[Dict]:
    """For each pair of opposite biases of consistent_selection (at `floors` noise floors, in the order law_at builds
    them): the response constant and offset with their errors, and whether formula (9) is claimed there."""
    out = []
    t = cs["first_seed_terms"]
    for f, (rec, fl) in enumerate(zip(cs["pairs"], floors)):
        a, b = t[2 * f], t[2 * f + 1]
        sizes = {k: max(abs(0.5 * (a[k] + b[k])), abs(0.5 * (a[k] - b[k]) / fl))
                 for k in ("third_order", "slope_of_push_m", "slope_of_spread_m")}
        kx = max(a["weight_Kxi_nonpositive"], b["weight_Kxi_nonpositive"])
        out.append({"bias_floors": float(fl),
                    "response_constant": pi ** 0.25 * rec["half_difference"]["value"] / fl,
                    "response_constant_error": pi ** 0.25 * rec["half_difference"]["error"] / fl,
                    "offset": rec["mean"]["value"], "offset_error": rec["mean"]["error"],
                    "estimators": {"response_constant": rec["half_difference"]["estimator"], "offset": rec["mean"]["estimator"]},
                    "sizes": sizes, "weight_Kxi_nonpositive": kx,
                    "in_regime": bool(max(sizes.values()) < CONSISTENT_LIMIT and kx < CONSISTENT_KXI)})
    return out


def push_kept_whole(A: np.ndarray, dts: np.ndarray, D: float, w: np.ndarray, Ms: np.ndarray, lam: np.ndarray, c: np.ndarray,
                    var: float, nus, mus, thirds) -> Dict[str, object]:
    """The selection of a write in one direction with the part of the second-order push that does not depend on the
    first-order critical coordinate kept whole.

    Write the first-order deviation as delta1 = nu + c s1 / var + zeta, with zeta the part not correlated with s1 and
    so, being Gaussian, independent of it. Near the decision boundary s1 + s2 = (1 + V) s1 + W, where
    W = sum w (nu + zeta)^T M (nu + zeta) is the push on a sample that sits on the boundary and
    V = (2 / var) sum w (nu + zeta)^T M c says how that push grows with the sample's distance from it; both depend on
    zeta alone. The probability of a write toward the upper state is
        P = E_zeta Phi((mu + E[s3 | s1 = 0] + W / (1 + V)) / sigma) = P(X > 0),    X = (1 + V)(s1 + tau) + W,
    tau = E[s3 | s1 = 0]. Expanding it in the spread of W gives the terms of next_order_selection; kept whole, W acts
    through its distribution, which is one-sided for a pump and heavy-tailed for a product, and the response to a bias
    depends on the strength of the bias. On ten carriers held out from its development, at 0.5, 1 and 2 noise floors,
    this held at every write point inside SELECTION_WHOLE_LIMIT and SELECTION_WRONG_SIGN (27 of 27), including a strong
    product pump that the expansion misses by 0.12 and oscillating pumps with offsets of 1.7 and 2.7 noise units, and
    it gave every change of the response or of the offset with the strength of the bias that the full dynamics
    resolve there (4 of 4).

    Written in the first-order deviation xi of the discrete process (u = l . xi_N its critical coordinate at the end),
    with a = mu + tau, S_cc = sum w c^T M c and S_cnu = sum w c^T M nu, the products of the running sums with u cancel:
        X = sum_i w_i [xi_i^T M_i xi_i + 2 (M_i (nu_i + a c_i / var))^T xi_i] + (1 - 2 a S_cc / var^2) u - (S_cc / var^2) u^2
            + (1 + 2 S_cnu / var) a + sum w nu^T M nu.
    X is a quadratic form in a Gauss-Markov chain, and its characteristic function E exp(i theta X) follows from a
    backward Riccati recursion: with the value log E[exp(i theta (rest of X)) | xi_i = x] = x^T P x + p^T x + r and the
    noise of step i of variance s = 2 D dt,
        B = (I - 2 s P)^(-1),  P <- A_i^T P B A_i + i theta w_i M_i,  p <- A_i^T B p + i theta (local linear term),
        r <- r - (1/2) log det(I - 2 s P) + (s/2) p^T B p,
    from the terminal form at the end to xi_0 = 0. The probability is then
        P(X > 0) = 1/2 + (1/pi) int_0^inf Im E exp(i theta X) / theta d theta,
    by Gauss-Legendre quadrature in theta sigma on [0, SELECTION_THETA_RANGE].

    For a sample with 1 + V < 0 the linear form reverses the decision. V is Gaussian; the fraction of such samples is
    Phi(-(1 + q') / s_V), with q' its mean and s_V its spread, from a backward sum along the path. Where it is not
    negligible the push multiplies the critical coordinate (a modulated rate or stiffness), and this selection is not
    used."""
    N, n = len(dts), A.shape[1]
    nb = len(nus)
    sigma = sqrt(var)
    ell = lam[N]
    S_cc = float(np.einsum("t,ti,tij,tj->", w, c, Ms, c))
    a = np.array([float(mus[j]) + sigma * float(thirds[j]) for j in range(nb)])
    S_cnu = np.array([float(np.einsum("t,ti,tij,tj->", w, c, Ms, nus[j])) for j in range(nb)])
    q0 = np.array([float(np.einsum("t,ti,tij,tj->", w, nus[j], Ms, nus[j])) for j in range(nb)])
    qp = 2.0 * S_cnu / var
    beta = 1.0 - 2.0 * a * S_cc / var ** 2
    gamma = S_cc / var ** 2
    const = (1.0 + qp) * a + q0
    # the local linear terms, for every bias and step: 2 w_i M_i (nu_i + a c_i / var)
    lin = np.array([2.0 * np.einsum("t,tij,tj->ti", w, Ms, nus[j] + np.outer(np.ones(N + 1), [0.0] * n) + c * (a[j] / var))
                    for j in range(nb)])                                     # (nb, N + 1, n)
    # the weight of the wrong sign: V = q' + (2 / var) sum w (M c)^T zeta, Gaussian
    g = w[:, None] * np.einsum("tij,tj->ti", Ms, c)
    eta, cov_u, var_lin = g[N].copy(), 0.0, 0.0
    for i in range(N - 1, -1, -1):
        si = 2.0 * D * dts[i]
        var_lin += si * float(eta @ eta)
        cov_u += si * float(eta @ lam[i + 1])
        eta = g[i] + A[i].T @ eta
    s_V = 2.0 / var * sqrt(max(var_lin - cov_u ** 2 / var, 0.0))
    wrong = [float(ND.cdf(-(1.0 + qp[j]) / s_V)) if s_V > 0 else float(1.0 + qp[j] <= 0) for j in range(nb)]
    # the characteristic function on a grid of theta, for every bias at once
    xg, wg = np.polynomial.legendre.leggauss(SELECTION_THETA_NODES)
    scale = SELECTION_THETA_RANGE / (sigma * max(min(abs(1.0 + qp)), 0.25))
    th = 0.5 * scale * (xg + 1.0)
    wth = 0.5 * scale * wg
    Id = np.eye(n)
    iT = 1j * th
    P = iT[:, None, None] * (w[N] * Ms[N] - gamma * np.outer(ell, ell))[None]
    p = iT[None, :, None] * (lin[:, N, :] + beta[:, None] * ell[None])[:, None, :]
    r = np.zeros((nb, len(th)), complex)
    for i in range(N - 1, -1, -1):
        si = 2.0 * D * dts[i]
        G = Id[None] - 2.0 * si * P
        Bm = np.linalg.inv(G)
        sign, logabs = np.linalg.slogdet(G)
        r += -0.5 * (np.log(sign) + logabs)[None] + 0.5 * si * np.einsum("bki,kij,bkj->bk", p, Bm, p)
        p = np.einsum("ji,bkj->bki", A[i], np.einsum("kij,bkj->bki", Bm, p)) + iT[None, :, None] * lin[:, i, None, :]
        PB = P @ Bm
        P = np.einsum("ji,kjl,lm->kim", A[i], PB, A[i]) + iT[:, None, None] * (w[i] * Ms[i])[None]
        P = 0.5 * (P + np.transpose(P, (0, 2, 1)))
    phi = np.exp(r + iT[None, :] * const[:, None])
    prob = 0.5 + (1.0 / pi) * np.sum(wth[None] * phi.imag / th[None], axis=1)
    z = [ND.inv_cdf(min(max(float(pr), 1e-12), 1.0 - 1e-12)) for pr in prob]
    return {"probability": [float(x) for x in prob], "z": z, "weight_wrong_sign": wrong, "q_slope": qp.tolist(),
            "spread_of_slope": s_V, "W_mean_over_sigma": [float(x) for x in (q0 + sigma * 0.0) / sigma]}


def reference_path(real: Realization, sweep: Sweep, q0: np.ndarray, R: np.ndarray, L: np.ndarray, crossing: Tuple[np.ndarray, np.ndarray],
                   targets: Sequence[np.ndarray], strengths: Sequence[float], dt: float, D: float) -> Dict[str, object]:
    """The state the sweep really follows, with no bias and no noise, and the moments of the deviation from it: the
    covariance and the propagator of the critical space, the mean forced by the sweep, and the mean under each bias.

    The reference is the deterministic flow of the full drift, which lags behind the static branch, and the Jacobian is
    evaluated on it: where the relaxation rate changes along the sweep, the lag changes with it and the critical rate
    grows at a rate other than the declared one. From HOLD_BEFORE passage times before the crossing on, it stays along the
    directions that cross (`crossing`, the bases of the static critical space) on the branch followed by Newton through
    the crossing (after it, an unstable fixed point), since the free flow would leave for a written state there and the
    linearization about it would no longer describe the choice. What this constraint removes from the flow, the lag of the
    branch along those directions, enters the mean as a deterministic forcing: a sweep that itself favours one state. A
    direction that takes part in the write only because it is slow (R beyond `crossing`) still relaxes, and it follows the
    flow. Where Newton fails, the whole reference is carried by the flow. A held state is not reflected at the boundary of
    an orthant: a reflection takes it out of the range of the projection, and the two together can amplify it.

    The moments are integrated by Heun's rule with the Jacobians at both ends of each step, until the critical rate
    integrated since the crossing reaches GROWTH_STOP: the fluctuations present then decide the write, and noise added
    later is amplified less by that factor.

    A write in one direction is carried to second order: the mean is not pushed by noise_curvature_drift along the path,
    and the shift of second_order_selection is added to the critical mean under each bias at the end of the linear
    stage (`second_order` holds its quantities). In two or more directions the drift of noise_curvature_drift acts."""
    n = q0.size
    k = R.shape[1]
    second = k == 1 and D > 0
    Rx, Lx = crossing
    I = np.eye(n)
    F = lambda q, s: real.F(q, **sweep.over(s))    # noqa: E731
    bias = lambda q: np.array([real.write_force(q, target, h) for target, h in zip(targets, strengths)])    # noqa: E731
    t_hold = sweep.t_cross - HOLD_BEFORE / sqrt(sweep.rate)
    q_ref, q_branch, q_branch_prev = q0.copy(), q0.copy(), None
    C, Phi, mf, mb = np.zeros((n, n)), np.eye(k), np.zeros(n), np.zeros((len(targets), n))
    t, t_star, grown, ended_by = 0.0, None, 0.0, "end of the sweep"
    lag_at_crossing, rate_at_crossing = None, None
    J, b = an.jacobian(real, q_ref, sweep.over(t)), bias(q_ref)
    Jc = L.T @ J @ R
    g = np.zeros(n) if second else noise_curvature_drift(real, q_ref, sweep.over(t), R, D)
    full: Dict[str, List] = {"J": [J], "C": [C.copy()], "m": [mf[None] + mb]}
    kappa = float(np.max(np.linalg.eigvals(Jc).real))
    path: Dict[str, List] = {"t": [t], "q": [q_ref.copy()], "branch": [q_branch.copy()], "Phi": [Phi.copy()], "grown": [0.0], "cov": [np.zeros((k, k))],
                             "forced": [np.zeros(k)], "biased": [np.zeros((len(targets), k))], "d": [np.zeros(k)]}
    for i in range(int(np.ceil(sweep.T / dt))):
        if lag_at_crossing is None and t >= sweep.t_cross:
            lag_at_crossing = float(np.linalg.norm(real.carrier.diff(q_branch, q_ref)))
        q_free = _rk4_step(F, q_ref, t, dt)
        q_next, ok = branch_step(real, q_branch, q_branch_prev, sweep.over(t + dt), crossing)
        held = False
        if ok:
            q_branch, q_branch_prev = q_next, q_branch
            held = t + dt >= t_hold
        else:
            q_branch, q_branch_prev = real.carrier.wrap(q_free), None
        q_new = q_free + Rx @ (Lx.T @ real.carrier.diff(q_free, q_branch)) if held else q_free
        impulse = real.carrier.diff(q_new, q_free)     # what the reference does not follow: F(q_ref) - dq_ref/dt
        if not (held and real.carrier.kind == "orthant"):
            q_new = real.carrier.wrap(q_new)
        t_next = t + dt
        J_next, b_next = an.jacobian(real, q_new, sweep.over(t_next)), bias(q_new)
        Jc_next = L.T @ J_next @ R
        kappa_next = float(np.max(np.linalg.eigvals(Jc_next).real))
        # the deterministic forcing acts through the step: half of it before the flow of the step and half after. The
        # mean is also pushed by the drift that the fluctuations outside the critical space give it through the
        # curvature (noise_curvature_drift), at both ends of the step
        d1 = J @ C + C @ J.T + 2 * D * I
        C_pred = C + dt * d1
        C_next = C + 0.5 * dt * (d1 + J_next @ C_pred + C_pred @ J_next.T + 2 * D * I)
        g_next = np.zeros(n) if second else noise_curvature_drift(real, q_new, sweep.over(t_next), R, D)
        mf = mf + 0.5 * impulse
        d1 = J @ mf + g
        mf = mf + 0.5 * dt * (d1 + J_next @ (mf + dt * d1) + g_next) + 0.5 * impulse
        d1 = mb @ J.T + b
        mb = mb + 0.5 * dt * (d1 + (mb + dt * d1) @ J_next.T + b_next)
        C = C_next
        d1 = Jc @ Phi
        Phi = Phi + 0.5 * dt * (d1 + Jc_next @ (Phi + dt * d1))
        if t > sweep.t_cross:
            grown += 0.5 * dt * (max(kappa, 0.0) + max(kappa_next, 0.0))
        if rate_at_crossing is None and t_next >= t_hold and kappa < 0.0 <= kappa_next:
            rate_at_crossing = (kappa_next - kappa) / dt
        q_ref, J, Jc, kappa, b, g, t = q_new, J_next, Jc_next, kappa_next, b_next, g_next, t_next
        path["t"].append(t); path["q"].append(q_ref.copy()); path["branch"].append(q_branch.copy())
        path["Phi"].append(Phi.copy()); path["grown"].append(grown if t > sweep.t_cross else 0.0); path["cov"].append(L.T @ C @ L)
        path["forced"].append(L.T @ mf); path["biased"].append(mb @ L); path["d"].append(L.T @ real.carrier.diff(q_branch, q_ref))
        if second:
            full["J"].append(J); full["C"].append(C.copy()); full["m"].append(mf[None] + mb)
        if t > sweep.t_cross and grown >= GROWTH_STOP:
            t_star, ended_by = t, "growth"
            break
    path.update(t_star=t if t_star is None else t_star, ended_by=ended_by, grown_end=grown, lag_at_crossing=lag_at_crossing, rate_at_crossing=rate_at_crossing)
    if second and len(path["t"]) > 1:
        so = second_order_selection(real, sweep, np.asarray(path["t"], float), np.asarray(path["q"], float), np.array(full["J"]),
                                    np.array(full["C"]), np.array(full["m"]), L[:, 0], float(np.asarray(path["d"][-1], float)[0]), D)
        if np.isfinite(so["sigma"]) and so["sigma"] > 0 and np.all(np.isfinite(so["Delta"])):
            # the terms of the next order are added to the shift where they are finite
            no = next_order_selection(real, sweep, np.asarray(path["t"], float), np.asarray(path["q"], float), np.array(full["J"]),
                                      np.array(full["C"]), np.array(full["m"]), L[:, 0], float(np.asarray(path["d"][-1], float)[0]), D)
            d2 = [r["delta2"] for r in no["rows"] if r["bias"] != "none"]
            no["Delta_second_order"] = list(so["Delta"])
            etas = [r["eta"] for r in no["rows"] if r["bias"] != "none"]
            # a spread is a variance: a negative one says that the conditional moments were lost in the subtraction
            no["applied"] = bool(np.all(np.isfinite(d2)) and np.all(np.isfinite(etas)) and min(etas) > -1e-9)
            so["eta"] = max(etas)
            whole = selection_choice(no, so) if no["applied"] else None
            cs = no.get("consistent") or {}
            if no["applied"] and cs.get("applied"):
                # formula (9): the expansion with the exact remainders of the push and of the outside fluctuation
                so["Delta"] = [float(zj) - float(mj) / float(so["sigma"]) for zj, mj in zip(cs["z"], so["mu"])]
                so["selection"] = "consistent expansion"
            elif whole is not None:
                so["Delta"] = whole
                so["selection"] = "push kept whole"
            elif no["applied"]:
                so["Delta"] = [a + b for a, b in zip(so["Delta"], d2)]
                so["selection"] = "expansion to the next order"
            so["next_order"] = no
            path["biased"][-1] = np.asarray(path["biased"][-1], float) + so["sigma"] * np.asarray(so["Delta"])[:, None]
        else:
            so["not_applied"] = True
        path["second_order"] = so
    return path


def linear_stage_law(real: Realization, sweep: Sweep, q0: np.ndarray, R: np.ndarray, L: np.ndarray,
                     targets: Sequence[np.ndarray], strengths: Sequence[float], D: float, stable: List[np.ndarray],
                     n_samples: int, rng, dt: Optional[float] = None, crossing: Optional[Tuple[np.ndarray, np.ndarray]] = None
                     ) -> List[Dict]:
    """For each bias (target, strength): the Gaussian of the linear stage and the outcome map.

    The reference and the moments that do not depend on the bias are those of reference_path. Their distribution in the
    critical space gives the statistics of the decision (in one direction, the ratio of mean to spread; in k directions,
    also the angles). The samples are carried back to the mapping time (GROWTH_MAP e-folds after the crossing) by the
    noise-free linear propagator of the critical space, so that each has there the size and the direction the linear stage
    gives it; the forcing of the sweep after the mapping time is taken out of the sample, since the drift applies it again
    on the way forward. From there the deterministic flow of the full drift to the end of the sweep assigns each to a
    stable state: the linear part of that flow retraces the propagator, the nonlinear part stops the growth, and with it
    the turning of the direction toward the fastest mode, at each sample's own saturation. (An isotropic rescaling of the
    samples to a small size in place of the propagator counted the differential growth of the modes twice and
    lengthened the nonlinear stage; it misread every write through a weakly split degeneracy, on the rf-SQUID triangle
    and on populations of pitchforks, while leaving the one-direction laws unchanged, where only the sign counts.)
    Two regimes at the mapping time, told apart by the pulled-back spread against the written amplitude there (the
    distance from the unwritten branch to the nearest state that is stable at that control value): linear, where the
    spread is below SATURATION_FRACTION of that amplitude and the flow is the map; saturated, where it is not, the
    deviation has reached the written states by then, and each sample goes to the written state nearest in direction
    (the sector law at the mapping time, in one direction the sign at the end of the linear stage, which holds all of
    the forcing; a flow from samples of that size would start them
    where no trajectory is). Written states that lie in the same direction from the unwritten one are not told apart by
    the direction of a sample, and have no sector law (SAME_DIRECTION; on the rf-SQUID phase qubit, past a fold with a
    slow second direction, the sector law gave the states on one side probabilities they do not have, a deviation of 1.0
    from the full dynamics, where the flow gives none). In one direction the sign of a sample is read against
    the unwritten branch, at the end of the linear stage (the sample's deviation plus the lag of the reference behind
    the branch), and a positive sign goes to the written state of largest critical coordinate, a negative one to that of
    smallest. On the magnon-Kerr element the sweep through the unfolded cusp moves the branch by more than the distance
    to the written states (1.7 against 1.1 and 1.4), and both states lie on one side of the state at the write point;
    sectors read in direction from the write point gave every sample to one state (a response of 0, where the full
    dynamics give 1.26). Read against the branch, the sign separates them. In two or more
    directions the directions are taken from the write point (from the branch at the mapping time, the sector law
    replaced the flow on the optomechanical element, whose deviation is dominated by its two slow directions, and
    differed from the full dynamics by 0.79 where the flow differs by 0.14). Under the noise rule of law_at every
    pitchfork is in the saturated regime. Found on populations of pitchforks: at a coupling of a third of the
    passage scale the sector law at the mapping time holds to a few percent with two, three and four units, where
    the sector law at the end of the linear stage and the flow from a rescaled start fail by a tenth and a quarter.
    Where the spread reaches LINEAR_FRACTION of the distance to the nearest written state before the crossing, the
    noise is too strong for the deviation to stay linear through the crossing (recorded as
    linear_size_before_crossing); the certificate then decides whether the law still holds."""
    # the reference and the maps are integrated by Runge-Kutta (rate_dt), the moments by Heun's rule, which needs a bound
    # at a weakly damped focus (heun_dt) far milder than the one safe_dt takes for Euler
    dt = dt or min(0.5 * an.rate_dt(real), an.heun_dt(real))
    ell = min(float(np.linalg.norm(s - q0)) for s in stable) if stable else an.base_length(real)
    k = R.shape[1]
    coords_arr = np.array([L.T @ real.carrier.diff(q0, s_) for s_ in stable]) if len(stable) >= 2 else None
    amplitude_at: Dict[float, float] = {}
    results = []
    path = reference_path(real, sweep, q0, R, L, crossing if crossing is not None else (R, L), targets, strengths, dt, D)
    hist_t, hist_q, hist_b, hist_d, hist_g, hist_Phi = path["t"], path["q"], path["branch"], path["d"], path["grown"], path["Phi"]
    hist_Cc, hist_mf, hist_mb = path["cov"], path["forced"], path["biased"]
    t_star, ended_by = path["t_star"], path["ended_by"]
    Cc = 0.5 * (hist_Cc[-1] + hist_Cc[-1].T)
    w, V = np.linalg.eigh(Cc)
    i_map = next((i for i, g in enumerate(hist_g) if g >= GROWTH_MAP), len(hist_t) - 1)
    t_map = hist_t[i_map]
    P = hist_Phi[i_map] @ np.linalg.inv(hist_Phi[-1])
    C_map = 0.5 * (P @ Cc @ P.T + (P @ Cc @ P.T).T)
    size = LINEAR_FRACTION * ell
    spread_of = [3 * sqrt(max(float(np.max(np.linalg.eigvalsh(0.5 * (c_ + c_.T)))), 0.0)) for c_ in hist_Cc]
    for j, (target, h) in enumerate(zip(targets, strengths)):
        spreads = [sp + float(np.linalg.norm(mb[j] + mf_ + d_)) for sp, mb, mf_, d_ in zip(spread_of[1:], hist_mb[1:], hist_mf[1:], hist_d[1:])]
        mb = hist_mb[-1][j]
        mf_end, mf_map = hist_mf[-1], hist_mf[i_map]
        mc = mb + mf_end
        z = mc[None] + rng.standard_normal((n_samples, mc.size)) @ (V * np.sqrt(np.clip(w, 0, None))).T
        reach = next((hist_t[i + 1] for i, sp in enumerate(spreads) if sp >= size), t_star)
        # the decision statistics are those at t_star (they contain the bias and the noise of the whole linear stage);
        # they are carried back to the mapping time (GROWTH_MAP e-folds after the crossing) by the propagator of the
        # critical space and placed there, each sample at the size and in the direction the linear stage gives it,
        # and carried forward by the drift alone: the map decides to which state each sample leads under the full
        # nonlinear drift, which stops the turning of its direction at its own saturation
        z_map = (z - mf_end[None]) @ P.T + mf_map[None]
        spread_map = 3 * sqrt(max(float(np.max(np.linalg.eigvalsh(C_map))), 0.0)) + float(np.linalg.norm(P @ mb + mf_map + hist_d[i_map]))
        # the written amplitude at the mapping time: the distance from the unwritten branch to the nearest state
        # stable at that value of the control (the states grow along the sweep; none may exist yet). The zeros are
        # not merged: at the mapping time the written states can lie closer to the branch than the merge tolerance
        key = round(t_map, 9)
        if key not in amplitude_at:
            st_map = stable_zeros(real, rng, sweep.over(t_map), seeds=swept_seeds(real, sweep, q0, R, t_map))
            amplitude_at[key] = min((float(np.linalg.norm(real.carrier.diff(hist_b[i_map], s_))) for s_ in st_map),
                                    default=float("nan"))
        ell_map = amplitude_at[key]
        # the sectors are read from the branch: a slow mode's lag belongs to the sample's direction there. In one
        # direction the sign does not turn, and at the end of the linear stage it holds all of the forcing
        sector = None
        if coords_arr is not None:
            if k == 1:
                sector = np.where(z[:, 0] + hist_d[-1][0] > 0, int(np.argmax(coords_arr[:, 0])), int(np.argmin(coords_arr[:, 0])))
            else:
                sector = _sector_labels(z_map + hist_d[i_map], coords_arr)
        if sector is not None and np.isfinite(ell_map) and spread_map >= (SATURATION_FRACTION if k >= 2 else SATURATION_FRACTION_ONE) * ell_map:
            # saturated: the deviation has reached the written amplitude by the mapping time; the choice is made
            # there, and each sample goes to the written state nearest in direction
            q = np.array([stable[j] for j in sector])
            regime = "saturated at the mapping time"
        else:
            # in one direction the samples start at a small size that keeps their sign: the size the distribution had
            # at the mapping time, capped at LINEAR_FRACTION of the distance to the nearest written state
            spread_i = spreads[i_map - 1] if i_map >= 1 else spreads[0]
            start = z_map if k >= 2 else min(1.0, size / max(spread_i, 1e-300)) * z_map
            q = hist_q[i_map][None] + start @ R.T
            def fmap(q, t):
                return real.F(q, **sweep.over(t))
            tt = t_map
            while tt < sweep.T - 1e-12:
                h_step = min(dt, sweep.T - tt)
                q = real.carrier.wrap(_rk4_step(fmap, q, tt, h_step))
                tt += h_step
            regime = "linear at the mapping time"
        # the unwritten branch at the end of the sweep, from which unsettled_fraction measures the final states
        q_end, ok_end = an.newton(real, hist_q[-1], sweep.over(sweep.T))
        q_end = np.asarray(q_end, float)
        reference_end = q_end if ok_end and np.all(np.isfinite(q_end)) else hist_q[-1]
        results.append({"reference_end": reference_end, "t_star": t_star, "t_cross": sweep.t_cross, "t_map": t_map, "ended_by": ended_by,
                        "growth": path["grown_end"], "linear_size_before_crossing": bool(reach < sweep.t_cross),
                        "spread_at_map": spread_map, "written_amplitude_at_map": ell_map, "regime": regime,
                        "sector_law": _probs(sector, len(stable)) if sector is not None else None,
                        "lag_at_crossing": path["lag_at_crossing"], "rate_at_crossing": path["rate_at_crossing"],
                        "mean_critical": (mc + hist_d[-1]).tolist(), "cov_critical": Cc.tolist(), "final": q,
                        "second_order": path.get("second_order")})
    return results


def _sector_labels(z: np.ndarray, coords: np.ndarray) -> Optional[np.ndarray]:
    """The written state nearest in direction to each sample of the critical space, among the states at more than
    half the largest distance from the unwritten one (the others are not sectors). None where fewer than two remain, or
    where two of them lie in the same direction, which then does not tell them apart."""
    rad = np.linalg.norm(coords, axis=1)
    big = rad > 0.5 * rad.max()
    if big.sum() < 2:
        return None
    units = coords[big] / rad[big][:, None]
    if np.max(units @ units.T - 2 * np.eye(len(units))) > SAME_DIRECTION:
        return None
    idx = np.flatnonzero(big)
    zn = z / np.maximum(np.linalg.norm(z, axis=1, keepdims=True), 1e-300)
    return idx[np.argmax(zn @ units.T, axis=1)]


def reduced_law(real: Realization, sweep: Sweep, q0: np.ndarray, targets, strengths, D: float,
                stable: List[np.ndarray], n_traj: int, rng, n_grid: int = 49,
                crossing: Optional[Tuple[np.ndarray, np.ndarray]] = None) -> List[List[float]]:
    """The one-coordinate law along the moving branch, for a write point whose completion keeps a second parameter.

    The unwritten branch q*(t) is followed through the crossing; at n_grid times the drift along the slow direction is
    taken on the slow manifold to all orders (analysis._slow_manifold_drift: the relaxing directions are eliminated at
    each amplitude s, out to beyond the written states), and the projections of the lag beta = -w.dq*/dt, of the bias and
    of the noise D_s = D w.w and of the drift b_D = w.fast_noise_drift that the noise of the relaxing directions gives the
    slow coordinate give
        ds/dt = f(s, t) + beta(t) + b_D(t) + h_s(t) + sqrt(2 D_s(t)) xi,
    which is solved from s = 0. The final s is assigned to the stable state whose coordinate along w is nearest. The
    lag of the state behind the moving branch, which a linear stage overestimates near the crossing, is limited here by
    the nonlinear drift. A cubic truncation of f misses the terms beyond the cubic about the moving branch, and on a steep
    feedback these move the offset of the write by several per cent. Where the slow
    manifold cannot be solved at a time of the grid (a transverse drift that does not vanish), the window fit of
    analysis.normal_form, s' = a1 s + a2 s^2 + a3 s^3, stands in at that time, and beyond the amplitudes tabulated the
    cubic continues the tabulated drift. The reduction holds only where the eliminated directions relax fast against the
    drift along the manifold (reduction_validity); where they do not, no law is integrated, and (None, validity) is
    returned. Otherwise the probabilities of the stable states for each bias are returned with the validity.

    Measured with the cubic fit in place of the slow-manifold drift (main, 7d287e4): without b_D the offset of the
    write at the cusp of a driven Kerr resonator was 0.97
    to 1.01 where the full dynamics give 0.77 to 0.78 (Josephson bifurcation amplifier; 0.92 to 0.94 against 0.75 to
    0.79 for the driven transmon); with the noise of the fast direction removed, the full dynamics give 0.95 to 0.98,
    the law without b_D, and with b_D the law gives 0.78 and 0.84 (transmon 0.75 and 0.74).

    The reduction needs the slow rate to be separated from the others. On the phonon laser of a trapped ion it starts
    where a spiral becomes a node (rates -0.42 and -0.21, |w| = 6.4; the series gives a3 = 520 there), only about one
    e-fold of the slow rate before the crossing: at frozen control the full dynamics give the slow coordinate a mean of
    +0.34, the total curvature drift 1/2 w.F''[C]/|a1| predicts 0.30, and the one-coordinate model gives +0.04 without
    b_D, -0.47 with it and -0.29 with the series coefficients. The one-coordinate reduction holds there in no form; its
    law, an equilibrium write that is not certified with or without b_D, writes one state (deviation 0.92)."""
    ts_all = np.linspace(0.0, sweep.T, n_grid)
    qs, coef, fast, real_from = [], [], [], None
    q, q_prev = q0.copy(), None
    if crossing is None:
        crossing = (np.zeros((q0.size, 0)), np.zeros((q0.size, 0)))
    for i, t in enumerate(ts_all):
        # the grid is coarse, and the branch moves between its points by more than the bound meant for the reference's
        # step: only the guard against a step onto a written branch applies here
        qn, ok = branch_step(real, q, q_prev, sweep.over(t), crossing, max_step=np.inf)
        q, q_prev = (qn, q) if ok else (q, None)
        nf = an.normal_form(real, q, sweep.param, sweep.value(t))
        if nf.get("hopf") or "mode" not in nf:
            # far from the crossing the slowest relaxation can be a complex pair (a spiral): the one-coordinate
            # reduction exists only from the point where the slow direction becomes a real line
            if real_from is not None and t > sweep.t_cross:
                raise ValueError("the slow direction along the sweep is not a real line after the crossing")
            qs, coef, fast, real_from = [], [], [], None
            continue
        if real_from is None:
            real_from = i
        qs.append(q.copy())
        fast.append(fast_noise_drift(real, q, sweep.over(t), np.asarray(nf["mode"]), np.asarray(nf["left_mode"]), D))
        fit = nf["fit"]
        coef.append((fit["a1"], fit["a2"], fit["a3"], np.asarray(nf["mode"]), np.asarray(nf["left_mode"])))
    if real_from is None or ts_all[real_from] > sweep.t_cross:
        raise ValueError("no real slow direction before the crossing")
    ts = ts_all[real_from:]
    qs = np.array(qs)
    dq = np.gradient(qs, ts, axis=0)
    a1 = np.array([c[0] for c in coef]); a2 = np.array([c[1] for c in coef]); a3 = np.array([c[2] for c in coef])
    W = np.array([c[4] for c in coef])
    # keep the orientation of the slow direction continuous along the sweep
    V = np.array([c[3] for c in coef])
    for i in range(1, len(ts)):
        if V[i] @ V[i - 1] < 0:
            V[i] = -V[i]; W[i] = -W[i]; a2[i] = -a2[i]
    beta = -np.einsum("ij,ij->i", W, dq) + np.einsum("ij,ij->i", W, np.array(fast))
    Ds = D * np.einsum("ij,ij->i", W, W)
    s_states = [float(W[-1] @ real.carrier.diff(qs[-1], st)) for st in stable]
    # the drift on the slow manifold at every time of the grid, out to beyond the written states
    span = REDUCED_REACH * max(max(abs(v) for v in s_states), 1e-9)
    s_grid = np.linspace(-span, span, REDUCED_POINTS)
    table = np.empty((len(ts), s_grid.size))
    points = []
    for i in range(len(ts)):
        f, transverse, X = an._slow_manifold_drift(real, qs[i], V[i], W[i], s_grid, sweep.over(float(ts[i])), points=True)
        points.append(X)
        if np.all(np.isfinite(f)) and transverse < REDUCED_TRANSVERSE:
            table[i] = f - np.interp(0.0, s_grid, f)          # the branch is a state: no drift at s = 0
        else:
            table[i] = a1[i] * s_grid + a2[i] * s_grid ** 2 + a3[i] * s_grid ** 3
    validity = reduction_validity(real, sweep, ts, V, s_grid, table, points)
    if not validity["slow"]:
        return None, validity

    def drift(x, t):
        j = int(np.clip(np.searchsorted(ts, t) - 1, 0, len(ts) - 2))
        u = float(np.clip((t - ts[j]) / max(ts[j + 1] - ts[j], 1e-300), 0.0, 1.0))
        row = (1 - u) * table[j] + u * table[j + 1]
        y = np.interp(x, s_grid, row)
        c1, c2, c3 = ((1 - u) * c[j] + u * c[j + 1] for c in (a1, a2, a3))
        cubic = lambda z: c1 * z + c2 * z * z + c3 * z ** 3    # noqa: E731
        edge = np.clip(x, -span, span)
        return y + np.where(np.abs(x) > span, cubic(x) - cubic(edge), 0.0)

    # Euler-Maruyama on the one coordinate of the reduced law: a real rate has no focus, so the step is that of the
    # fastest rate of the full drift (rate_dt), without the focus bound of safe_dt
    dt = 0.25 * an.rate_dt(real)
    out = []
    for target, h in zip(targets, strengths):
        hs = np.array([float(W[i] @ real.write_force(qs[i], target, h)) for i in range(len(ts))])
        # start where the reduction begins, from the stationary distribution of the relaxing coordinate there
        lam0 = min(float(a1[0]), -1e-9)
        x = (hs[0] + beta[0]) / (-lam0) + np.sqrt(Ds[0] / (-lam0)) * rng.standard_normal(n_traj)
        t = float(ts[0])
        while t < sweep.T - 1e-12:
            st = min(dt, sweep.T - t)
            b, hh, d = (np.interp(t, ts, y) for y in (beta, hs, Ds))
            x = x + st * (drift(x, t) + b + hh) + np.sqrt(2 * d * st) * rng.standard_normal(n_traj)
            x = np.clip(x, -1e3, 1e3)
            t += st
        lab = np.argmin(np.abs(x[:, None] - np.array(s_states)[None, :]), axis=1)
        out.append([float(np.mean(lab == j)) for j in range(len(stable))])
    return out, validity


def reduction_validity(real: Realization, sweep: Sweep, ts: np.ndarray, V: np.ndarray, s_grid: np.ndarray,
                       table: np.ndarray, points: List[np.ndarray]) -> Dict[str, object]:
    """Whether the one-coordinate reduction holds over the amplitudes that the write crosses.

    Eliminating the relaxing directions assumes that they relax fast against the motion along the slow manifold. That
    motion has the local rate |df/ds|. The eliminated directions relax at the rates of the eigenvalues of the Jacobian at
    the same state on the manifold, other than the one that continues the slow direction, the eigenvalue nearest df/ds;
    the slowest of them is compared. The Jacobian of a light mass or of a fast intermediate is far from normal, and its compression onto
    the directions orthogonal to the slow one is not a relaxation rate: for m x'' + x' = F(x) it turns positive where the
    spring is stiff, although the velocity relaxes at 1/m everywhere. Where the eigenvalue that continues the slow
    direction is one of a complex pair, the slow coordinate exchanges with an eliminated one as both decay, and the
    decay of the pair, -Re mu, is compared: on a phase particle with inertia it is gamma / 2 at the written states,
    far below the drift there, while on a light mass it is 1 / (2 m), far above it.

    Before the crossing the state stays near the branch, and the comparison is made at s = 0; from the crossing on it is
    made at every amplitude from the branch out to the first stable zero of the drift on each side, the written state of
    that time, or to the end of the table. The reduction holds where the largest ratio of the two rates stays below
    REDUCED_SLOW; an eliminated direction that does not relax breaks it at once."""
    n = points[0].shape[1]
    if n == 1:
        return {"slow": True, "ratio": 0.0, "limit": REDUCED_SLOW, "where": None}
    mid = int(np.argmin(np.abs(s_grid)))
    worst = (0.0, None)
    for i, t in enumerate(ts):
        f = table[i]
        df = np.gradient(f, s_grid)
        if t < sweep.t_cross:
            idx = [mid]
        else:
            idx = []
            for step in (1, -1):
                j = mid
                while 0 <= j < len(s_grid):
                    idx.append(j)
                    if j != mid and step * f[j] <= 0 and df[j] < 0:
                        break
                    j += step
        over = sweep.over(float(t))
        for j in sorted(set(idx)):
            mu = np.linalg.eigvals(an.jacobian(real, points[i][j], over))
            # the eigenvalue that continues the slow direction is the one nearest the drift's own rate on the manifold
            # (the eigenvectors of a light mass are nearly parallel, and the direction does not tell them apart); where
            # it is one of a complex pair, its partner stays among the others, and the decay of the pair, -Re mu, is
            # what the drift is compared with
            others = np.delete(mu, int(np.argmin(np.abs(mu - df[j]))))
            relax = float(np.min(-others.real))
            ratio = np.inf if relax <= 0 else float(abs(df[j]) / relax)
            kind = "an eliminated direction does not relax" if relax <= 0 else "rate ratio"
            if ratio > worst[0]:
                worst = (ratio, {"t": float(t), "s": float(s_grid[j]), "drift_rate": float(abs(df[j])),
                                 "eliminated_relaxation": relax, "kind": kind})
    return {"slow": bool(worst[0] < REDUCED_SLOW), "ratio": float(worst[0]), "limit": REDUCED_SLOW, "where": worst[1]}


def fast_noise_drift(real: Realization, q: np.ndarray, over: Dict, v: np.ndarray, w: np.ndarray, D: float) -> np.ndarray:
    """The drift that the noise outside the slow direction gives the state at a point q of the branch, 1/2 F''[C]:
    C is the stationary covariance of the linear drift under the noise 2D, from the modes of the Jacobian (right
    vectors r_i, left vectors l_i, eigenvalues lambda_i),
        C = sum_(i,j) r_i r_j^H 2D (l_i . l_j^*) / -(lambda_i + lambda_j^*),
    without the pair of the slow mode with itself (the variance of the slow coordinate, which the reduction carries
    with its own a2 s^2 term). It holds the covariance of the relaxing directions and their correlation with the slow
    coordinate, which share the same noise: with x slow and y = (m/k) x + z fast, a curvature c y^2 gives the slow
    coordinate c <z^2> + 2 c (m/k) <x z>, and where the slow and a fast rate come close (a spiral turning into a node)
    the two parts nearly cancel. A reduction that keeps only the noise along w leaves this drift out, although it is
    of the order of the terms it keeps. A pair whose rates do not sum to a decay contributes nothing; zero in one
    dimension or without noise."""
    q = np.asarray(q, float)
    n = q.size
    if n == 1 or D <= 0:
        return np.zeros(n)
    J = an.jacobian(real, q, over)
    ev, VR = np.linalg.eig(J)
    VL = np.linalg.inv(VR)
    s = int(np.argmax(np.abs(VR.conj().T @ v) / np.linalg.norm(VR, axis=0)))
    C = np.zeros((n, n), complex)
    for i in range(n):
        for j in range(n):
            den = -(ev[i] + np.conj(ev[j]))
            if (i == s and j == s) or den.real <= 0:
                continue
            C += np.outer(VR[:, i], VR[:, j].conj()) * 2.0 * D * (VL[i] @ VL[j].conj()) / den
    lam, U = np.linalg.eigh(0.5 * (C.real + C.real.T))
    f0 = np.asarray(real.F(q, **over), float)
    eps = 1e-3 * an.base_length(real)
    out = np.zeros(n)
    for l_, u in zip(lam, U.T):
        fp = np.asarray(real.F(real.carrier.wrap(q + eps * u), **over), float)
        fm = np.asarray(real.F(real.carrier.wrap(q - eps * u), **over), float)
        out += 0.5 * l_ * (fp + fm - 2.0 * f0) / eps ** 2
    return out


def damping_lost_on_sweep(real: Realization, sweep: Sweep, stable: Sequence[np.ndarray], dt: float, n: int = 9) -> float:
    """The largest fraction of its damping that a stable state loses to Euler-Maruyama's step (analysis.euler_damping_lost),
    over the states in `stable`, each followed back from the end of the sweep to the crossing at n values of the control
    as long as it exists and is stable. safe_dt bounds the step at random states of the carrier, and the states that the
    write reaches need not be near any of them."""
    lost = 0.0
    for state in stable:
        q = np.asarray(state, float)
        for t in np.linspace(sweep.T, sweep.t_cross, n):
            over = sweep.over(float(t))
            q1, ok = an.newton(real, q, over)
            if not ok or not np.all(np.isfinite(q1)) or an.n_unstable(an.kappa_spectrum(real, q1, over)):
                break
            q = np.asarray(q1, float)
            lost = max(lost, an.euler_damping_lost(real, q, over, dt))
    return lost


def full_dynamics(real: Realization, sweep: Sweep, q0: np.ndarray, targets, strengths, D: float, n_traj: int,
                  rng, stable: Sequence[np.ndarray] = ()) -> Tuple[List[np.ndarray], Dict[str, object]]:
    """Full stochastic dynamics over the sweep for every bias: the final states, and how they were integrated.

    The scheme is Euler-Maruyama at the step safe_dt. Where more than analysis.DIVERGED_LIMIT of the trajectories of one
    bias diverge (strong noise against a stiff drift, as a Kerr frequency shift at large amplitude), all biases are run
    again by Heun's scheme, and each at a step whose half gives the same probabilities of the states in `stable`
    (analysis.halved_until_stable). Trajectories that still diverge are returned as non-finite.

    Heun's scheme is also taken where Euler-Maruyama's step would remove more than analysis.DAMPING_LIMIT of the damping
    of a state in `stable` (damping_lost_on_sweep). There the trajectories stay finite, but they fluctuate more than the
    model lets them, or circle around a state that the scheme makes unstable."""
    dt0 = an.safe_dt(real)
    weakened = damping_lost_on_sweep(real, sweep, stable, dt0)

    def run(target, h, scheme, dt):
        q = np.repeat(q0[None], n_traj, axis=0)
        return an.integrate(real, q, sweep.T, D, rng, over={}, write=(target, h),
                            control_path=lambda s: sweep.value(s), dt=dt, scheme=scheme)[0]

    out = []
    for target, h in zip(targets, strengths):
        if weakened > an.DAMPING_LIMIT:
            break
        with np.errstate(all="ignore"):
            q = run(target, h, "euler", dt0)
        if an.diverged(q) > an.DIVERGED_LIMIT:
            break
        out.append(q)
    else:
        return out, {"scheme": "euler", "dt": float(dt0), "diverged": max(map(an.diverged, out), default=0.0)}
    out, rows, dt = [], [], dt0
    for target, h in zip(targets, strengths):
        q, info = an.halved_until_stable(
            lambda step: run(target, h, "heun", step),
            lambda x: _probs(assign(real, x, stable), len(stable)) if len(stable) else [1.0], dt,
            dt0 / 2 ** an.STEP_HALVINGS)
        dt = 2 * info["dt"]   # the next bias starts at the coarser of the two steps that agreed
        out.append(q)
        rows.append(info)
    return out, {"scheme": "heun", "dt": min(r["dt"] for r in rows), "diverged": max(r["diverged"] for r in rows),
                 "change_under_halving": max(r["change_under_halving"] for r in rows),
                 "steps_agree": all(r["steps_agree"] for r in rows), "because": "damping" if weakened > an.DAMPING_LIMIT else "divergence",
                 "euler_damping_lost": weakened, "by_row": rows}


def certificate(real: Realization, sweep: Sweep, q0: np.ndarray, targets, strengths, D: float, n_traj: int,
                rng) -> List[np.ndarray]:
    """The final states of full_dynamics."""
    return full_dynamics(real, sweep, q0, targets, strengths, D, n_traj, rng)[0]


def assign(real: Realization, finals: np.ndarray, stable: List[np.ndarray]) -> np.ndarray:
    """Index of the nearest stable state; -1 for a final state that is not finite (a diverged trajectory)."""
    S = np.array(stable)
    ok = np.all(np.isfinite(finals), axis=1)
    lab = np.full(finals.shape[0], -1, dtype=int)
    if np.any(ok):
        d = np.linalg.norm(real.carrier.diff(finals[ok][:, None, :], S[None, :, :]), axis=-1)
        lab[ok] = np.argmin(d, axis=1)
    return lab


def _probs(labels: np.ndarray, m: int) -> List[float]:
    """Probabilities of the stable states among the trajectories that stay finite."""
    ok = labels >= 0
    n = max(int(np.sum(ok)), 1)
    return [float(np.sum(labels[ok] == j)) / n for j in range(m)]


def hold_check(real: Realization, sweep: "Sweep", finals: List[np.ndarray], targets, strengths, D: float, rng,
               stable: List[np.ndarray], hold: float, how: Optional[Dict[str, object]] = None) -> Dict[str, object]:
    """Continue the certificate's final states at the end value of the control, with the same noise and bias, for
    `hold` time units. The fraction of trajectories that change state says whether the written states retain the choice
    made during the sweep (a write, and the deviation from the law belongs to the nonlinear stage) or exchange it with
    the noise (an equilibrium write: the full dynamics gives the steady-state selection under the bias, as the few-photon
    oscillator does on the open quantum carrier). `how` is the scheme and the step of full_dynamics. A hold at
    Euler-Maruyama's scheme in which trajectories diverge is repeated by Heun's, as the sweep is; `diverged` is the
    largest fraction that is lost during the hold."""
    over = sweep.over(sweep.T)
    dt0 = an.safe_dt(real)
    how = how or {"scheme": "euler", "dt": dt0}
    switched, after, lost = [], [], []
    for qf, target, h in zip(finals, targets, strengths):
        ok = np.all(np.isfinite(qf), axis=1)
        if not np.any(ok):
            switched.append(0.0)
            after.append([float("nan")] * len(stable))
            lost.append(1.0)
            continue
        q = qf[ok]
        lab0 = assign(real, q, stable)

        def run(scheme, dt):
            return an.integrate(real, q, hold, D, rng, over=over, write=(target, h), dt=dt, scheme=scheme)[0]

        with np.errstate(all="ignore"):
            q1 = run(how["scheme"], how["dt"])
        if how["scheme"] == "euler" and an.diverged(q1) > an.DIVERGED_LIMIT:
            q1, _ = an.halved_until_stable(lambda step: run("heun", step),
                                           lambda x: _probs(assign(real, x, stable), len(stable)), dt0)
        lost.append(an.diverged(q1))
        lab1 = assign(real, q1, stable)
        fin = (lab1 >= 0) & (lab0 >= 0)
        switched.append(float(np.mean((lab0 != lab1)[fin])) if np.any(fin) else 0.0)
        after.append(_probs(lab1, len(stable)))
    return {"hold_time": float(hold), "switching_fraction": float(np.mean(switched)) if switched else 0.0,
            "switching_by_row": switched, "after_hold": after, "diverged": max(lost, default=0.0)}


SWITCHING_EQUILIBRIUM = 0.1   # fraction of the certificate's trajectories that change state during a hold as long as the sweep
RATE_DEFAULT = 0.02           # the sweep rate of the write check and of the record's dynamical critical dimension
SLOW_FACTOR = 1.0             # a direction with a rate below this times sqrt(rate) takes part in the write (it relaxes less
                              # than once during the passage): the critical space of the law includes it


# ------------------------------------------------------------------------------------------------ one write point
def write_noise(real: Realization, nf: Dict, dfac: float, rate: float, gamma: float) -> Tuple[float, str]:
    """The noise at which the law of a write point is derived, and the rule that sets it; dfac is the noise along a
    critical direction per unit of noise.

    It is set, as in construct.swept_write_check, by Gamma = D_s |a3| / rate (the noise against the growth of the barrier
    behind the choice) where the cubic coefficient is resolved, and is the material's own noise where it is not (a
    vanishing cubic).

    Where several directions become critical together, a3 is the cubic coefficient of largest size over all of them
    (analysis.critical_plane), which does not depend on the basis. At the end of the passage, when the critical rate has
    reached sqrt(rate), the cubic term balances the growth at the squared amplitude sqrt(rate) / |a3|, and the noise has
    given the deviation a variance of order D_s / sqrt(rate); Gamma is the ratio of the two. It does not compare the noise
    with the barriers between neighbouring written states, which a cubic that is the same in every direction does not set.

    A quadratic term a2 does not enter Gamma, so that the same cubic gives the same noise with and without one. It
    balances the growth at the amplitude sqrt(rate) / a2, and quadratic_ratio in the result of law_at,
    q = a2 / (|a3|^(1/2) rate^(1/4)) with the largest a2 over the directions, is the amplitude set by the cubic divided by
    that one. Where q is small the quadratic term plays no part in the passage. Where q is of order one or larger it acts
    before the cubic, the written states appear by a jump, and the noise against the amplitude at which the nonlinearity
    first acts is Gamma q^2."""
    a3 = abs(float(nf.get("a3", 0.0) or 0.0))
    if a3 > 0 and "degenerate cubic" not in nf.get("kind", "") and "line of states" not in nf.get("kind", ""):
        return gamma * rate / (a3 * dfac), f"Gamma = {gamma}"
    return float(real.noise), "material noise"


def law_at(real: Realization, nf: Dict, rng, rate: float = 0.02, noise: Optional[float] = None, floors=(1.0,),
           n_samples: int = 4000, n_traj: int = 2000, certify: bool = True, gamma: float = 0.05,
           reduce_one: bool = False, hold_always: bool = True) -> Dict[str, object]:
    """The write law at one write point of `real` (whose normal form is nf), for biases along the critical space.

    The noise is `noise` if given; otherwise it is the one that write_noise sets."""
    k_static = max(1, int(nf.get("critical_dimension", 1)))
    # the directions that take part in the write: the critical ones and those too slow to relax during the passage
    k = max(k_static, an.dynamical_critical_dimension(nf, rate, SLOW_FACTOR, real))
    R, L = critical_space(real, nf, k)
    sweep = Sweep(real, nf, rate)
    qc = np.asarray(nf["state"], float)
    crossing = critical_space(real, nf, k_static) if k > k_static else (R, L)
    q0, start = start_of_sweep(real, sweep, qc, crossing)
    if not np.all(np.isfinite(q0)):
        return {"status": "the start of the sweep does not relax: the write point lies outside the basin of every state at "
                          "the start, and the unwritten branch does not reach the start as a stable state",
                "write_point": qc.tolist()}
    stable = end_states(real, rng, sweep.over(sweep.T), seeds=swept_seeds(real, sweep, q0, R, sweep.T))
    if len(stable) < 2:
        # the sweep leaves the range in which a choice exists (a cusp sweep that crosses the far fold): it ends at the
        # latest time after the crossing at which two or more states are stable
        for t_end in np.linspace(sweep.T, sweep.t_cross, 25)[1:-1]:
            st = end_states(real, rng, sweep.over(float(t_end)),
                               seeds=swept_seeds(real, sweep, q0, R, float(t_end)))
            if len(st) >= 2:
                sweep.T, stable = float(t_end), st
                break
    if len(stable) < 2:
        return {"status": "no choice at the end of the sweep", "stable_states": [s.tolist() for s in stable]}
    # a marginal direction at every written state (a Goldstone mode of a continuous symmetry, as the phase of a
    # non-degenerate parametric oscillator): the written states form a continuous family, and the write chooses a
    # point on it rather than one of separate states
    marg = []
    for st in stable:
        ev = np.linalg.eigvals(an.jacobian(real, st, sweep.over(sweep.T)))
        marg.append(float(np.min(np.abs(ev.real))) <= 1e-6 * max(float(np.max(np.abs(ev))), 1e-12))
    if all(marg):
        return {"status": "continuous family of written states (a marginal direction at every one): the write sets a "
                          "phase on the family, not a choice between states; its law is that of a phase (Adler)",
                "stable_states": [s.tolist() for s in stable[:8]], "completion_needed": "phase"}
    # a sweep that starts on another stable state never comes to the write point, and nothing crosses there
    arrival = float(np.linalg.norm(real.carrier.diff(qc, branch_at_crossing(real, sweep, q0, crossing))))
    nearest = min(float(np.linalg.norm(real.carrier.diff(qc, s))) for s in stable)
    if arrival > REACH_FRACTION * nearest:
        return {"status": "the sweep does not reach the write point: from its start it stays on another state",
                "start": q0.tolist(), "write_point": qc.tolist(), "distance_at_crossing": arrival,
                "stable_states": [s.tolist() for s in stable]}
    dfac = float(np.mean(np.diag(L.T @ L)))
    a3 = abs(float(nf.get("a3", 0.0) or 0.0))
    D, noise_rule = (float(noise), "given") if noise is not None else write_noise(real, nf, dfac, rate, gamma)
    D_s = D * dfac
    plane = nf.get("critical_plane")
    # at weak noise the fluctuation saturates after the window of the sweep: in two or more directions the choice then
    # falls outside it (in one direction only the sign counts, and the sign is fixed by then)
    extended = None
    tau_s = saturation_time(D_s * a3 / rate) if (a3 > 0 and k >= 2) else None
    if tau_s is not None and sweep.t_cross + (tau_s + SETTLE_MARGIN) / sqrt(rate) > sweep.T:
        t_end = sweep.t_cross + (tau_s + SETTLE_MARGIN) / sqrt(rate)
        st = end_states(real, rng, sweep.over(t_end), seeds=swept_seeds(real, sweep, q0, R, t_end))
        if len(st) >= 2:
            extended = {"from": float(sweep.T), "to": float(t_end), "saturation_time": tau_s}
            sweep.T, stable = t_end, st
    floor = sqrt(D_s) * rate ** 0.25 / pi ** 0.25          # the bias at which the pitchfork write follows it (z = 1)
    far = 1e3 * an.base_length(real)
    targets, strengths, keys = [], [], []
    for c in floors:
        for e in _space_directions(k):
            u = R @ e
            u = u / np.linalg.norm(u)
            tgt = qc + far * u
            per = float(np.linalg.norm(L.T @ real.write_force(q0, tgt, 1.0)))
            targets.append(tgt); strengths.append(c * floor / max(per, 1e-12)); keys.append((c, e))
    def derive(stable):
        lin = linear_stage_law(real, sweep, q0, R, L, targets, strengths, D, stable, n_samples, rng, crossing=crossing)
        if k == 1 and reduce_one:
            try:
                return (lin,) + reduced_law(real, sweep, q0, targets, strengths, D, stable, n_samples, rng,
                                            crossing=critical_space(real, nf, k_static))
            except (ValueError, np.linalg.LinAlgError):
                pass
        return lin, None, None

    lin, reduced, validity = derive(stable)
    sims: List[np.ndarray] = []
    from_trajectories = 0
    if certify:
        sims, how = full_dynamics(real, sweep, q0, targets, strengths, D, n_traj, rng, stable)
        missed = states_of_trajectories(real, sims, stable, sweep.over(sweep.T))
        if missed:
            # the law assigns its samples to the states of the list: it is derived again with the complete one
            stable, from_trajectories = stable + missed, len(missed)
            lin, reduced, validity = derive(stable)
    rows = []
    for (c, e), r in zip(keys, lin):
        rows.append({"bias_floors": c, "direction": e.tolist(),
                     "linear_stage_law": _probs(assign(real, r["final"], stable), len(stable)), "t_star": r["t_star"],
                     "sector_law": r.get("sector_law"), "regime": r["regime"],
                     "t_cross": r["t_cross"], "t_map": r["t_map"], "linear_stage_ended_by": r["ended_by"],
                     "growth": r["growth"], "linear_size_before_crossing": r["linear_size_before_crossing"],
                     "lag_at_crossing": r["lag_at_crossing"], "rate_at_crossing": r["rate_at_crossing"],
                     "spread_at_map": r["spread_at_map"], "written_amplitude_at_map": r["written_amplitude_at_map"],
                     "mean_critical": r["mean_critical"], "cov_critical": r.get("cov_critical")})
    for i, row in enumerate(rows):
        if reduced is not None:
            row["reduced_law"] = reduced[i]
        # the law reported: the reduced one-coordinate law where the completion keeps a second parameter (a sweep
        # that itself favours one state), the linear-stage law with its outcome map otherwise (the flow of the samples
        # from the mapping time, or, where the deviation has reached the written amplitude by then, the sector law there)
        row["law"] = row["reduced_law"] if reduced is not None else row["linear_stage_law"]
    if certify:
        for row, qf in zip(rows, sims):
            lab = assign(real, qf, stable)
            row["certificate"] = _probs(lab, len(stable))
            if row.get("sector_law") is not None:
                n_c = max(len(lab), 1)
                diffs = [abs(a - b) for a, b in zip(row["sector_law"], row["certificate"])]
                errs = [sqrt(max(b * (1 - b), 1e-12) / n_c) for b in row["certificate"]]
                row["sector_deviation"] = float(max(diffs))
                row["sector_deviation_sigma"] = float(max(d / e_ for d, e_ in zip(diffs, errs)))
            row["certificate_diverged"] = float(np.mean(lab < 0))
            err = [sqrt(max(p * (1 - p), 1.0 / n_traj) / n_traj) for p in row["certificate"]]
            row["deviation_sigma"] = float(max(abs(a - b) / e for a, b, e in zip(row["law"], row["certificate"], err)))
            row["deviation"] = float(max(abs(a - b) for a, b in zip(row["law"], row["certificate"])))
        # a run that lost trajectories, or whose probabilities still move with the step, says nothing about the law
        agree = [r["steps_agree"] for r in how["by_row"]] if "by_row" in how else [True] * len(rows)
        for row, ok in zip(rows, agree):
            if row["certificate_diverged"] > an.DIVERGED_LIMIT or not ok:
                row.update(tested=False, deviation=None, deviation_sigma=None)
                if "sector_deviation" in row:
                    row.update(sector_deviation=None, sector_deviation_sigma=None)
    # the states written by +-axis biases, in critical coordinates (for k = 1: which stable state is +mode)
    coords = [(L.T @ real.carrier.diff(qc, s)).tolist() for s in stable]          # diff(a, b) = b - a
    out = {"status": "derived", "law_kind": "reduced (one coordinate along the moving branch)" if reduced is not None
           else "linear stage and outcome map", "critical_dimension": k_static, "dynamical_critical_dimension": k,
           "second_rate": nf.get("second_rate"), "rate": rate, "sweep_end": sweep.T, "noise": D, "start_of_sweep": start,
           "noise_rule": noise_rule,
           "noise_along_critical": D_s,
           "bias_floor": floor, "stable_states": [s.tolist() for s in stable], "stable_critical_coordinates": coords,
           "map_regime": (rows[0]["regime"] if len({r["regime"] for r in rows}) == 1 else "mixed") if rows else None,
           "lag_at_crossing": rows[0]["lag_at_crossing"] if rows else None,
           "rate_at_crossing": rows[0]["rate_at_crossing"] if rows else None,
           "rows": rows}
    if plane is not None:
        if plane["cubic_vanishes"]:
            out["vanishing_cubic"] = ("the cubic term vanishes in every critical direction, so that no noise ratio "
                                      "D_s |a3| / rate is defined" + ("; the noise is that of the material"
                                                                      if noise is None else ""))
        elif a3 > 0:
            out["noise_ratio"] = D_s * a3 / rate
            out["quadratic_ratio"] = float(plane["quadratic"]) / (sqrt(a3) * rate ** 0.25)
    so = lin[0].get("second_order") if lin else None
    if so is not None:
        out["second_order"] = so
        no = so.get("next_order")
        if no is not None and no.get("applied"):
            # the corrections of the offset and of the response, per noise floor of bias, from each pair of opposite biases
            d2 = {key: r["delta2"] for key, r in zip([(c, float(e[0])) for c, e in keys], no["rows"])}
            pairs = [{"bias_floors": c, "R_f": 0.5 * (d2[(c, 1.0)] + d2[(c, -1.0)]), "R_b": 0.5 * (d2[(c, 1.0)] - d2[(c, -1.0)]) / c}
                     for c in sorted({c for c, _ in d2}) if (c, 1.0) in d2 and (c, -1.0) in d2]
            if pairs:
                rho = max(max(abs(p["R_f"]), abs(p["R_b"])) for p in pairs)
                out["next_order"] = {"corrections": pairs, "size": rho, "limit": NEXT_ORDER_LIMIT}
                out["selection"] = so.get("selection")
                pk = no.get("push_kept_whole") or {}
                out["push_kept_whole"] = {k: pk.get(k) for k in ("in_regime", "size_expanded", "weight_wrong_sign")}
                cs = no.get("consistent") or {}
                if so.get("selection") == "consistent expansion":
                    floors_ = [c for c in sorted({c for c, _ in d2}) if (c, 1.0) in d2 and (c, -1.0) in d2]
                    reg = consistent_regime(cs, floors_) if len(floors_) == len(cs.get("pairs", [])) else []
                    out["consistent"] = {"per_floor": reg, "seeds": cs.get("seeds"), "samples": cs.get("samples"),
                                         "limit": CONSISTENT_LIMIT}
                    outside = [r["bias_floors"] for r in reg if not r["in_regime"]]
                    if reduced is None and (outside or not reg):
                        out["next_order_not_small"] = (
                            "the terms that the selection expands (third order, slope of the push and of the spread from "
                            f"the mean part of the slope) correct the statistic by {CONSISTENT_LIMIT:g} or more, or the rate "
                            "factor of the outside fluctuation is not positive for a fraction of the samples, at "
                            + (", ".join(f"{x:g}" for x in outside) + " noise floor(s) of bias" if outside else "every bias")
                            + ": the law is not claimed there")
                elif reduced is None and not rho < NEXT_ORDER_LIMIT and so.get("selection") != "push kept whole":
                    out["next_order_not_small"] = (
                        f"the terms of the next order change the statistic of the write by {rho:.3g} per noise floor (at or "
                        f"above {NEXT_ORDER_LIMIT:g}): the expansion in the deviation from the path of the sweep does not hold "
                        "at this write point, where the terms overshoot on the case held out, and the law is not claimed")
    if extended is not None:
        out["sweep_extended_for_saturation"] = extended
    if from_trajectories:
        out["states_found_from_trajectories"] = from_trajectories
    if validity is not None:
        out["reduction_validity"] = validity
        if not validity["slow"]:
            w_ = validity["where"] or {}
            out["reduction_not_slow"] = (
                (f"{w_.get('kind')} at s = {w_.get('s', float('nan')):.3g}: " if w_.get("kind") != "rate ratio" else "") +
                f"the drift along the slow manifold varies at the rate {w_.get('drift_rate', float('nan')):.3g} at s = "
                f"{w_.get('s', float('nan')):.3g}, against the relaxation {w_.get('eliminated_relaxation', float('nan')):.3g} of the "
                f"eliminated directions there (ratio {validity['ratio']:.3g}, at or above {REDUCED_SLOW:g}): the one-coordinate "
                "reduction does not hold over the amplitudes the write crosses, and the law is the linear stage with the "
                "outcome map")
    parts = unsettled_parts(real, lin, sims, stable)
    unsettled = max(parts.values())
    if k > k_static:
        out["slow_modes"] = (f"{k - k_static} direction(s) with a rate below {SLOW_FACTOR:g} sqrt(rate) = "
                             f"{SLOW_FACTOR * sqrt(rate):.3g} at the write point relax less than once during the passage: "
                             f"the write takes place in {k} directions, and the law is the {k}-dimensional linear stage "
                             f"with the outcome map")
    k_all = max(k_static, an.dynamical_critical_dimension(nf, rate, SLOW_FACTOR))
    if k_all > k:
        out["decoupled_slow_modes"] = (f"{k_all - k} direction(s) with a rate below {SLOW_FACTOR:g} sqrt(rate) = "
                                       f"{SLOW_FACTOR * sqrt(rate):.3g} at the write point are not linearly coupled to the "
                                       "critical space in the passage window and stay stable there: they modulate the "
                                       "choice at second order and do not take part in it")
    if k == 1:
        out.update(_one_direction(rows, coords, floor))
    if certify:
        tested = [r for r in rows if r.get("tested", True)]
        bad = [r for r in tested if r["deviation_sigma"] > DEVIATION_SIGMA and r["deviation"] > DEVIATION_FLOOR]
        # None: no tested bias contradicts the law, and at least one was not tested
        out["certified"] = False if bad else True if len(tested) == len(rows) else None
        if any(r.get("sector_law") is not None for r in rows):
            bad_s = [r for r in tested if r.get("sector_deviation_sigma", 0.0) > DEVIATION_SIGMA and r.get("sector_deviation", 0.0) > DEVIATION_FLOOR]
            out["sector_certified"] = False if bad_s else True if len(tested) == len(rows) else None
        if how["scheme"] != "euler":
            out["certificate_scheme"] = {k_: v for k_, v in how.items() if k_ != "by_row"}
        if len(tested) < len(rows):
            out["not_tested"] = (
                f"the full dynamics do not test the law at {len(rows) - len(tested)} of {len(rows)} biases: "
                f"{100 * how['diverged']:.0f} % of the trajectories diverge at the step {how['dt']:.3g}"
                + (", and as many at twice the step: they leave every bounded region, which belongs to the model and not to "
                   "the integration" if how["steps_agree"] else
                   ", and the probabilities still change when the step is halved") )
        if bad or hold_always:
            # does the end of the sweep retain the choice? continue the certificate at the end value of the control
            hold = hold_check(real, sweep, sims, targets, strengths, D, rng, stable, sweep.T, how)
            out["hold"] = hold
        dev = f"{max(r['deviation'] for r in bad):.3f} ({max(r['deviation_sigma'] for r in bad):.1f} errors)" if bad else ""
        if (bad or hold_always) and hold["switching_fraction"] > SWITCHING_EQUILIBRIUM:
            out["write_class"] = "equilibrium write"
            agreement = (f"the law differs from the full dynamics by up to {dev}, and" if bad else
                         "the law agrees with the full dynamics, but" if len(tested) == len(rows) else
                         "the law is not tested at every bias, and")
            out["obstruction_in_nonlinear_stage"] = (
                f"{agreement} the written states at the end of the "
                f"sweep do not retain the choice: {100 * hold['switching_fraction']:.0f} % of the trajectories change "
                f"state during a hold of {sweep.T:.3g} time units at the end value of the control. The full dynamics "
                "gives the steady-state selection under the bias, an equilibrium write, not the linear-stage law; "
                "a retained write needs deeper states at the end of the sweep (a longer sweep, or less noise)")
        elif bad:
            out["write_class"] = "nonlinear stage"
            out["obstruction_in_nonlinear_stage"] = (
                f"the law differs from the full dynamics by up to {dev}: the choice is not complete at the end of "
                "the linear stage (noise during the nonlinear stage, or a further mode brought into play), and the "
                f"written states retain it ({100 * hold['switching_fraction']:.0f} % change state during a hold of "
                f"{sweep.T:.3g} time units)")
        elif len(tested) < len(rows):
            out["write_class"] = "not tested"
        else:
            out["write_class"] = "linear-stage write"
    if k >= 2 and unsettled > UNSETTLED_LIMIT:
        # labels assigned before the choice: a law and a certificate that agree here agree on nothing
        out["unsettled_at_end"] = unsettled
        out["unsettled_in"] = parts
        out["write_class"] = "not settled at the end of the sweep"
        if certify and out["certified"] is not None:       # None: the full dynamics did not test the law at all
            out["certified"] = False
            out["sector_certified"] = False
    return out


def _one_direction(rows: List[Dict], coords: List[List[float]], floor: float) -> Dict[str, object]:
    """Response constant and offset of a write along one critical direction, from the law and the certificate."""
    plus = int(np.argmax([c[0] for c in coords])); minus = int(np.argmin([c[0] for c in coords]))
    out = {}
    for src in ("law", "certificate"):
        if src not in rows[0]:
            continue
        for c in sorted({r["bias_floors"] for r in rows}):
            rp = next(r for r in rows if r["bias_floors"] == c and r["direction"][0] > 0)
            rm = next(r for r in rows if r["bias_floors"] == c and r["direction"][0] < 0)
            if src == "certificate" and not (rp.get("tested", True) and rm.get("tested", True)):
                continue
            pp = min(max(rp[src][plus], 1e-4), 1 - 1e-4)
            pm = min(max(rm[src][minus], 1e-4), 1 - 1e-4)
            zp, zm = ND.inv_cdf(pp), ND.inv_cdf(pm)
            out.setdefault(src, []).append({"bias_floors": c, "P_toward_plus": pp, "P_toward_minus": pm,
                                            "response_constant": 0.5 * (zp + zm) / c * pi ** 0.25,
                                            "offset": 0.5 * (zp - zm)})
    return {"one_direction": out}


# ------------------------------------------------------------------------------------------------ the realization
def zero_offset_curvature(real: Realization, cusp: Dict, rng, rate: float = 0.02, gamma: float = 0.05,
                          curvatures: Sequence[float] = CURVATURES, n_samples: int = 2000, n_traj: int = 2000
                          ) -> Dict[str, object]:
    """The curvature of the sweep through a cusp at which its intrinsic offset vanishes.

    A straight sweep through a cusp is tangent to the line on which the two written states are mirror images and leaves
    it at second order; the noise, acting on the quadratic term that grows away from the cusp, adds a bias of its own.
    Both appear as an offset of the write: without bias it does not choose either state with probability one half. The
    sweep is curved, p = cusp + t d + c2 t^2 n with n the direction normal to d in the plane of the two parameters,
    and the offset is read from the full stochastic dynamics (the certificate of law_at, a bias of one noise floor
    toward either state) at each curvature. A straight line fitted to the offset against c2 gives the curvature c2*
    at which it vanishes, and a last run at c2* checks it. `cusp` is a successful result of construct.cancel_asymmetry
    together with the name of its second parameter under "second"."""
    second = cusp["second"]
    origin = {real.control: float(cusp["control"]), second: float(cusp["value"])}
    q = np.asarray(cusp["state"], float)

    def offset_at(c2: float) -> Dict[str, object]:
        path = construct.along_curved_path(real, origin, cusp["direction"], c2)
        nfp = an.normal_form(path, q, "t", 0.0)
        row: Dict[str, object] = {"curvature": float(c2), "kind_along_sweep": nfp["kind"]}
        if "pitchfork" not in str(nfp["kind"]).lower():
            row["status"] = "not a pitchfork along the curved sweep"
            return row
        L = law_at(path, nfp, rng, rate, None, (1.0,), n_samples, n_traj, True, gamma, reduce_one=False, hold_always=False)
        cert = ((L.get("one_direction") or {}).get("certificate") or [None])[0]
        if not cert:
            row["status"] = str(L.get("status", "no certificate"))
            return row
        p_plus, p_minus = cert["P_toward_plus"], cert["P_toward_minus"]
        err = 0.5 * sum(sqrt(max(x * (1 - x), 1.0 / n_traj) / n_traj) / max(ND.pdf(ND.inv_cdf(x)), 1e-6)
                        for x in (p_plus, p_minus))
        row.update(status="measured", offset=float(cert["offset"]), offset_error=float(err),
                   response_constant=float(cert["response_constant"]), noise_ratio=float(gamma))
        return row

    rows = [offset_at(c) for c in curvatures]
    ok = sorted((r for r in rows if r.get("status") == "measured"), key=lambda r: r["curvature"])
    out: Dict[str, object] = {"second": second, "rate": rate, "noise_ratio": gamma, "rows": rows,
                              "curvature_units": "the sweep parameter t of p = cusp + t d + c2 t^2 n, with d the "
                                                 "direction of cancel_asymmetry and n normal to it"}
    if len(ok) < 2:
        out["status"] = "fewer than two curvatures with a measured offset"
        return out
    x = np.array([r["curvature"] for r in ok]); y = np.array([r["offset"] for r in ok])
    out.update(offset_straight=float(np.interp(0.0, x, y)) if x[0] <= 0.0 <= x[-1] else None)
    # the zero: between two curvatures that bracket it, or from the two curvatures with the smallest offsets (the
    # offset is close to linear near its zero but need not be over the whole range)
    pair = next(((a, b) for a, b in zip(ok, ok[1:]) if a["offset"] * b["offset"] <= 0), None)
    if pair is None:
        a, b = sorted(ok, key=lambda r: abs(r["offset"]))[:2]
    else:
        a, b = pair

    def secant(a, b):
        da, db = a["offset"], b["offset"]
        return None if da == db else a["curvature"] - da * (b["curvature"] - a["curvature"]) / (db - da)

    span = float(x[-1] - x[0])
    lo, hi = float(x[0]) - 2 * span, float(x[-1]) + 2 * span
    c_star = secant(a, b)
    checks = []
    for _ in range(1 + CURVATURE_REFINEMENTS):
        if c_star is None or not (lo <= c_star <= hi):
            out.update(status="the zero lies outside the curvatures that can be reached from those tried",
                       zero_offset_curvature=None if c_star is None else float(c_star), checks=checks)
            return out
        check = offset_at(float(c_star))
        checks.append(check)
        if check.get("status") != "measured":
            break
        if abs(check["offset"]) <= max(3 * check["offset_error"], CURVATURE_TOLERANCE):
            break
        # replace the end of the pair that has the sign of the check, and take a secant step again
        if a["offset"] * check["offset"] > 0:
            a = check
        else:
            b = check
        c_star = secant(a, b)
    last = checks[-1] if checks else {}
    cancelled = bool(last.get("status") == "measured"
                     and abs(last["offset"]) <= max(3 * last["offset_error"], CURVATURE_TOLERANCE))
    out.update(status="found" if cancelled else "not cancelled: the offset does not pass through zero cleanly near the "
                                                 "curvatures tried",
               zero_offset_curvature=float(last.get("curvature", c_star)), check=last, checks=checks,
               cancelled=cancelled)
    return out


def complete(real: Realization, rng, rate: float = 0.02, noise: Optional[float] = None, floors=(1.0,),
             n_samples: int = 4000, n_traj: int = 2000, certify: bool = True, gamma: float = 0.05,
             curvature: bool = False, hold_always: bool = True) -> Dict[str, object]:
    """Every write point of `real` along its control: the obstruction, what its completion keeps, and the law of the
    completed model (with its certificate)."""
    if not real.control:
        return {"write_points": [], "note": "no control parameter"}
    events, _ = an.distinct_write_points(real, an.locate_writes(real, rng, n_starts=24 if real.carrier.dim <= 4 else 12))
    points = []
    for ev in events:
        nf = an.normal_form(real, ev["q"], real.control, ev["v"])
        ob = construct.obstruction(nf)
        kind = completion_kind(nf, ob)
        entry = {"write_point": {real.control: float(ev["v"]), "state": list(map(float, ev["q"]))},
                 "kind": nf["kind"], "obstruction": ob.get("terms", {}), "completion": kind}
        if nf.get("leading_term"):
            entry["leading_term"] = nf["leading_term"]
        try:
            if kind in ("none", "critical space", "leading order", "distant branch"):
                entry["law"] = law_at(real, nf, rng, rate, noise, floors, n_samples, n_traj, certify, gamma,
                                      hold_always=hold_always)
            elif kind == "second parameter":
                entry["unfoldings"] = []
                for second in real.material:
                    u = {"second": second, "success": False}
                    # a failure at one second parameter is that unfolding's result and does not drop the others
                    try:
                        c = construct.cancel_asymmetry(real, nf, second)
                        u["success"] = bool(c.get("success"))
                        if c.get("success"):
                            path = construct.along_path(real, {real.control: c["control"], second: c["value"]},
                                                        c["direction"])
                            nfp = an.normal_form(path, np.asarray(c["state"]), "t", 0.0)
                            u.update(cusp={real.control: c["control"], second: c["value"]}, direction=c["direction"],
                                     kind_along_sweep=nfp["kind"], asymmetry_at_fold=float(nf.get("asymmetry", 0.0)),
                                     asymmetry_along_sweep=float(nfp.get("asymmetry", 0.0)))
                            if "pitchfork" not in str(nfp["kind"]).lower():
                                # the path through the cusp does not cross a symmetric point: the second parameter has
                                # not cancelled the asymmetry along the sweep (a transcritical point, two states exchanging
                                # stability, or a fold), and the linear-stage law does not apply
                                u["law"] = {"status": f"no law: the sweep through the cusp found along {second} is "
                                                      f"{str(nfp['kind']).split(':')[0]}, not a pitchfork; the asymmetry is "
                                                      "not cancelled on the path"}
                            else:
                                # the one-coordinate law needs a saturating cubic along the sweep; a subcritical sweep
                                # through the cusp keeps the linear-stage law
                                u["law"] = law_at(path, nfp, rng, rate, noise, floors, n_samples, n_traj, certify, gamma,
                                                  reduce_one=float(nfp.get("a3", 0.0)) < 0, hold_always=hold_always)
                                if curvature and noise is None and u["law"].get("status") == "derived":
                                    # the curvature of the sweep that cancels its intrinsic offset
                                    u["zero_offset_curvature"] = zero_offset_curvature(
                                        real, {**c, "second": second}, rng, rate=rate, gamma=gamma,
                                        n_samples=min(n_samples, 2000), n_traj=n_traj)
                    except (ValueError, np.linalg.LinAlgError) as e:
                        u["law"] = {"status": f"not derived: {e}"}
                    entry["unfoldings"].append(u)
            else:
                entry["law"] = {"status": "phase: derived by the phase-locking target (memory codiscover --target "
                                          "phase-locking)"}
        except (ValueError, np.linalg.LinAlgError) as e:
            entry["law"] = {"status": f"not derived: {e}"}
        points.append(entry)
    return {"write_points": points}
