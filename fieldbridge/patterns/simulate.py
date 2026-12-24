"""Direct time integration of the fields in a periodic cell, used as a check on the stability calculations.

The deviation w from the uniform state obeys dw/dt = L w + N(w). The linear part L is integrated exactly for every wave
and N by the exponential Runge-Kutta method of second order, whose stationary states are those of the equations for any
time step. The step follows the difference between the two stages.
"""
from __future__ import annotations

from typing import Dict, Optional, Tuple

import numpy as np
from scipy.linalg import expm

from .onset import uniform_state
from .spec import Fields, SpecError


class Cell:
    """A rectangular periodic cell. ``hexagonal(k)`` holds two hexagonal unit cells: the three waves of length k at 120
    degrees are (2, 0), (1, 1) and (1, -1), and the waves of the hexagonal lattice are those with an even sum of indices.
    With ``lattice=True`` only these are kept, so that the integration tests the same perturbations as ``planforms``;
    otherwise the cell also holds longer waves, for example sqrt3 k / 2."""

    def __init__(self, fl: Fields, c: float, size: Tuple[float, float], shape: Tuple[int, int], u=None,
                 lattice: bool = False):
        self.fl, self.c, self.p, self.shape, self.size = fl, float(c), fl.params(c), shape, size
        self.u = uniform_state(fl, c, u)
        if self.u is None:
            raise SpecError(f"no uniform state at {fl.control} = {c:g}")
        self.J = fl.derivative(1, self.u, self.p)
        kx = 2 * np.pi * np.fft.fftfreq(shape[0], size[0] / shape[0])
        ky = 2 * np.pi * np.fft.rfftfreq(shape[1], size[1] / shape[1])
        k = np.round(np.hypot(*np.meshgrid(kx, ky, indexing="ij")), 12)
        self.k, self.where = np.unique(k, return_inverse=True)
        self.where = self.where.reshape(k.shape)
        self.L = self.J + fl.transport(self.k, self.p)
        cut = [np.abs(np.fft.fftfreq(shape[0], 1 / shape[0])) <= shape[0] / 3,
               np.fft.rfftfreq(shape[1], 1 / shape[1]) <= shape[1] / 3]
        self.keep = cut[0][:, None] & cut[1][None, :]
        if lattice:
            self.keep = self.keep & ((np.arange(shape[0])[:, None] + np.arange(shape[1] // 2 + 1)[None, :]) % 2 == 0)
        self.mirror = -np.arange(shape[0]) % shape[0]
        self._steps: Dict[float, tuple] = {}
        self.r0 = fl.reaction(self.u, self.p)

    @classmethod
    def hexagonal(cls, fl: Fields, c: float, k: float, points: int = 24, u=None, lattice: bool = True) -> "Cell":
        return cls(fl, c, (4 * np.pi / k, 4 * np.pi / (np.sqrt(3) * k)), (points, points), u, lattice)

    def _operators(self, h: float):
        if h not in self._steps:
            n = self.fl.n
            A = np.zeros((len(self.k), 3 * n, 3 * n))
            A[:, :n, :n] = self.L * h
            A[:, :n, n:2 * n] = A[:, n:2 * n, 2 * n:] = np.eye(n)
            X = np.array([expm(a) for a in A])
            self._steps[h] = tuple(X[self.where][:, :, :n, i * n:(i + 1) * n] for i in range(3))
        return self._steps[h]

    def nonlinear(self, W) -> np.ndarray:
        w = np.fft.irfft2(W, s=self.shape, axes=(1, 2))
        U = self.u[:, None, None] + w
        N = self.fl.reaction(U, self.p) - self.r0[:, None, None] - np.einsum("ij,jxy->ixy", self.J, w)
        if not np.all(np.isfinite(N)):
            raise SpecError("the fields left the domain of the reaction during the integration")
        return np.fft.rfft2(N, axes=(1, 2)) * self.keep

    def step_bound(self, W) -> float:
        """The largest step for which the explicit part is stable: the inverse of the largest rate of J(U) - J over the
        points of the cell, and at most 2 / (1 + max |J|)."""
        U = self.u[:, None] + np.fft.irfft2(W, s=self.shape, axes=(1, 2)).reshape(self.fl.n, -1)
        d = np.moveaxis(self.fl.jacobian(U, self.p) - self.J[:, :, None], -1, 0)
        fast = np.abs(np.linalg.eigvals(d)).max()
        return min(2.0 / (1 + np.abs(self.J).max()), 1.0 / max(fast, 1e-300))

    def run(self, w, T: float, tol: float = 1e-4, still: float = 0.0, max_steps: int = 200000) -> Dict:
        """Integrate the deviation w for a time T, or until its rate of change falls below ``still`` times its size or
        the deviation has decayed by four orders of magnitude."""
        mul = lambda M, X: np.einsum("xyij,jxy->ixy", M, X)   # noqa: E731
        W = np.fft.rfft2(np.asarray(w, float), axes=(1, 2)) * self.keep
        h, t = 0.1 / (1 + np.abs(self.J).max()), 0.0
        NW, gone, stopped = self.nonlinear(W), 1e-4 * np.max(np.abs(W)), False
        for step in range(max_steps):
            if step % 25 == 0:
                bound = self.step_bound(W)
                while h > bound:
                    h /= 2
            E, p1, p2 = self._operators(h)
            a = mul(E, W) + h * mul(p1, NW)
            Na = self.nonlinear(a)
            d = h * mul(p2, Na - NW)
            scale = np.max(np.abs(W)) + 1e-300
            err = np.max(np.abs(d)) / scale
            if err > tol:
                h /= 2
                if h < 1e-9:
                    raise SpecError("the time step became too small")
                continue
            New = a + d
            # the fields are real: without this the other part of the waves with k_y = 0, which the nonlinear terms do not
            # see, grows from rounding errors at the rate of the uniform state
            New[:, :, 0] = 0.5 * (New[:, :, 0] + New[:, self.mirror, 0].conj())
            rate = np.max(np.abs(New - W)) / scale / h
            W, t = New, t + h
            NW = self.nonlinear(W)
            if t >= T or rate < still or scale < gone:
                stopped = rate < still or scale < gone
                break
            if err < tol / 10 and 2 * h <= bound:
                h *= 2
        return {"w": np.fft.irfft2(W, s=self.shape, axes=(1, 2)), "time": t, "stationary": stopped, "steps": step + 1}

    def waves(self, w, lead: int) -> np.ndarray:
        """Complex amplitudes of the three critical waves in one field."""
        W = np.fft.fft2(w[lead]) / (self.shape[0] * self.shape[1])
        return np.array([W[2, 0], W[-1, 1], W[-1, -1]])


def classify(A: np.ndarray, floor: float, size: float) -> str:
    """The pattern with the three critical amplitudes A and the largest deviation ``size`` of the field."""
    a = np.sort(np.abs(A))[::-1]
    if a[0] < floor:
        return "uniform" if size < 20 * floor else "another wavelength"
    if a[1] < 0.02 * a[0]:
        return "stripes"
    if a[2] > 0.95 * a[0]:
        return "hexagons+" if np.prod(A).real > 0 else "hexagons-"
    return "mixed"


def pattern_field(br, z, cell: Cell) -> np.ndarray:
    """A computed stripe or hexagonal pattern on the grid of a hexagonal cell, as a deviation from the uniform state."""
    a, _ = br.split(z)
    x, y = (np.arange(n) / n for n in cell.shape)
    # b1 = k (1, 0) and b2 = k (1/2, sqrt3/2); the cell is 4 pi / k by 4 pi / (sqrt3 k)
    t1, t2 = 4 * np.pi * x[:, None] + 0 * y[None, :], 2 * np.pi * (x[:, None] + y[None, :])
    n1 = br.lat.modes
    F = br.W @ np.cos(np.outer(br.lat.th[0], n1[:, 0]) + np.outer(br.lat.th[1], n1[:, 1]))
    weight = np.abs(F) > 1e-9
    fields = np.zeros((br.fl.n,) + cell.shape)
    for j in range(len(n1)):
        s = int(np.argmax(weight[:, j]))
        if weight[s, j]:
            fields += a[:, s][:, None, None] * np.cos(n1[j, 0] * t1 + n1[j, 1] * t2)[None]
    return fields - cell.u[:, None, None]


def from_noise(fl: Fields, c: float, k: float, lead: int, noise: float, T: float, seed: int = 0, points: int = 24,
               start: Optional[np.ndarray] = None, still: float = 1e-7, u=None) -> Dict:
    """The end state from the uniform state (or ``start``) with a small random perturbation of all waves. ``u`` is a
    value near the uniform state meant, when it is not the one that the specification gives."""
    cell = Cell.hexagonal(fl, c, k, points, u)
    rng = np.random.default_rng(seed)
    w = noise * rng.standard_normal((fl.n,) + cell.shape)
    r = cell.run(w if start is None else start + w, T, still=still)
    A = cell.waves(r["w"], lead)
    return {"control": float(c), "state": classify(A, 3 * noise, float(np.ptp(r["w"][lead]))), "amplitudes": [float(x) for x in np.abs(A)],
            "time": r["time"], "stationary": r["stationary"], "field": cell.u[lead] + r["w"][lead]}
