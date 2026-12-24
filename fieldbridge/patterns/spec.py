"""Specification of fields in space: u_t = reaction(u) + transport(lap) u, with a transport linear in the fields.

    "fields": {"variables": ["X", "Y"],
               "reaction": {"X": "A - (B + 1)*X + X**2*Y", "Y": "B*X - X**2*Y"},
               "transport": {"X": "lap*X", "Y": "D*lap*Y"},
               "uniform": {"X": "A", "Y": "B/A"}}

``lap`` is the Laplacian. A transport is a polynomial in ``lap`` for each pair of fields, so constant diffusion,
constant cross-diffusion and the Swift-Hohenberg operator ``-(1 + lap)**2*u`` can be written. ``uniform`` is a starting
point for the uniform state, which is then solved for. Advection and transport that depends on the fields are refused.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Union

import numpy as np

from ..memory import spec as memory_spec

SpecError = memory_spec.SpecError
SCHEMA = "fieldbridge-patterns/1"


class Fields:
    """The equations of n fields: reaction and its first three derivatives, and the transport matrix T(k)."""

    def __init__(self, spec: Dict):
        sp = memory_spec._sympy()
        self.spec = spec
        self.name = str(spec.get("name", "fields"))
        f = memory_spec._require(spec, "fields", dict)
        self.variables: List[str] = memory_spec._require(f, "variables", list)
        self.p = {k: memory_spec._number(v, f"parameter {k}")
                  for k, v in memory_spec._require(spec, "parameters", dict).items()}
        names = list(self.variables) + list(self.p)
        if not self.variables or len(set(names)) != len(names):
            raise SpecError("fields.variables and parameters must be distinct names")
        for name in names:
            if (not str(name).isidentifier() or name in memory_spec.RESERVED or name in memory_spec.FUNCTIONS
                    or name == "lap"):
                raise SpecError(f"Invalid or reserved name {name!r}")
        c = memory_spec._require(spec, "control", dict)
        self.control = memory_spec._require(c, "name", str)
        if self.control not in self.p:
            raise SpecError("control.name must be a declared parameter")
        lo, hi = (memory_spec._number(x, "control.range") for x in memory_spec._require(c, "range", list))
        if not lo < hi:
            raise SpecError("control.range must increase")
        self.range = (lo, hi)
        self.n = n = len(self.variables)
        vs = [sp.Symbol(v, real=True) for v in self.variables]
        ps = [sp.Symbol(q, real=True) for q in self.p]
        lap = sp.Symbol("lap", real=True)
        table = {**dict(zip(self.variables, vs)), **dict(zip(self.p, ps))}

        def read(key, extra=()):
            d = memory_spec._require(f, key, dict)
            if set(d) != set(self.variables):
                raise SpecError(f"fields.{key} must give one expression for every variable, and no other")
            return [memory_spec.parse_expression(d[v], {**table, **dict(extra)}) for v in self.variables]

        reaction = read("reaction")
        transport = read("transport", [("lap", lap)])
        T = sp.zeros(n, n)
        for i, e in enumerate(transport):
            e = sp.expand(e)
            for j, v in enumerate(vs):
                T[i, j] = sp.diff(e, v)
            if any(T[i, j].has(*vs) for j in range(n)) or sp.expand(e - sum(T[i, j] * vs[j] for j in range(n))) != 0:
                raise SpecError(f"fields.transport.{self.variables[i]} must be linear in the fields: transport that "
                                "depends on the fields is not treated")
            for j in range(n):
                if not T[i, j].is_polynomial(lap):
                    raise SpecError("fields.transport must be a polynomial in lap")
                if sp.expand(T[i, j].subs(lap, 0)) != 0 and not T[i, j].has(lap):
                    raise SpecError("a term without lap belongs to fields.reaction")
        self.reaction_text = [str(e) for e in reaction]
        self.transport_text = [str(e) for e in transport]
        args = vs + ps
        jac = [[sp.diff(e, a) for a in vs] for e in reaction]
        hes = [[[sp.diff(g, b) for b in vs] for g in row] for row in jac]
        thi = [[[[sp.diff(h, c) for c in vs] for h in r2] for r2 in row] for row in hes]
        flat = lambda x: [z for y in x for z in flat(y)] if isinstance(x, list) else [x]   # noqa: E731
        self._f = sp.lambdify(args, reaction, modules="numpy")
        self._d = [(sp.lambdify(args, flat(x), modules="numpy"), (n,) * m) for x, m in ((jac, 2), (hes, 3), (thi, 4))]
        self._T = sp.lambdify([lap] + ps, flat(T.tolist()), modules="numpy")
        uni = memory_spec._require(f, "uniform", dict)
        if set(uni) != set(self.variables):
            raise SpecError("fields.uniform must give a starting value for every variable")
        self._u0 = sp.lambdify(ps, [memory_spec.parse_expression(str(uni[v]), dict(zip(self.p, ps)))
                                    for v in self.variables], modules="numpy")
        for key in ("question", "assumptions", "provenance"):
            memory_spec._require(spec, key)

    def params(self, c: float = None) -> Dict[str, float]:
        return dict(self.p) if c is None else {**self.p, self.control: float(c)}

    def reaction(self, U, p) -> np.ndarray:
        """Reaction for U of shape (n, ...)."""
        U = np.asarray(U, float)
        with np.errstate(all="ignore"):
            return np.array([np.broadcast_to(np.asarray(v, float), U.shape[1:]) for v in self._f(*U, *p.values())])

    def derivative(self, order: int, u, p) -> np.ndarray:
        """First (Jacobian), second or third derivative of the reaction at one state."""
        fn, shape = self._d[order - 1]
        with np.errstate(all="ignore"):
            return np.array([float(x) for x in fn(*u, *p.values())]).reshape(shape)

    def jacobian(self, U, p) -> np.ndarray:
        """The Jacobian of the reaction for U of shape (n, points): shape (n, n, points)."""
        U = np.asarray(U, float)
        with np.errstate(all="ignore"):
            v = [np.broadcast_to(np.asarray(x, float), U.shape[1:]) for x in self._d[0][0](*U, *p.values())]
        return np.array(v).reshape((self.n, self.n) + U.shape[1:])

    def transport(self, k, p) -> np.ndarray:
        """T(k): the transport acting on exp(i k x), lap = -k^2; shape (n, n) for a number k, (len(k), n, n) for an
        array."""
        k = np.asarray(k, float)
        flat = [np.broadcast_to(np.asarray(x, float), k.shape) for x in self._T(-k ** 2, *p.values())]
        return np.moveaxis(np.array(flat), 0, -1).reshape(k.shape + (self.n, self.n))

    def guess(self, p) -> np.ndarray:
        return np.array([float(x) for x in self._u0(*p.values())])


def load(source: Union[str, Path, Dict]) -> Fields:
    spec = source if isinstance(source, dict) else json.loads(Path(source).read_text(encoding="utf-8"))
    if spec.get("schema") != SCHEMA:
        raise SpecError(f"schema must be {SCHEMA!r}")
    return Fields(spec)
