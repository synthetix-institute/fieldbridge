"""Direct integrations beside the calculated ranges: from small noise, and from the pattern that should survive."""
from __future__ import annotations

from typing import Dict, List

import numpy as np

from .onset import followed
from .simulate import Cell, classify, from_noise, pattern_field
from .spec import Fields


def stable_at(pf: Dict, c: float) -> Dict[str, float]:
    """Planforms that are stable at the control value c on the lattice, with the amplitude of their leading field."""
    out = {}
    for name, b in pf["planforms"].items():
        if not b["points"]:
            continue
        for p in b["_branch"].at(b["_points"], c):
            if p["top"] < 0:
                out[name] = abs(p["amplitude"])
    return out


def run(fl: Fields, o: Dict, pf: Dict, supplied: bool = True, points: int = 24) -> List[Dict]:
    lead, k = fl.variables.index(pf["leading_field"]), pf["k"]
    c0, slope = o["control"], o["pattern"]["sigma_slope"]
    lo, hi = fl.range
    rows: List[Dict] = []
    size = max(abs(b["points"][0]["amplitude"]) for b in pf["planforms"].values() if b["points"])

    def case(c, what, start=None):
        g = followed(fl, o["state"], o["control"], c)
        sigma = g["rates"].rate(k).real
        r = from_noise(fl, c, k, lead, 0.2 * size, min(4000.0, 60.0 / max(abs(sigma), 1e-9) + 400.0), points=points,
                       start=start, u=g["u"])
        ok = stable_at(pf, c)
        if sigma < 0:
            ok["uniform"] = 0.0
        amp = float(np.max(r["amplitudes"]))
        near = ok.get(r["state"])
        rows.append({"control": float(c), "start": what, "end": r["state"], "amplitude": amp,
                     "stable_planforms": ok, "agrees": near is not None and abs(amp - near) < 1e-3 * max(near, size)
                     + 0.5 * size * (r["state"] == "uniform"), "stationary": r["stationary"], "time": r["time"],
                     "_field": r["field"]})
    # below the onset, where a pattern already exists: noise decays, the pattern stays
    for name, b in pf["planforms"].items():
        if b["points"] and b["exists_before_onset_from"] is not None:
            c = 0.5 * (b["exists_before_onset_from"] + c0)
            own = [p for p in b["_branch"].at(b["_points"], c) if p["top"] < 0]
            if own:
                case(c, "small noise")
                p = max(own, key=lambda q: abs(q["amplitude"]))
                u = followed(fl, o["state"], o["control"], c)["u"]
                case(c, name, start=pattern_field(b["_branch"], p["z"], Cell.hexagonal(fl, c, k, points, u)))
            break
    # just above the onset, at a growth rate that is a fiftieth of the slowest slaved rate
    c = c0 + 0.02 * o["pattern"]["slowest_slaved_rate"] / slope
    if lo < c < hi:
        case(c, "small noise")
    p = fl.p[fl.control]
    if supplied and (p - c0) * slope > 0:
        case(p, "small noise")
    return rows


__all__ = ["classify", "run", "stable_at"]
