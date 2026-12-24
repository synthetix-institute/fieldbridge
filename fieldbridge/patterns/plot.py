"""One figure for an onset: growth rates, amplitudes of the patterns against the control, and an integrated field."""
from __future__ import annotations

from pathlib import Path
from typing import Dict

import numpy as np

COLOURS = {"stripes": "#2a78d6", "hexagons+": "#eb6834", "hexagons-": "#1baf7a"}
INK, SOFT = "#222222", "#8a8a86"


def figure(res: Dict, path: Path) -> bool:
    """Draw the first onset with a pattern; False when there is none."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from .onset import growth
    o = next((q for q in res["onsets"] if q.get("planforms")), None)
    if o is None:
        return False
    fl, c, name = res["_fields"], o["control"], res["control"]
    pf = o["planforms"]
    shots = [r for r in o.get("integrations", []) if r["end"] != "uniform"][-2:]
    fig, ax = plt.subplots(1, 2 + len(shots), figsize=(7.6 + 2.7 * len(shots), 3.3), layout="constrained",
                           gridspec_kw={"width_ratios": [1, 1.25] + [0.85] * len(shots)})
    for a in ax[:2]:
        a.spines[["top", "right"]].set_visible(False)
        a.tick_params(colors=INK, labelsize=8)
    width = fl.range[1] - fl.range[0]
    s = 1 if o["unstable"] == "above" else -1
    k = np.linspace(0, 2.0 * o["k"], 300)
    low = 0.0
    for d, col, ls in ((-0.06, SOFT, "-"), (0.0, INK, "-"), (0.06, COLOURS["stripes"], "-")):
        g = growth(fl, min(max(c + s * d * width, fl.range[0]), fl.range[1]), o["state"])
        if g is None:
            continue
        r = np.linalg.eigvals(g["rates"].L(k)).real.max(axis=1)
        low = min(low, r[np.argmin(np.abs(k - o["k"]))])
        ax[0].plot(k, r, color=col, lw=1.8, ls=ls, label=f"{name} = {g['c']:.3g}")
    ax[0].axhline(0, color=SOFT, lw=0.7)
    ax[0].set_ylim(6 * low, -4 * low)
    ax[0].set_xlabel("wavenumber k", fontsize=9)
    ax[0].set_ylabel("largest growth rate", fontsize=9)
    ax[0].legend(frameon=False, fontsize=7.5, loc="lower center")
    ax[0].set_title("Uniform state", fontsize=9.5, loc="left")
    words = {"stripes": "stripes", "hexagons+": f"hexagons, maxima of {pf['leading_field']}",
             "hexagons-": f"hexagons, minima of {pf['leading_field']}"}
    for planform, b in pf["planforms"].items():
        P = b["points"]
        if not P:
            continue
        x, y = np.array([p["c"] for p in P]), np.abs([p["amplitude"] for p in P])
        ok = np.array([p["top"] < 0 for p in P])
        x, y = np.r_[pf["onset"], x], np.r_[0.0, y]
        ax[1].plot(x, y, color=COLOURS[planform], lw=1.1, ls=(0, (3, 2)))
        z = np.where(np.r_[False, ok], y, np.nan)
        ax[1].plot(x, z, color=COLOURS[planform], lw=2.6, label=words[planform])
    done = o.get("integrations", [])
    if done:
        ax[1].plot([r["control"] for r in done], [r["amplitude"] for r in done], "o", ms=5, mfc="white", mec=INK, mew=1.2,
                   label="end of an integration", zorder=5)
    ax[1].axvline(pf["onset"], color=SOFT, lw=0.7)
    ax[1].set_xlabel(name, fontsize=9)
    ax[1].set_ylabel(f"amplitude of {pf['leading_field']}", fontsize=9)
    ax[1].set_ylim(bottom=0)
    ax[1].legend(frameon=False, fontsize=7.5)
    ax[1].set_title("Patterns (thick: stable)", fontsize=9.5, loc="left")
    for a, r in zip(ax[2:], shots):
        f = np.tile(r["_field"], (2, 3))                      # the cell is sqrt3 : 1
        L = 2 * np.pi / pf["k"]
        im = a.imshow(f.T, origin="lower", cmap="Blues", extent=(0, 4 * L, 0, 6 * L / np.sqrt(3)), interpolation="bicubic")
        a.set_title(f"{pf['leading_field']} at {name} = {r['control']:.3g}", fontsize=9.5, loc="left")
        a.tick_params(labelsize=8)
        fig.colorbar(im, ax=a, shrink=0.75).ax.tick_params(labelsize=7.5)
    fig.savefig(path, dpi=180)
    plt.close(fig)
    return True
