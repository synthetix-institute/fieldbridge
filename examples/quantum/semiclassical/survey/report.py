"""Collect the hardware survey (survey.py) into examples/quantum/semiclassical/survey/REPORT.md: the coverage of the census, the three
derivations of every model, the laws at their obstructions and the single changes that reach a write.

    python3 -B examples/quantum/semiclassical/survey/report.py [--results examples/quantum/semiclassical/survey/results]
"""
from __future__ import annotations

import argparse
import json
from collections import Counter
from math import sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
EXPECTED = {"symmetric-write": 1.3313353638003895, "threshold-write": 1.0187929, "phase-locking": 1.0}
NAMES = {"symmetric-write": "symmetric write", "threshold-write": "threshold write", "phase-locking": "phase locking"}
SAMPLES, TRAJECTORIES = 8000, 4000            # of a law and of its certificate per bias: the defaults of survey.py
DEVIATION_SIGMA, DEVIATION_FLOOR = 4.0, 0.02  # the limits of a certificate in fieldbridge/memory/completion.py


def derivation_cell(t: str, d: dict) -> str:
    status = str(d.get("status") or "")
    lc = d.get("law_constant") or {}
    if status.startswith("reached"):
        c, e = lc.get("constant"), lc.get("stderr")
        if c is None:
            return "reached, no law"
        known = abs(c - EXPECTED[t]) <= max(3 * (e or 0.0), 0.03 * EXPECTED[t])
        return f"{'known law' if known else 'law differs'}, {c:.3f}" + (f" ± {e:.3f}" if e else "")
    return str(d.get("obstruction_short") or d.get("obstruction") or "")[:70]


def law_rows(comp: dict, samples: int = SAMPLES, trajectories: int = TRAJECTORIES):
    """One row per law derived at an obstruction: completion, second parameter, certification, response and offset
    (law and full dynamics) or, for several critical directions, the number of states and the largest deviation."""
    for e in comp.get("write_points", []):
        laws = [("", e["law"])] if "law" in e else [(u["second"], u.get("law", {"status": "no cusp found"}))
                                                     for u in e.get("unfoldings", [])]
        if not laws:
            yield {"completion": e["completion"], "second": "", "status": "no second parameter"}
        for second, L in laws:
            row = {"completion": e["completion"], "second": second, "status": str(L.get("status", ""))[:80],
                   "certified": L.get("certified"), "write_class": L.get("write_class"),
                   "at": next((v for k, v in e.get("write_point", {}).items() if k != "state"), None),
                   "comparison": comparison(L, samples, trajectories)}
            od = L.get("one_direction") or {}
            for src in ("law", "certificate"):
                xs = od.get(src, [])
                mid = next((x for x in xs if x["bias_floors"] == 1.0), xs[0] if xs else None)
                if mid:
                    row[src] = (round(mid["response_constant"], 2), round(mid["offset"], 2))
            if max(L.get("critical_dimension") or 1, L.get("dynamical_critical_dimension") or 1) > 1 and L.get("rows"):
                row["states"] = len(L.get("stable_states", []))
                tested = [r["deviation"] for r in L["rows"] if r.get("deviation") is not None]
                row["deviation"] = round(max(tested), 3) if tested else "not tested"
            yield row


def comparison(L: dict, samples: int, trajectories: int) -> dict:
    """The largest difference between a law and the full dynamics, with the sampling error of that difference, and the
    margin of the verdict. A probability of the law comes from `samples` samples and one of the full dynamics from
    `trajectories` trajectories, so their difference has the error sqrt(p(1-p)/samples + q(1-q)/trajectories). The law is
    not certified where a difference exceeds its limit: DEVIATION_FLOOR and DEVIATION_SIGMA errors of the full dynamics.
    The margin is the difference minus its limit in units of the sampling error, the largest over all probabilities; it is
    positive where the law is not certified. A bias at which trajectories diverged is left out."""
    largest, margin = None, None
    for row in L.get("rows", []):
        if not row.get("certificate") or not row.get("tested", True) or (row.get("certificate_diverged") or 0.0) > 0.01:
            continue
        for p, q in zip(row["law"], row["certificate"]):
            of_run = sqrt(max(q * (1 - q), 1.0 / trajectories) / trajectories)
            error = sqrt(of_run ** 2 + max(p * (1 - p), 1.0 / samples) / samples)
            d = abs(p - q)
            m = (d - max(DEVIATION_FLOOR, DEVIATION_SIGMA * of_run)) / error
            largest = max(largest or (0.0, 0.0), (d, error))
            margin = m if margin is None else max(margin, m)
    return {} if largest is None else {"largest": largest[0], "error": largest[1], "margin": margin}


def law_text(r: dict) -> str:
    head = r["completion"] + (f" ({r['second']})" if r.get("second") else "")
    if not r["status"].startswith("derived"):
        return f"{head}: {r['status'].split(':')[0].split(' (')[0]}"
    cert = "certified" if r.get("certified") else "not tested" if r.get("certified", False) is None else "not certified"
    if "states" in r:
        return f"{head}: {r['states']} states, largest deviation {r['deviation']}, {cert}"
    if "law" in r:
        return (f"{head}: response {r['law'][0]}, offset {r['law'][1]}; full dynamics {r['certificate'][0]}, "
                f"{r['certificate'][1]}; {cert}" if "certificate" in r else f"{head}: response {r['law'][0]}, "
                f"offset {r['law'][1]}; {cert}")
    return f"{head}: {cert}"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", type=Path, default=HERE / "results")
    ap.add_argument("--samples", type=int, default=SAMPLES, help="Samples of a law, as given to survey.py.")
    ap.add_argument("--certificate", type=int, default=TRAJECTORIES,
                    help="Trajectories of the full dynamics per bias, as given to survey.py.")
    args = ap.parse_args()
    census = json.loads((HERE / "census.json").read_text(encoding="utf-8"))
    res = {p.stem: json.loads(p.read_text(encoding="utf-8")) for p in sorted(args.results.glob("*.json"))
           if not p.name.endswith(".partial.json")}
    cov = Counter(e["classical_write"] for e in census["census"])
    stamps = sorted({(r.get("implementation_sha256", "")[:8] or "none", json.dumps(r.get("versions", {}))) for r in res.values()})
    stamp_text = "; ".join(f"code stamp {h}, versions {v}" for h, v in stamps)
    lines = ["# Mechanisms of quantum-computing hardware", "",
             "Written by `python3 -B examples/quantum/semiclassical/survey/report.py` from the results of `survey.py` "
             f"({stamp_text}).", "",
             f"The census lists {len(census['census'])} hardware elements described in reviews of superconducting, "
             f"semiconductor, trapped-ion, neutral-atom, photonic and optomechanical platforms: {cov['yes']} have a "
             f"classical write, {cov['partly']} have one in part and {cov['no']} have none (gates, codes and linear "
             f"amplifiers store or process information without a write). {len(res)} models represent the elements "
             "with a write; the status of every element is in `census.json`.", "",
             "## Derivations and laws at the obstructions", "",
             "| model | symmetric write | threshold write | phase locking | laws at the obstructions | a single change "
             "that reaches a write |", "| --- | --- | --- | --- | --- | --- |"]
    tally = Counter()
    offsets, planes, compared = [], [], []
    for m, r in res.items():
        cells = []
        for t in EXPECTED:
            c = derivation_cell(t, r["derivations"][t])
            cells.append(c)
            stopped = str(r["derivations"][t].get("status") or "").startswith("not derived")
            tally[f"{NAMES[t]}: " + ("known law" if c.startswith("known law") else "reached" if c.startswith(("reached", "law differs"))
                                     else "not derived within the time limit" if stopped
                                     else "stops at an obstruction")] += 1
        rows = list(law_rows(r["completion"], args.samples, args.certificate))
        for x in rows:
            tally["law at an obstruction: " + ("certified" if x["status"].startswith("derived") and x.get("certified")
                                              else "not tested" if x["status"].startswith("derived") and x.get("certified", False) is None
                                              else "not certified" if x["status"].startswith("derived")
                                              else x["status"].split(":")[0].split(" (")[0])] += 1
            if x["completion"] == "second parameter" and "certificate" in x:
                offsets.append((m, x))
            if "states" in x:
                planes.append((m, x))
            if x["status"].startswith("derived"):
                compared.append((m, x))
        laws = "; ".join(law_text(x) for x in rows) or "no write point along the control"
        steps = [s for s in r["changes"]["singles"] if s["reaches"]]
        ch = "; ".join(f"{s['what']} ({', '.join(NAMES[t] for t in s['reaches'])})" for s in steps[:2]) or ""
        lines.append(f"| {m} | {cells[0]} | {cells[1]} | {cells[2]} | {laws} | {ch} |")
    lines += ["", "## Counts", ""] + [f"- {k}: {v}" for k, v in sorted(tally.items())]
    lines += ["", "## Sweeps through a cusp: response to the bias and intrinsic offset", "",
              "Response constant and offset at a bias of one noise floor, from the law of the completed model and "
              "from the full stochastic dynamics.", "", "| model | second parameter | law | full dynamics |",
              "| --- | --- | --- | --- |"]
    lines += [f"| {m} | {x['second']} | {x['law'][0]}, {x['law'][1]} | {x['certificate'][0]}, {x['certificate'][1]} |"
              for m, x in offsets if "law" in x]
    lines += ["", "## Writes into a critical plane", "", "| model | written states | largest deviation | certified |",
              "| --- | ---: | ---: | --- |"]
    lines += [f"| {m} | {x['states']} | {x['deviation']} | {'yes' if x.get('certified') else 'not tested' if x.get('certified', False) is None else 'no'} |" for m, x in planes]
    lines += ["", "## Differences between the laws and the full dynamics", "",
              f"The largest difference of a probability, with its sampling error from {args.samples} samples of the law and "
              f"{args.certificate} trajectories of the full dynamics. A law is not certified where a difference exceeds "
              f"{DEVIATION_FLOOR:g} and {DEVIATION_SIGMA:g} errors of the full dynamics. The margin is the difference minus this "
              "limit in sampling errors, the largest over all probabilities, and is positive where the limit is exceeded. "
              "With a margin between -1 and 1 another random seed can change the verdict.", "",
              "| model | write point | second parameter | largest difference | margin | certified |",
              "| --- | ---: | --- | ---: | ---: | --- |"]
    for m, x in compared:
        c = x["comparison"]
        verdict = "yes" if x.get("certified") else "not tested" if x.get("certified", False) is None else "no"
        if c and abs(c["margin"]) <= 1:
            verdict += ", within one error of the limit"
        lines.append(f"| {m} | {x['at']:.4g} | {x['second']} | "
                     + (f"{c['largest']:.3f} ± {c['error']:.3f} | {c['margin']:+.1f}" if c else "not tested | ") + f" | {verdict} |")
    lines += ["", "Calculated statements about the classical images of the hardware elements, not about the devices; "
              "the quantum dynamics at a few photons can differ (Module 15).", ""]
    (HERE / "REPORT.md").write_text("\n".join(lines), encoding="utf-8")
    print("\n".join(lines[:12]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
