"""``fieldbridge patterns``: where a uniform state in space gives way, and to which pattern.

    fieldbridge patterns onset examples/patterns/brusselator_pena2001.json --simulate --plot
    fieldbridge patterns onset examples/patterns/brusselator_pena2001.json --length 3 --wavenumber 1.45
    fieldbridge patterns survey examples/patterns
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
from typing import Dict, List

import numpy as np

from ..core.provenance import provenance, write_report

BOUNDARY = ("Calculated statements about the supplied equations. The onset is that of small perturbations of one uniform "
            "state in an unbounded medium, or on the stated intervals. Stripes and hexagons are computed at one "
            "wavelength, and their stability is tested against perturbations on the hexagonal lattice of that wavelength: "
            "changes of the wavelength, long-wave distortions, squares and patterns without a lattice are not tested. The "
            "statements do not establish that the model describes a physical system, and they do not establish novelty.")
HERE = Path(__file__).resolve().parent


def _plain(x):
    if isinstance(x, dict):
        return {str(k): _plain(v) for k, v in x.items() if not str(k).startswith("_") and k != "rates"}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    if isinstance(x, (np.floating, np.integer, np.bool_)):
        return x.item()
    if isinstance(x, np.ndarray):
        return _plain(x.tolist())
    return x


def label(name: str, field: str) -> str:
    from .planforms import NAMES
    return NAMES.get(name, name).format(v=field)


def _ranges(pieces: List[Dict]) -> str:
    return " and ".join(f"{p['from']:.5g} to {p['to']:.5g}" + (" (end of the range)" if p["reaches_end_of_range"] else "")
                        for p in pieces) or "not stable"


def summary(res: Dict) -> List[str]:
    """What happens at each onset, one plain sentence at a time."""
    from .onset import KINDS
    c, out = res["control"], []
    a, b = res["covered"]
    if max(a - res["range"][0], res["range"][1] - b) > 1e-9 * (res["range"][1] - res["range"][0]):
        out.append(f"The uniform state was followed only from {c} = {a:.5g} to {b:.5g}: it ends there, or it could not be "
                   "followed further.")
    if not res["onsets"]:
        s = "unstable" if res["at_supplied_value"]["peaks"][0]["rate"] > 0 else "stable"
        return out + [f"The uniform state is {s} for every {c} from {a:.5g} to {b:.5g}."]
    for o in res["onsets"]:
        out.append(f"The uniform state is unstable {o['unstable']} {c} = {o['control']:.7g}. The perturbation that grows is "
                   f"{KINDS[o['kind']]}" + (f" 2 pi / k = {2 * np.pi / o['k']:.5g} (k = {o['k']:.5g})" if o["k"] else "")
                   + (f", with the angular frequency {o['frequency']:.5g}" if o["frequency"] else "") + ".")
        p = o.get("pattern")
        if not p:
            continue
        out.append("Stripes grow from zero amplitude at the onset." if p["stripes"] == "smooth" else
                   "Stripes appear by a jump: their amplitude is finite at the onset, and they exist before it.")
        pf = o.get("planforms")
        if pf:
            f = pf["leading_field"]
            other = abs(pf["k"] - o["k"]) > 1e-9 * o["k"]
            if other:
                out.append(f"To the wave k = {pf['k']:.5g}, chosen here, the uniform state is unstable {o['unstable']} {c} = "
                           f"{pf['onset']:.7g}; the patterns below have this wavelength.")
            for name, b in pf["planforms"].items():
                if b["points"]:
                    out.append(label(name, f)[0].upper() + label(name, f)[1:] + ": "
                               + (f"stable for {c} from {_ranges(b['stable'])}." if b["stable"] else "not stable.")
                               + (f" They exist before {'that value' if other else 'the onset'}, from {c} = "
                                  f"{b['exists_before_onset_from']:.6g}."
                                  if b["exists_before_onset_from"] is not None else "")
                               + ("" if b["complete"] else f" The calculation ended at {c} = {b['points'][-1]['c']:.5g}, "
                                                           "before the end of the range.")
                               + (f" The waves up to {b['waves_up_to']} k do not resolve this pattern everywhere: the "
                                  "ranges far from the onset are approximate." if b["tail"] > 5e-3 else ""))
    return out


def markdown(res: Dict) -> str:
    c = res["control"]
    s = res["at_supplied_value"]
    lines = [f"# Onset of patterns: {res['name']}", "", f"Source of the model: {res['source']}", "",
             f"Control: {c}, from {res['range'][0]:g} to {res['range'][1]:g}; supplied value {s['control']:g}.", "",
             "## Result", ""] + [f"- {x}" for x in summary(res)] + [""]
    for o in res["onsets"]:
        p = o.get("pattern")
        if not p:
            continue
        rows = [("v", "coupling of the three waves"), ("g", "a stripe on itself"), ("h", "a stripe on the others")]
        lines += [f"## Amplitude equations at {c} = {o['control']:.7g}", "",
                  "dA1/dt = sigma A1 + v A2* A3* - g |A1|^2 A1 - h (|A2|^2 + |A3|^2) A1, for the three waves at 120 degrees, "
                  f"with sigma = {p['sigma_slope']:.5g} ({c} - {o['control']:.6g}).", "",
                  "| Coefficient | Meaning | Value |", "| --- | --- | --- |"]
        lines += [f"| {n} | {t} | {p[n]:.6g} |" for n, t in rows]
        lines += ["", "Rates of the modes that follow the pattern: "
                  + ", ".join(f"{v:.4g} ({k})" for k, v in p["slaved_rates"].items())
                  + ". The amplitude equations hold while sigma is far below them.", "",
                  f"Close to the onset, a strip narrower than {p['strip_without_hexagons']:.4g} with walls that let nothing "
                  "through holds stripes perpendicular to its walls and no wave at 60 degrees to them.", ""]
        pf = o.get("planforms")
        if pf:
            f = pf["leading_field"]
            lines += [f"## Stripes and hexagons at k = {pf['k']:.5g}", "",
                      f"| Pattern | Exists before the onset from {c} = | Stable for {c} |", "| --- | --- | --- |"]
            for name, b in pf["planforms"].items():
                e = b.get("exists_before_onset_from")
                lines.append(f"| {label(name, f)} | {'no' if e is None else format(e, '.6g')} | {_ranges(b['stable'])} |")
            lines.append("")
        if o.get("integrations"):
            lines += ["## Direct integrations", "",
                      f"| {c} | Start | End | Amplitude | Stable patterns calculated there | Agrees |",
                      "| --- | --- | --- | --- | --- | --- |"]
            for r in o["integrations"]:
                ok = ", ".join(f"{k} ({v:.4g})" for k, v in r["stable_planforms"].items())
                lines.append(f"| {r['control']:.6g} | {r['start']} | {r['end']} | {r['amplitude']:.4g} | {ok} | "
                             f"{'yes' if r['agrees'] else 'no'} |")
            lines.append("")
    if res["intervals"]:
        lines += ["## Intervals with walls that let nothing through", "", f"| Length | {c} | Half waves | Unstable |",
                  "| --- | --- | --- | --- |"]
        for i in res["intervals"]:
            lines += [f"| {i['length']:g} | {q['control']:.6g} | {q['mode']} | {q['unstable']} |" for q in i["onsets"]] or \
                [f"| {i['length']:g} | none in the range | | |"]
        lines.append("")
    if s["band"]:
        b = s["band"]
        lines += [f"At {c} = {s['control']:g} waves with k from {b['from']:.5g} to {b['to']:.5g} grow. No interval shorter "
                  f"than {b['shortest_interval']:.5g} holds a growing wave.", ""]
    return "\n".join(lines + ["## Boundary", "", BOUNDARY, ""])


def run(path, lengths=(), wavenumber=None, planforms: bool = True, simulate: bool = False) -> Dict:
    from . import check, planforms as pl
    from .onset import analyse
    from .spec import load
    fl = load(path)
    res = analyse(fl, lengths=lengths)
    res["source"] = (fl.spec["provenance"] or {}).get("model", "") if isinstance(fl.spec["provenance"], dict) \
        else str(fl.spec["provenance"])
    for o in res["onsets"]:
        if o["kind"] == "pattern" and planforms:
            at = o if wavenumber is None else pl.onset_at(fl, o, wavenumber)
            o["planforms"] = pl.planforms(fl, at)
            o["small_amplitude_difference"] = pl.check_near_onset(at, o["planforms"])
            if simulate:
                o["integrations"] = check.run(fl, at, o["planforms"])
    res["_fields"] = fl
    return res


def cmd_onset(args) -> int:
    from .spec import SpecError
    try:
        res = run(args.spec, args.length or (), args.wavenumber, not args.no_planforms, args.simulate)
    except SpecError as error:
        print(f"Not calculated: {error}")
        return 2
    name, out = Path(args.spec).stem, Path(args.out_dir)
    print(res["name"])
    for line in summary(res):
        print("  " + line)
    bad = 0
    for o in res["onsets"]:
        for r in o.get("integrations", []):
            print(f"  Integration at {res['control']} = {r['control']:.5g} from {r['start']}: {r['end']}, amplitude "
                  f"{r['amplitude']:.4g}" + ("" if r["agrees"] else "  (differs from the calculation)"))
            bad += not r["agrees"]
    write_report(out, name, _plain({**res, "provenance": provenance(HERE, BOUNDARY, res["_fields"].spec)}), markdown(res))
    if args.plot:
        from .plot import figure
        figure(res, out / f"{name}.png")
    print(f"Report in {out / (name + '.md')}")
    return 1 if bad else 0


def cmd_survey(args) -> int:
    from .onset import KINDS, analyse
    from .spec import SpecError, load
    rows = []
    for path in sorted(Path(args.folder).glob("*.json")):
        try:
            res = analyse(load(path))
        except SpecError as error:
            rows.append(f"| {path.stem} | | not calculated: {error} | | |")
            continue
        for o in res["onsets"] or [None]:
            if o is None:
                rows.append(f"| {res['name']} | none in the range | | | |")
                continue
            p = o.get("pattern")
            first = "" if not p else ("hexagons, by a jump" if p["hexagons"] == "jump" else "stripes, " + ("smoothly" if p["stripes"] == "smooth" else "by a jump"))
            rows.append(f"| {res['name']} | {res['control']} = {o['control']:.6g} | {KINDS[o['kind']]} | "
                        f"{'' if not o['k'] else format(2 * np.pi / o['k'], '.4g')} | {first} |")
    text = "\n".join(["| Model | Onset | Perturbation that grows | Wavelength | First pattern in two dimensions |",
                      "| --- | --- | --- | --- | --- |"] + rows) + "\n"
    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    (out / "survey.md").write_text(text, encoding="utf-8")
    print(text)
    return 0


def add_parser(sub) -> None:
    p = sub.add_parser("patterns", help="Fields in space: where a uniform state gives way, and to which pattern")
    ps = p.add_subparsers(dest="patterns_command", required=True)
    a = ps.add_parser("onset", help="Onset, wavelength, smooth or by a jump, stripes or hexagons",
                      formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    a.add_argument("spec")
    a.add_argument("--length", type=float, action="append", help="Also the onset on an interval of this length with "
                   "walls that let nothing through (repeatable)")
    a.add_argument("--wavenumber", type=float, help="Compute stripes and hexagons at this wavenumber instead of the "
                   "critical one")
    a.add_argument("--no-planforms", action="store_true", help="Only the onset and the amplitude equations")
    a.add_argument("--simulate", action="store_true", help="Check the ranges by integrating the equations in two dimensions")
    a.add_argument("--plot", action="store_true", help="Write a figure")
    a.add_argument("--out-dir", default="build/patterns")
    a.set_defaults(func=cmd_onset)
    s = ps.add_parser("survey", help="The first instability of every specification in a folder")
    s.add_argument("folder")
    s.add_argument("--out-dir", default="build/patterns")
    s.set_defaults(func=cmd_survey)


__all__: List[str] = ["add_parser", "markdown", "run", "summary"]
