#!/usr/bin/env python3
"""Fetch NASA-7 thermo blocks from GRI-Mech 3.0 (gri30.yaml).

Writes data/external/nasa7.json: species id -> list of blocks
{lo, hi, a: [a1..a7]}.  The fits are the ones GRI itself integrates with, so
the radical rows agree with the mechanism instead of with a second
compilation.  `--report` prints the 298.15 K enthalpy, entropy and Gibbs
energy the fits imply, which is what scripts/gen_thermo.py must carry as the
row's hf298/s298/dgf298 so the dGf recomputation test stays exact.
"""
import json
import math
import pathlib
import re
import sys
import urllib.request

ROOT = pathlib.Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "external" / "nasa7.json"
URL = "https://raw.githubusercontent.com/Cantera/cantera/main/data/gri30.yaml"
UA = {"User-Agent": "Mozilla/5.0 (research; trit-chem data build)"}

R = 8.314_462_618_153_24
T0 = 298.15

# GRI species name -> our species id.  Only the radicals the chain mechanism
# needs; the molecular rows already come from NIST-JANAF.
TARGETS = {"H": "H(g)", "O": "O(g)", "OH": "OH(g)", "HO2": "HO2(g)", "H2O2": "H2O2(g)"}


def fetch(url, local=None):
    if local:
        return pathlib.Path(local).read_text(encoding="utf-8")
    req = urllib.request.Request(url, headers=UA)
    return urllib.request.urlopen(req, timeout=90).read().decode("utf-8", "ignore")


def entries(text):
    """Split the thermo section into `- name:` blocks.

    Coefficient rows wrap over several lines (`- [2.5, 7.05e-13, ...` continues
    on the next line), so the data segment is scanned for balanced bracketed
    groups rather than per line.
    """
    out = {}
    parts = re.split(r"\n- name: ", text)
    for part in parts[1:]:
        name = part.split("\n", 1)[0].strip()
        if "NASA7" not in part:
            continue
        ranges = re.search(r"temperature-ranges:\s*\[([^\]]+)\]", part)
        if not ranges:
            continue
        edges = [float(x) for x in ranges.group(1).split(",")]
        seg = part[ranges.end():]
        cut = seg.find("\n  note:")
        if cut < 0:
            cut = seg.find("\ntransport:")
        if cut < 0:
            cut = len(seg)
        seg = seg[:cut]
        rows = []
        for body in re.findall(r"\[([^\[\]]*)\]", seg, re.S):
            vals = [float(x) for x in re.findall(r"-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?", body)]
            if len(vals) == 7:
                rows.append(vals)
        if len(rows) != len(edges) - 1:
            continue
        out[name] = [{"lo": edges[i], "hi": edges[i + 1], "a": rows[i]} for i in range(len(rows))]
    return out


def block_at(blocks, t):
    for b in blocks:
        if b["lo"] <= t <= b["hi"]:
            return b
    return min(blocks, key=lambda b: max(b["lo"] - t, t - b["hi"], 0.0))


def thermo(blocks, t):
    b = block_at(blocks, t)
    a = b["a"]
    h = R * t * (a[0] + a[1] * t / 2 + a[2] * t * t / 3 + a[3] * t ** 3 / 4
                 + a[4] * t ** 4 / 5 + a[5] / t) / 1000.0
    s = R * (a[0] * math.log(t) + a[1] * t + a[2] * t * t / 2
             + a[3] * t ** 3 / 3 + a[4] * t ** 4 / 4 + a[6])
    return h, s


def main():
    local = None
    if "--file" in sys.argv:
        local = sys.argv[sys.argv.index("--file") + 1]
    data = fetch(URL, local)
    found = entries(data)
    out = {}
    for name, sid in TARGETS.items():
        if name not in found:
            print(f"{name}: MISSING in gri30.yaml", file=sys.stderr)
            continue
        out[sid] = found[name]
    OUT.write_text(json.dumps(out, indent=1), encoding="utf-8")
    print(f"wrote {OUT}")

    if "--report" in sys.argv:
        # Element reference entropies used by the crate's dGf check.
        s_el = {"H": 130.68 / 2.0, "O": 205.14 / 2.0}
        formulas = {"H(g)": {"H": 1}, "O(g)": {"O": 1},
                    "OH(g)": {"H": 1, "O": 1}, "HO2(g)": {"H": 1, "O": 2},
                    "H2O2(g)": {"H": 2, "O": 2}}
        print(f"{'id':8s} {'hf298':>10s} {'s298':>9s} {'dgf298':>9s}   fit ranges")
        for sid, blocks in out.items():
            h, s = thermo(blocks, T0)
            s_elem = sum(n * s_el[e] for e, n in formulas[sid].items())
            dg = h - T0 * (s - s_elem) / 1000.0
            rng = ", ".join(f"{b['lo']:.0f}-{b['hi']:.0f}" for b in blocks)
            print(f"{sid:8s} {h:10.3f} {s:9.3f} {dg:9.3f}   {rng}")


if __name__ == "__main__":
    main()
