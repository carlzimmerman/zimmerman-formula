#!/usr/bin/env python3
"""NED2 report: reads search_log.jsonl and search_summary.json and prints the tables RESULT.md quotes.
Computes nothing new. kappa = 1/2 FITTED; not theory closed. Adopts nothing.
Usage (from this folder): python3 ned2_report.py   -> report.out"""
import json
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


recs = [json.loads(l) for l in open(HERE / "search_log.jsonl")]
S = json.load(open(HERE / "search_summary.json"))
GATES = ["ILL", "W1g", "H1", "H2", "H3", "H4", "H5", "H6", "H7lin", "H7/H9", "H8rc", "H10", "H12", "H13", "none"]


def cls(r):
    lc, la = r["c"]["label"], r["a"]["label"]
    if "s4" in r:
        return "S4"
    if lc.startswith("ILL") or la.startswith("ILL"):
        return "ILL"
    if lc.startswith("FAILS") or la.startswith("FAILS"):
        return "FAILS"
    if lc.startswith("SURVIVOR") and la.startswith("SURVIVOR"):
        return "SURVIVOR"
    return "PARTIAL"


P("NED2 report. kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
P(f"formulas {len(recs)}; overall {S['overall']}; configurations {S['n_configurations']}")
P(f"by origin {S['by_origin']}")
op = [r for r in recs if "s4" not in r]
P(f"\nopen (not section-4) formulas: {len(op)}")
for tag, name in (("c", "canonical"), ("a", "alt")):
    row = {g: 0 for g in GATES}
    row_nr = {g: 0 for g in GATES}
    for r in op:
        g = r[tag]["ff"] or "none"
        row[g] += 1
        nr = r[tag].get("noref")
        g2 = g if nr is None else (nr[0] or "none")
        row_nr[g2] += 1
    P(f"first failing gate, {name}:              " + ", ".join(f"{g} {n}" for g, n in row.items() if n))
    P(f"  the same with the REF-LAYOUT rows off: " + ", ".join(f"{g} {n}" for g, n in row_nr.items() if n))
dis = sum(1 for r in op if (r["c"]["ff"] != r["a"]["ff"]))
P(f"formulas whose first failing gate differs between the footings: {dis}")

P("\n=== kill map: family x first failing gate (canonical; alt in brackets where it differs) ===")
fam = {}
for r in op:
    d = fam.setdefault(r["fam"], dict(n=0, c={}, a={}, cls={}, nr={}))
    d["n"] += 1
    d["cls"][cls(r)] = d["cls"].get(cls(r), 0) + 1
    for tag in ("c", "a"):
        g = r[tag]["ff"] or "none"
        d[tag][g] = d[tag].get(g, 0) + 1
    nr = r["c"].get("noref")
    g2 = (r["c"]["ff"] or "none") if nr is None else (nr[0] or "none")
    d["nr"][g2] = d["nr"].get(g2, 0) + 1


def arity(name):
    return len(name.split())


for name in sorted(fam, key=lambda k: (arity(k), k)):
    d = fam[name]
    if arity(name) > 2:
        continue
    cs = ", ".join(f"{g} {d['c'][g]}" for g in GATES if g in d["c"])
    as_ = "" if d["c"] == d["a"] else "  [alt: " + ", ".join(f"{g} {d['a'][g]}" for g in GATES if g in d["a"]) + "]"
    nrs = "" if d["nr"] == d["c"] else "  {REF off: " + ", ".join(f"{g} {d['nr'][g]}" for g in GATES if g in d["nr"]) + "}"
    P(f"{name:16s} n {d['n']:4d} | {cs}{as_}{nrs} | {d['cls']}")

P("\n=== arity 3 and crossover families, pooled by outcome ===")
pool = {}
for name, d in fam.items():
    if arity(name) <= 2:
        continue
    for g, n in d["c"].items():
        pool[g] = pool.get(g, 0) + n
P(", ".join(f"{g} {pool[g]}" for g in GATES if g in pool))
alive3 = {name: d for name, d in fam.items() if arity(name) > 2 and ("PARTIAL" in d["cls"] or "SURVIVOR" in d["cls"])}
for name in sorted(alive3):
    P(f"  {name}: {alive3[name]['cls']}")

P("\n=== which single quantity decides: share of open formulas containing it, by first failing gate (canonical) ===")
for p in ["Pi", "rb", "db", "ts", "No", "eps"]:
    row = {}
    for r in op:
        if any(tok.startswith(p + "^") for tok in r["key"].split()):
            sgn = "-" if f"{p}^-" in r["key"] else "+"
            g = r["c"]["ff"] or "none"
            row.setdefault(sgn, {}).setdefault(g, 0)
            row[sgn][g] += 1
    for sgn in ("+", "-"):
        if sgn in row:
            P(f"{p}{sgn}: " + ", ".join(f"{g} {row[sgn][g]}" for g in GATES if g in row[sgn]))

P("\n=== survivors (both footings) ===")
sv = [r for r in recs if cls(r) == "SURVIVOR"]
P(f"{len(sv)}")
fs = {}
for r in sv:
    fs.setdefault(r["fam"], []).append(r)
for name, v in sorted(fs.items(), key=lambda kv: -len(kv[1])):
    P(f"family {name}: {len(v)}")
    for r in sorted(v, key=lambda r: -min(r['c']['m'] or 0, r['a']['m'] or 0))[:6]:
        P(f"   {r['key']} {r['form']} [{r['origin']}] worst margin c {r['c']['m']} a {r['a']['m']}; best (mu x, bracket, log10 X_c) "
          f"c {r['c'].get('best')} a {r['a'].get('best')}; windows c {r['c']['window']['ranges']} a {r['a']['window']['ranges']}; "
          f"not gated {r['c'].get('notg')}; REF off c {r['c'].get('noref')}")

P("\n=== partials (both footings at least PARTIAL, not both SURVIVOR) ===")
pt = [r for r in recs if cls(r) == "PARTIAL"]
fp = {}
for r in pt:
    fp.setdefault(r["fam"], []).append(r)
for name, v in sorted(fp.items(), key=lambda kv: -len(kv[1])):
    frag = sum(1 for r in v if any("FRAGILE" in x for x in r["c"].get("flags", [])))
    nd = sum(1 for r in v if "NOT DECIDED" in r["c"]["label"])
    mixed = sum(1 for r in v if r["c"]["label"] != r["a"]["label"])
    cal = sorted(set(r.get("calib") for r in v if r.get("calib")))
    P(f"family {name}: {len(v)} (FRAGILE {frag}; NOT DECIDED {nd}; labels differ by footing {mixed}; calibration keys {cal})")
    for r in v[:3]:
        P(f"   {r['key']} {r['form']} [{r['origin']}] c: {r['c']['label']} {r['c'].get('flags', '')} window {r['c']['window']['ranges'][:2]} | "
          f"a: {r['a']['label']} window {r['a']['window']['ranges'][:2]}")

P("\n=== one footing only (no gated row fails on one footing, fails on the other) ===")
one = [r for r in op if (r["c"]["ff"] is None) != (r["a"]["ff"] is None) and not r["c"]["label"].startswith("ILL")]
P(f"{len(one)}")
for r in one[:12]:
    P(f"   {r['key']} {r['form']}: c {r['c']['label']} [{r['c']['m']}] | a {r['a']['label']} [{r['a']['m']}]")

P("\n=== section-4 keys: what the numeric gates read (concordance, reported only) ===")
for k, v in S["s4_concordance"].items():
    P(f"{k}: n {v['n']}; no gated row fails on both footings {v['numeric_no_fail_both']}; first failing gate (canonical) {v['gates_c']}")
s4ok = [r for r in recs if "s4" in r and r["c"]["ff"] is None and r["a"]["ff"] is None and not r["c"]["label"].startswith("ILL")]
ex = {}
for r in s4ok:
    ex.setdefault(r["fam"], []).append(r)
for name, v in sorted(ex.items(), key=lambda kv: -len(kv[1]))[:14]:
    P(f"   {name}: {len(v)} e.g. {v[0]['key']} {v[0]['form']} -> {v[0]['c']['label']}")

P("\n=== shuffled-gate null ===")
for k, v in S["null"].items():
    P(f"{k}: real assignment {v['real']}; other 89: mean {v['shuffled_mean']:.2f}, median {v['shuffled_median']}, max {v['shuffled_max']}, "
      f"nonzero {v['shuffled_nonzero']}; rank of real {v['rank_of_real']} of {v['n_assignments']}")
    top = sorted(zip(v["counts"], [" ".join(a) for a in S["assignments"]]), reverse=True)[:6]
    P("   largest counts (early seed web forest KiDS RC100): " + "; ".join(f"{n}: {a}" for n, a in top))

P("\n=== dead families (every member fails) ===")
P(f"{S['n_dead_families']} of {S['n_families']} families")
P("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
open(HERE / "report.out", "w").write("\n".join(OUT) + "\n")
