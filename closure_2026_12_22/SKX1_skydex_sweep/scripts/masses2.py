"""Companion mass from Gaia's own orbit size, period and parallax, with the star mass each page states (dark companion). Periods parsed with thousands separators."""
import collections, importlib.util, json, math, re, sys
W = sys.argv[1]; spec = importlib.util.spec_from_file_location("m", W + "/tools/masses.py"); sys.argv = ["m", W]; m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
num = lambda s: float(s.replace(",", "").rstrip(".")); C = collections.Counter(); out = []; per = []
ex = collections.Counter(); has = 0
for sid, L in m.O.items():
    for s in L:
        if s["semi_major_axis"] not in ("", None): has += 1
print("orbits with a size:", has)
for r in m.rows:
    if r["where"] != "page" or r["withdrawn"] or r["slug"] not in m.ids or len(m.ids[r["slug"]]) > 2: continue
    t = m.one(r["short_description"]) + " | " + m.one(r["claim"]) + " | " + m.one(r["body"])[:6000]; sol = [(i, s) for i in map(str, m.ids[r["slug"]]) for s in m.O.get(i, []) if s["period"]]
    if not sol: continue
    P = [num(x) for x in re.findall(r"(\d[\d,]*\.?\d*)\s*(?:±|\+/-|\\pm)?\s*[\d.]*\s*(?:-| |\\,|\\;)*(?:\\?(?:text|mathrm)?\{?\s*)?d(?:ays?)?\b", t) if num(x) > 0] + [num(x) * 365.25 for x in re.findall(r"(\d[\d.]*)[- ]?(?:yr|year)", t)]
    if not P: C["no period in the text"] += 1; continue
    d, i, s = min(((min(abs(p / m.fl(s["period"]) - 1) for p in P), i, s) for i, s in sol), key=lambda x: x[0]); C["period of Gaia's table found in the text (1%)" if d < 0.01 else "Gaia's period not in the text"] += 1
    if d >= 0.01: per.append((r["slug"], s["solution_type"], round(m.fl(s["period"]), 1), round(d, 3)))
    pl = m.fl(m.src.get(i, {}).get("parallax", "")); a = m.fl(s["semi_major_axis"]); inc = m.fl(s["inclination"])
    if not (a == a and pl == pl and pl > 0): continue
    f = (a / pl) ** 3 / (m.fl(s["period"]) / 365.25) ** 2; M1 = re.search(r"M_?\{?(?:1|\\star|\*)\}?\s*(?:=|~|≈|\\approx|\\sim)\s*\$?([\d.]+)", t); M2 = re.search(r"M_?\{?2\}?\s*(?:=|~|≈|>=|>|\\approx|\\ge|\\sim)\s*\$?([\d.]+)", t); D2 = re.search(r"(?:dark|unseen|invisible)[^|]{0,40}?~?([\d.]+)\s*(?:M|solar)", t)
    if not M1 or not (M2 or D2): continue
    m1 = num(M1.group(1)); c = num((M2 or D2).group(1)); mine = m.m2(f, m1); out.append((abs(mine / c - 1) if c else 9, r["slug"], s["solution_type"], round(m.fl(s["period"]), 1), round(m1, 2), round(c, 2), round(mine, 2)))
print(dict(C)); print("masses recomputed:", len(out), "| within 10%:", sum(o[0] < .10 for o in out), "| within 25%:", sum(o[0] < .25 for o in out)); [print("  ", round(o[0], 2), *o[1:]) for o in sorted(out)]
print("Gaia's period not found:", *per[:40], sep="\n   ")
