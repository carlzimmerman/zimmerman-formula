#!/usr/bin/env python3
"""OPR5 addendum A1: the same join, same rules, with MGP1's pair row replaced by WGH1's (halo weight measured, 0.88 +- 0.13).
Nothing else changes. The ceiling is run at CLF2's voting galaxy (1e10 Msun) and, beside it, at 1e11 Msun."""
import copy, json, os
import opr5_join as J
D0 = json.load(open(os.path.join(J.HERE, "opr5_limits.json")))
G = [0, 0.5, 0.76, 0.95, 2, 3.5]                                   # WGH1 RESULT.md, table "Lane word"; graded to 3.5 only
W = {"canonical": [6.2, 6.2, 6.0, 5.95, 5.2, 4.4], "alt": [6.6, 6.5, 6.3, 6.1, 5.4, 4.5]}
R3 = {"canonical": [[0, 5.5], [0.95, 5.3], [2, 4.9]], "alt": [[0, 5.8], [0.95, 5.5], [2, 5.0]]}   # without the widest pairs, after the fact
CEIL = {"1e10, 10 %": (3.52, 3.35), "1e10, 5 %": (2.47, 2.35), "1e10, 20 %": (5.00, 4.77),
        "1e11, 5 %": (1.39, 1.32), "1e11, 10 %": (1.98, 1.89), "1e11, 20 %": (2.82, 2.69)}        # CLF2 RESULT.md:40-41
def data(pairs=True, ceil="1e10, 10 %"):
    D = copy.deepcopy(D0)
    for r in D["rows"]:
        if r["id"] == "MGP1" and pairs:
            # above 3.5 WGH1 graded nothing and the strain falls with mu_K (no slow fall: 2.0), so by section 3 the last word is NOT carried up
            top = [[3.5 + 1e-9, 2.0]]
            r["counts"] = {f: [list(x) for x in zip(G, W[f])] + top for f in W}; r.pop("fragile", None)
            r["three_rings"] = {f: R3[f] + [[2 + 1e-9, 2.0]] for f in R3}
        if r["id"] == "CEILING":
            r["allowed"] = {"canonical": [0, CEIL[ceil][0]], "alt": [0, CEIL[ceil][1]]}; r.pop("tolerance", None)
    return D
def line(name, D, f, **k):
    t, p, a, b = J.words(D, f, **k)
    print(f"  {name:44s} {t:30s} today, hard limits: {J.fmt(a['b_late']):22s} with strained: {J.fmt(b['b_late']):22s} constant: {J.fmt(a['a'])}")
    return t, p
ok = True
for f, old in (("canonical", "CANNOT TELL"), ("alt", "CANNOT TELL")):
    print(f"===== {f} =====")
    ok &= line("control: old pair row (must be the old result)", data(False), f)[0] == old
    print("  place:", line("A1, VOTES: WGH1, ceiling 1e10, 10 %", data(), f)[1])
    for c in list(CEIL)[1:]: line("WGH1, ceiling " + c, data(True, c), f)
    for c in ("1e10, 10 %", "1e11, 10 %"):
        line(f"WGH1 without the widest pairs, {c}", data(True, c), f, fragile="three_rings")
        line(f"without the pairs, {c}", data(True, c), f, drop=("MGP1",))
        line(f"without lone-galaxy lensing, {c}", data(True, c), f, drop=("KIDS_CAPPED",))
        line(f"without CLF4, {c}", data(True, c), f, drop=("CLF4_WHOLE", "CLF4_OUTSIDE"))
    line("without the ceiling", data(), f, drop=("CEILING",))
print("control", "PASS" if ok else "FAIL")
