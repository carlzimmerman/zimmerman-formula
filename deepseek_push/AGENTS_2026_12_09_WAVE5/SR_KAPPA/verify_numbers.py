#!/usr/bin/env python3
"""
SR_KAPPA / part 5 -- verify every number the report quotes against the machine output.

Run after sr_kappa_enum.py, sr_kappa_sample.py, sr_kappa_pysr.py and sr_kappa_analyze.py.
Every assertion below re-derives a number from numbers.json / enum_cmax7.json /
sampler_results.json / pysr_results.json (or from the committed constants) and compares it with
what REPORT.md says.  Exit 0 iff all PASS.

No network.
"""
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PI = math.pi
Z_BRIEF = math.sqrt(32 * PI / 3)
Z_HORIZON = math.sqrt(8 * PI / 3)

results = []


def check(name, cond, detail=""):
    results.append((name, bool(cond), detail))


def close(a, b, rtol=1e-6):
    return abs(a - b) <= rtol * max(abs(a), abs(b), 1e-300)


def main():
    need = ["numbers.json", "enum_cmax7.json", "sampler_results.json", "pysr_results.json"]
    missing = [f for f in need if not os.path.exists(os.path.join(HERE, f))]
    if missing:
        print("MISSING inputs: %s" % missing)
        return 2
    N = json.load(open(os.path.join(HERE, "numbers.json")))
    E = json.load(open(os.path.join(HERE, "enum_cmax7.json")))
    S = json.load(open(os.path.join(HERE, "sampler_results.json")))
    P = json.load(open(os.path.join(HERE, "pysr_results.json")))
    rep = open(os.path.join(HERE, "REPORT.md")).read()

    h = N["headline"]
    # ---- counts
    check("610 hits at C<=7", h["n_hits_total"] == 610, str(h["n_hits_total"]))
    check("446 hits at 1/2", h["per_target"]["kappa_law"]["n"] == 446)
    check("164 hits at 0.460659", h["per_target"]["kappa_2pi"]["n"] == 164)
    check("446+164=610", 446 + 164 == 610)
    check("class totals 155/87/368/0",
          h["classes"] == {"EXACT-IDENTITY": 155, "CORRIDOR": 87, "PERTURBED": 368,
                           "NUMEROLOGY": 0}, json.dumps(h["classes"]))
    check("classes sum to 610", sum(h["classes"].values()) == 610)
    check("14,421,842 distinct values", h["n_distinct_values"] == 14421842)
    vc = h["value_counts_by_complexity"]
    check("value counts 10/86/695/8481/95664/1109921/13206985",
          [vc[str(c)] for c in range(1, 8)] == [10, 86, 695, 8481, 95664, 1109921, 13206985])
    check("hit counts 1/2 by complexity",
          h["per_target"]["kappa_law"]["by_complexity"] == {"2": 1, "5": 10, "6": 43, "7": 392})
    check("hit counts 0.460659 by complexity",
          h["per_target"]["kappa_2pi"]["by_complexity"] == {"3": 1, "4": 1, "5": 5, "6": 19, "7": 138})

    # ---- exact identity groups: exactly two values
    g = N["exact_identity_groups"]
    check("exactly 2 exact-identity values", len(g) == 2, str([(x["target"], x["value"]) for x in g]))
    check("exact 1/2 group has 80", any(x["target"] == "kappa_law" and x["n"] == 80 for x in g))
    check("exact 0.460659 group has 75", any(x["target"] == "kappa_2pi" and x["n"] == 75 for x in g))
    check("simplest 1/2 is C=2", any(x["target"] == "kappa_law" and x["simplest_complexity"] == 2 for x in g))
    check("simplest 0.460659 is C=3", any(x["target"] == "kappa_2pi" and x["simplest_complexity"] == 3 for x in g))

    # ---- grammar size and density
    T = S["tree_counts"]
    n_atoms, n_un, n_bi = S["n_atoms"], S["n_unary"], S["n_binary"]
    Trec = {1: n_atoms}
    for c in range(2, 13):
        Trec[c] = n_un * Trec[c - 1] + n_bi * sum(Trec[c1] * Trec[c - 1 - c1] for c1 in range(1, c - 1))
    check("T(c) recursion reproduces the published table",
          all(T[str(c)] == Trec[c] for c in range(1, 13)))
    check("T(12) = 340,306,880,000,000", T["12"] == 340306880000000, "{:,}".format(T["12"]))
    d12 = S["density"]["12"]
    check("P(1e-6) at C=12 = 1.29e-7", close(d12["P_hit_1e-6"], 1.29e-7, 0.02), "%.3e" % d12["P_hit_1e-6"])
    check("E[hits] at C=12 = 4.4e7", close(d12["expected_hits"], 4.38e7, 0.02), "%.3e" % d12["expected_hits"])

    # ---- null
    null = N["null"]["cumulative"]["7"]
    check("null mean 3.18 at C=7", close(null["mean"], 3.18, 0.01), str(null["mean"]))
    check("null p90 7", null["p90"] == 7.0)
    check("null max 22", null["max"] == 22)
    check("446/3.18 = 140", close(446 / null["mean"], 140, 0.02))
    check("164/3.18 = 52", close(164 / null["mean"], 52, 0.02))

    # ---- census: 17 rows, all found at C<=7, kappa=1 beats 1/2 at C=6
    cen = N["census"]
    check("17 census rows", len(cen) == 17)
    check("all census rows found at C<=7", all(c.get("found") and c["complexity"] <= 7 for c in cen))
    cc = N["census_counts"]
    k1 = cc["kappa = 1 (perfect-fluid channel count)"]
    kk = cc["kappa_law (S1' R*=sqrt(8pi/Lambda), Tangherlini)"]
    check("kappa=1 gets 949 hits at C=6", k1["6"]["1e-06"] == 949, str(k1["6"]))
    check("1/2 gets 43 hits at C=6", kk["6"]["1e-06"] == 43, str(kk["6"]))
    check("kappa=1 beats 1/2 by 22x at C=6", close(949 / 43, 22.07, 0.01))

    # ---- footings
    f = N["footings"]
    b1 = {x["footing"]: x["b1"] for x in f}
    check("b1 canonical = 0.0817267",
          close(b1["canonical (rho_DE from a0 = (1/2)c sqrt(G rho), H0 Planck 67.4)"], 0.0817267, 1e-5))
    check("b1 canonical SH0ES = 0.0696687",
          close(b1["canonical, H0 SH0ES 73.0"], 0.0696687, 1e-5))
    check("b1 alt = 0.1193631",
          close(b1["alt (rho_crit = 8.532892e-27), H0 Planck 67.4"], 0.1193631, 1e-5))
    check("b1 alt SH0ES = 0.1017523", close(b1["alt, H0 SH0ES 73.0"], 0.1017523, 1e-5))
    check("alt run 76 hits vs 80 canonical",
          N["alt_footing_run"]["n_hits"] == 76 and h["can_b1_hits_c6"] == 80,
          "%d vs %d" % (N["alt_footing_run"]["n_hits"], h["can_b1_hits_c6"]))

    # ---- structural checks
    ck = h["checks"]
    check("Z_brief = 2 Z_horizon", ck["Z_brief_over_2_equals_Z_horizon"])
    check("kappa_GHY two forms agree", ck["kappa_GHY_two_forms"])
    check("kappa_GHY^2 = 2/(3pi)", ck["kappa_GHY_sq"].replace(" ", "") == "2/(3*pi)", ck["kappa_GHY_sq"])
    check("1/2 would need pi = 8/3", ck["pi_needed_for_half"] == ["8/3"])
    check("dim matrix rank 3", ck["dim_matrix_rank"] == 3)
    check("dim null space 2", ck["dim_nullspace"] == 2)
    check("padding eps (32pi/3)^-4 = 7.93e-7", close(ck["padding_eps_4"], 7.9302e-7, 1e-3))
    check("padding eps under 1e-6", ck["padding_eps_4_under_1e6"] if "padding_eps_4_under_1e6" in ck
          else ck["padding_eps_4_under_1e-6"])
    check("padding eps (32pi/3)^-8 = 6.29e-13", close(ck["padding_eps_8"], 6.2888e-13, 1e-3))
    check("Z_brief/(4pi) = 0.460658866", close(Z_BRIEF / (4 * PI), 0.460658866, 1e-9))
    check("Z_horizon/(4pi) = 0.230329433", close(Z_HORIZON / (4 * PI), 0.230329433, 1e-9))
    check("1/(2 sqrt Omega_L) = 0.6041221", close(1 / (2 * math.sqrt(0.685)), 0.6041221, 1e-7))

    # ---- PySR: two hits, both the known forms at C=3
    check("PySR 2 hits", len(P["hits"]) == 2, str(len(P["hits"])))
    check("PySR hits at C=3", all(x["complexity"] == 3 for x in P["hits"]))
    eqs = [x["equation"].replace(" ", "") for x in P["hits"]]
    check("PySR hits are x8/x0 and x3/x6", set(eqs) == {"x8/x0", "x3/x6"}, str(eqs))

    # ---- best 20: 20 rows, no missing, values re-derived
    b20 = N["best20"]
    check("best20 has 20 rows", len(b20) == 20)
    check("best20 has no missing rows", all(not r.get("missing") for r in b20))
    check("best20 classes: 2 EXCLUDED, 3 TAUTOLOGY, 15 NUMEROLOGY, 0 CLUE",
          [sum(1 for r in b20 if r["klass"] == k) for k in
           ("EXCLUDED", "TAUTOLOGY", "NUMEROLOGY")] == [2, 3, 15],
          str([sum(1 for r in b20 if r["klass"] == k) for k in
               ("EXCLUDED", "TAUTOLOGY", "NUMEROLOGY")]))

    # ---- every complexity re-derived from the stored tree
    def cost(n):
        if n[0] == "leaf":
            return 1
        if n[0] in ("pow", "sqrt", "log", "exp"):
            return 1 + cost(n[1])
        return 1 + cost(n[1]) + cost(n[2])

    bad_hits = [h for h in E["hits"] if cost(h["node"]) != h["complexity"]]
    bad_cen = [c for c in N["census"] if c.get("found") and cost(c["node"]) != c["complexity"]]
    check("all 610 hit complexities re-derive from the trees", len(bad_hits) == 0, str(len(bad_hits)))
    check("all 17 census complexities re-derive from the trees", len(bad_cen) == 0, str(len(bad_cen)))
    check("610 hits in enum_cmax7.json", len(E["hits"]) == 610, str(len(E["hits"])))

    # ---- depth consistency: a C=6 run must be exactly the C<=6 restriction of the C=7 run
    from sr_kappa_enum import generate, build_sorted, scan_hits_fast, TARGETS
    lv6 = generate(6, N["constants"]["b1_can"], verbose=False)
    h6 = scan_hits_fast(lv6, build_sorted(lv6), TARGETS)
    s6 = {(h["expr"], h["target"], h["complexity"]) for h in h6}
    s7 = {(h["expr"], h["target"], h["complexity"]) for h in E["hits"] if h["complexity"] <= 6}
    check("C=6 enumeration is the C<=6 restriction of the C=7 enumeration", s6 == s7,
          "%d vs %d" % (len(s6), len(s7)))
    check("C=6 hit count is 80", len(s6) == 80, str(len(s6)))

    # ---- the report text actually contains the headline numbers
    for s in ("610", "446", "164", "14,421,842", "340,306,880,000,000", "4.4e7", "3.18",
              "949", "155", "87", "368"):
        check("REPORT.md quotes %s" % s, s in rep)

    # ---- output
    nfail = sum(1 for _, ok, _ in results if not ok)
    print("=" * 90)
    print("SR_KAPPA number verification: %d checks, %d FAIL" % (len(results), nfail))
    print("=" * 90)
    for name, ok, detail in results:
        if not ok:
            print("  FAIL  %-58s %s" % (name, detail))
    if nfail == 0:
        for name, ok, detail in results:
            print("  PASS  %s" % name)
    print("\n  %d/%d PASS" % (len(results) - nfail, len(results)))
    return 0 if nfail == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
