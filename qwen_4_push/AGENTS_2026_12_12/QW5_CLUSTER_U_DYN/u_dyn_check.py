#!/usr/bin/env python3
"""QW5_CLUSTER_U_DYN independent checker (FROZEN_CRITERIA.md bd27f3caa5, section 6).
Recomputes every frozen word and every key-table entry from the numbers stored in a results JSON, and exits 0
only if the stored claims agree with the recomputation.  Twins must exit 1; controls must exit 0.
  python3 -I -B u_dyn_check.py [results.json]
Information only; adopts nothing; changes no gate word.
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
P = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "QW5_CLUSTER_U_DYN_results.json")
R = json.load(open(P))
FEET = ("canonical", "alt"); HH = ("h0672", "h0686")
KEYZ = ("G-MID-b", "G-OUT-all", "G-MID-T1"); KEY4 = ("G-MID-b", "G-OUT-all", "X-COP", "G-MID-T1")
GRID = [(k, v) for k, v in R["alpha_grid"].items()]
bad = []
def need(cond, msg):
    print(("PASS " if cond else "FAIL ") + msg); (None if cond else bad.append(msg))

# ---- 1. completeness of the key table (T2 fires here)
for nm, a in GRID:
    row = R["key_table"].get(nm)
    need(row is not None, f"key_table has job {nm}")
    if row is None: continue
    for ft in FEET:
        F = row["footings"].get(ft)
        need(F is not None, f"key_table {nm}|{ft} present")
        if F is None: continue
        for k in KEY4:
            if k == "X-COP":
                need("xcop" in F and "mean" in F["xcop"] and "rms" in F["xcop"], f"key_table {nm}|{ft} has X-COP mean/rms")
            else:
                need(k in F["key_values"] and len(F["key_values"][k]) == 2, f"key_table {nm}|{ft} has {k} in both h cells")

# ---- 2. recompute keys4_hold and the four-key word
def ipass(F): return all(abs(F["key_values"][k][i]) <= 2 for k in KEYZ for i in (0, 1))
def xpass(F): return abs(F["xcop"]["mean"]) <= 0.05 and F["xcop"]["rms"] <= 0.10
for nm, a in GRID:
    row = R["key_table"].get(nm)
    if row is None: continue
    for ft in FEET:
        F = row["footings"].get(ft)
        if F is None: continue
        h4 = bool(ipass(F) and xpass(F))
        need(h4 == F["keys4_hold"], f"keys4_hold recomputed {nm}|{ft} = {h4} (stored {F['keys4_hold']})")
        rl = all(abs(F["M3"][i]) <= 2 for i in (0, 1))
        need(rl == F["row_passes_line"], f"row_passes_line recomputed {nm}|{ft} = {rl} (stored {F['row_passes_line']})")
REQ = {}; HOLD = {}
for ft in FEET:
    ok = [(a, R["key_table"][nm]["footings"][ft]["row_passes_line"]) for nm, a in GRID if nm in R["key_table"]]
    hk = [(a, R["key_table"][nm]["footings"][ft]["keys4_hold"]) for nm, a in GRID if nm in R["key_table"]]
    REQ[ft] = min([a for a, o in ok if o]) if any(o for _, o in ok) else None
    HOLD[ft] = max([a for a, h in hk if h]) if any(h for _, h in hk) else None
    need(abs((REQ[ft] if REQ[ft] is not None else -1) - (R["frontier"][ft]["alpha_req"] if R["frontier"][ft]["alpha_req"] is not None else -1)) <= 1e-12,
         f"alpha_req recomputed {ft} = {REQ[ft]} (stored {R['frontier'][ft]['alpha_req']})")
    need(abs((HOLD[ft] if HOLD[ft] is not None else -1) - (R["frontier"][ft]["alpha_hold"] if R["frontier"][ft]["alpha_hold"] is not None else -1)) <= 1e-12,
         f"alpha_hold recomputed {ft} = {HOLD[ft]} (stored {R['frontier'][ft]['alpha_hold']})")
dis = [ft for ft in FEET if REQ[ft] is not None and (HOLD[ft] is None or REQ[ft] > HOLD[ft])]
both = [ft for ft in FEET if REQ[ft] is not None and HOLD[ft] is not None and REQ[ft] <= HOLD[ft]]
if dis: WK = "FOUR KEYS CANNOT HOLD WITH THE ROW"
elif len(both) == 2: WK = "FOUR KEYS CAN HOLD AT alpha IN [" + ", ".join(f"{ft}: [{REQ[ft]}, {HOLD[ft]}]" for ft in FEET) + "]"
else: WK = "NOT DECIDED"
need(R["words"]["W-keys"]["word"] == WK or R["words"]["W-keys"]["word"].startswith(WK), f"W-keys stored == recomputed ({WK})")

# ---- 3. the criterion rows
rows = R["criterion"]["rows"]
for r in rows:
    need(abs((1 - r["b_Crs_median"]) - r["c_annulus_median"]) <= 1e-12, f"criterion {r['profile']}|{r['footing']} (c) = 1-(b)")
    need(r["b_pass"] == (r["b_Crs_median"] >= 0.95 and r["b_min"] >= 0.95), f"criterion {r['profile']}|{r['footing']} b_pass recomputed")
    need(r["c_pass"] == (r["c_annulus_median"] <= 0.05), f"criterion {r['profile']}|{r['footing']} c_pass recomputed")
    need(r["d_pass"] == (abs(r["d_max"]) <= 0.10), f"criterion {r['profile']}|{r['footing']} d_pass recomputed")
u_rows = [r for r in rows if r["profile"] == "U"]
need(len(u_rows) == 2, "criterion has the U row on both footings")
need(all(r["b_pass"] and r["c_pass"] and r["e_nonneg"] and r["d_pass"] for r in u_rows), "criterion U row passes (a-e) on both footings")
inv = [r for r in rows if r["profile"].startswith("invert")]
need(len(inv) == 2 and all(not r["e_nonneg"] and not r["d_pass"] for r in inv), "criterion invert-U twin fails (e) and (d) on both footings")
crit_pass = any((r["profile"] not in ("U",) and not r["profile"].startswith("invert")) and r["e_nonneg"] and r["b_pass"] and r["c_pass"] and r["d_pass"] for r in rows)
need(crit_pass == bool(R["criterion"].get("crit_pass_mechanism")), f"crit_pass_mechanism stored == recomputed ({crit_pass})")

# ---- 4. the mechanism word recomputed
K2 = all(R["checks"].get("scan|" + k, {}).get("pass_") for k in ("K2_n_runs_144", "K2_word|canonical", "K2_word|alt",
                                                                  "K2b_rerun|canonical", "K2b_rerun|alt"))
req_med = R["requirement"]["median"]
def cmp_lt(x, y):
    return (x is not None) and (y is not None) and (x < y)
ob = all([req_med.get("kids|canonical", {}).get("f_need", 0) > 1.0,
          req_med.get("kids|alt", {}).get("f_need", 0) > 1.0,
          (req_med.get("kids|canonical", {}).get("edge_logslope_max") or 1) < 0.0,
          (req_med.get("kids|alt", {}).get("edge_logslope_max") or 1) < 0.0,
          cmp_lt(R["frontier"]["canonical"]["max_min_alpha_scan"], REQ["canonical"]),
          cmp_lt(R["frontier"]["alt"]["max_min_alpha_scan"], REQ["alt"])])
WM = "DYNAMICS FOUND" if crit_pass else ("NO-GO (scoped)" if (K2 and ob and dis) else "OPEN")
need(R["words"]["W-mech"]["word"] == WM, f"W-mech stored == recomputed ({WM})")
need(R["words"]["W-mech"]["K2pass"] == K2, "W-mech K2pass flag == recomputed")
need(R["words"]["W-mech"]["obstruction"] == ob, "W-mech obstruction flag == recomputed")

# ---- 5. the scan word (T3 fires here)
sc = R["words"]["W-scan"]
need(sc["can"] == "FALLS SHORT" and sc["alt"] == "FALLS SHORT", "scan words FALLS SHORT (both footings)")
need(sc["word"] == ("FALLS SHORT reproduced" if sc["can"] == "FALLS SHORT" and sc["alt"] == "FALLS SHORT" else "NOT REPRODUCED"),
     f"W-scan stored == recomputed")
need(R["words"]["W-scan"].get("word") == "FALLS SHORT reproduced", "W-scan claims the reproduction (not a forced reach)")

# ---- 6. every check passes
for k, v in R["checks"].items():
    need(bool(v.get("pass_")), f"check {k} pass_")
nf = sum(1 for c in R["checks"].values() if not c.get("pass_"))
print(f"\n{nf} failing stored checks; {len(bad)} checker mismatches")
print("CHECKER " + ("PASS" if not bad else "FAIL"))
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if not bad else 1)
