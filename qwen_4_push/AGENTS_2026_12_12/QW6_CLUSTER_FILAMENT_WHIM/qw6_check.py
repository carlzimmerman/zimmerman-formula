#!/usr/bin/env python3
"""QW6_CLUSTER_FILAMENT_WHIM checker: recomputes every word and every key-table entry from the results JSON
and grades the twins (must fail on content) and controls (must pass).
  python3 -I -B qw6_check.py
Writes qw6_check.out.  Exit 0 iff 0 mismatches, every twin rejected and every control passing.
Adopts nothing; changes no gate word.  kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import json, math, os, sys
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
FEET = ("canonical", "alt"); HH = ("h0672", "h0686")
KEY4 = ("G-MID-b", "G-OUT-all", "G-MID-T1")
LOG = []
def P(*a): s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
R = json.load(open(os.path.join(HERE, "QW6_CLUSTER_FILAMENT_WHIM_results.json")))
G = json.load(open(os.path.join(HERE, "qw6_geom.json")))
bad = []; nchk = 0
def ck(name, ok, detail=""):
    global nchk; nchk += 1
    if not ok: bad.append(name)
    P(f"  {'PASS' if ok else 'FAIL'}  {name}" + (f"   [{detail}]" if detail else ""))

P("QW6_CLUSTER_FILAMENT_WHIM checker: every word and key entry recomputed from the results JSON.")
# ---------------------------------------------------------------- the base and B_req
REQ = R["escapes"]["a"]["B_req"]
for ft in FEET:
    for h in HH:
        v = REQ[f"{ft}|{h}"]
        ck(f"B_req {ft} {h}", abs((v["meas"] - 2 * v["s"]) / v["pred"] - v["B_req"]) <= 1e-12, f"{(v['meas']-2*v['s'])/v['pred']:.6f}")
        ck(f"base row fails {ft} {h}", v["Z"] > 2, f"Z {v['Z']:+.4f}")
# the four keys at base
a = R["escapes"]["a"]
for ft in FEET:
    for k in KEY4:
        for h in HH:
            ck(f"base key {k} {ft} {h}", abs(a["keys"][ft]["keys4"][k][h]) <= 2, f"{a['keys'][ft]['keys4'][k][h]:+.3f}")
    x = a["keys"][ft]["xcop"]
    ck(f"base X-COP {ft}", abs(x["mean"]) <= 0.05 and x["rms"] <= 0.10, f"mean {x['mean']:+.4f} rms {x['rms']:.4f}")

# ---------------------------------------------------------------- escape (a): the geometry number decides
geo = R["escapes"]["a"]["geometry"]
Breq = max(v["B_req"] for v in REQ.values())
ck("(a) B(mu=1,q=1.667) < B_req", geo["B_mu1_q1p667_can"] < Breq, f"{geo['B_mu1_q1p667_can']:.4f} < {Breq:.4f}")
ck("(a) word", R["escapes"]["a"]["word"].startswith("FAIL"), R["escapes"]["a"]["word"])
for ft in FEET:
    for h in HH:
        ck(f"(a) M3 {ft} {h} stays > 2", abs(R["escapes"]["a"]["row"][ft]["M3"][h]) > 2, f"{R['escapes']['a']['row'][ft]['M3'][h]:+.2f}")

# ---------------------------------------------------------------- escapes (b)/(c): the words follow from the cells
for t in ("b", "c"):
    E = R["escapes"][t]
    if E.get("row") is None:
        ck(f"({t}) present", False, E.get("word", "NOT RUN")); continue
    r_ok = all(E["row"][ft]["pass_"] for ft in FEET); k_ok = all(E["keys"][ft]["hold"] for ft in FEET)
    exp = "ESCAPE" if (r_ok and k_ok) else ("PARTIAL" if r_ok else "FAIL")
    ck(f"({t}) word follows", E["word"].startswith(exp), f"{E['word']} (row {r_ok}, keys {k_ok})")
    for ft in FEET:
        for h in HH:
            ck(f"({t}) M3 row computed {ft} {h}", E["row"][ft]["M3"][h] == E["M15"][ft][h]["G-OUT-M3"],
               f"{E['row'][ft]['M3'][h]:+.3f}")
        for k in KEY4:
            for h in HH:
                ck(f"({t}) key {k} {ft} {h} table", E["keys"][ft]["keys4"][k][h] == E["M15"][ft][h][k], f"{E['keys'][ft]['keys4'][k][h]:+.3f}")

# ---------------------------------------------------------------- the lane word
V = R["verdict"]["word"]
rows = R["verdict"]["rows_ok"]; keys = R["verdict"]["keys_ok"]
if V.startswith("ESCAPE"):
    ok = R["escapes"]["a"]["word"].startswith("ESCAPE") or any(rows[t] and keys[t] for t in ("b", "c"))
elif V.startswith("PARTIAL"):
    ok = (not R["escapes"]["a"]["word"].startswith("ESCAPE")) and any(rows.values())
else:
    ok = (not any(rows.values())) and R["escapes"]["a"]["word"].startswith("FAIL")
ck("lane word follows", ok, V)

# ---------------------------------------------------------------- twins and controls
T = os.path.join(HERE, "twins"); TC = os.path.join(T, "controls")
nrej = 0; ntot = 0
for f in sorted(os.listdir(T)):
    if not f.endswith(".json"): continue
    ntot += 1; tw = json.load(open(os.path.join(T, f)))
    claim = tw.get("claim")
    if tw["escape"] == "a":
        q, mu = tw.get("q"), tw.get("mu")
        rejected = (abs(q - 1.0) < 1e-12 and abs(mu - 1.0) < 1e-12
                    and all(abs(tw["row"][ft][h]) > 2 for ft in FEET for h in HH))
        why = "q=1 mu=1 is the spherical limit: its row is the base (+4.41/+4.07)"
    elif tw["escape"] == "b":
        rejected = all(abs(tw["row"][ft][h] - REQ[f"{ft}|{h}"]["Z"]) <= 1.0 for ft in FEET for h in HH)
        why = "f_miss = 0 reproduces the base row -> no escape"
    else:
        rejected = abs(tw["amount_over_Crec"] - 1.0) > 0.05
        why = f"the held amount is {tw['amount_over_Crec']:.3g} C_rec, not counted once"
    nrej += int(bool(rejected))
    P(f"  TWIN {f}: claimed {claim}; rejected on content: {'YES' if rejected else 'NO'} ({why})")
ck(f"twins rejected {nrej}/{ntot}", nrej == ntot and ntot == 3, f"{nrej}/{ntot}")
nc = 0; nct = 0
for f in sorted(os.listdir(TC)):
    if not f.endswith(".json"): continue
    nct += 1; ct = json.load(open(os.path.join(TC, f)))
    if ct["control"] == "C1_alpha0":
        okc = (abs(ct["base_row"]["canonical"]["h0672"] - 4.408134) <= 1e-3
               and abs(ct["base_row"]["canonical"]["h0686"] - 4.073681) <= 1e-3
               and abs(ct["base_xcop"]["canonical"]["mean"] - 0.0129) <= 1e-4
               and abs(ct["base_xcop"]["canonical"]["rms"] - 0.0750) <= 1e-4)
        okc = okc and all(abs(v) <= 2 for ft in FEET for k in ("G-MID-b", "G-OUT-all", "G-MID-T1")
                          for v in ct["base_four_keys"][ft][k].values())
        P(f"  CONTROL {f}: alpha=0 endpoint reproduced: {'PASS' if okc else 'FAIL'} "
          f"(M3 {ct['base_row']['canonical']['h0672']:+.6f}/{ct['base_row']['canonical']['h0686']:+.6f})")
    else:
        okc = bool(ct["spherical"]["pass_"] and ct["total_mass"]["pass_"] and ct["scale"]["pass_"])
        P(f"  CONTROL {f}: geometry controls: {'PASS' if okc else 'FAIL'}")
    nc += int(okc)
ck(f"controls pass {nc}/{nct}", nc == nct and nct == 2, f"{nc}/{nct}")

nf = len(bad)
P(f"\nCHECKER: {nchk - nf}/{nchk} checks PASS, {nf} FAIL" + ("" if nf == 0 else f": {bad}"))
P("CHECKER PASS" if nf == 0 else "CHECKER FAIL")
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
open(os.path.join(HERE, "qw6_check.out"), "w").write("\n".join(LOG) + "\n")
sys.exit(0 if nf == 0 else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
