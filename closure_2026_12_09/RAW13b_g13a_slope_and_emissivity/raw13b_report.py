#!/usr/bin/env python3
"""RAW13b report (RAW13b FROZEN_CRITERIA.md sections 2-3; jobs as RAW13 section 4): builds the grade jobs from raw13b_fit.json,
runs them through raw13b_grade.py (4 workers at most, nice 17, cached per tag), reads the word per footing, writes raw13b.json, raw13b.out,
RAW13b.lean and RAW13b_MUTATE.lean. Words PASSES / FRAGILE / FAILS / NOT EVALUABLE per footing. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import json, math, os, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); EMIS = os.environ.get("RAW13B_EMIS", "born"); SFX = "_apec" if EMIS == "apec" else ""; PFX = "APEC_" if EMIS == "apec" else ""
FJ = json.load(open(os.path.join(HERE, f"raw13b{SFX}_fit.json")))  # D7: RAW13B_EMIS=apec reads the APEC fit, writes raw13b_apec.*, cache tags APEC_*
HH = ("h0672", "h0686"); FEET = ("canonical", "alt"); FS = ("0.034", "0.0615"); SREF = 2.7774425603108597
OUT = []
def P(s): print(s, flush=True); OUT.append(s)
S = FJ["sweep"]; X = FJ["xcop"]; dX = X["central"]["d_X"]
def F_of(r): return [10 ** r[str(t)]["d"] if str(t) in r else 10 ** r[t]["d"] for t in (1, 2, 3)]
def g(r, t, k): return r[str(t)][k] if str(t) in r else r[t][k]
JOBS = {}
JOBS["K0"] = dict(F=[10 ** 0.005] * 3, s=SREF, XF=1.0)
c = S["central"]
JOBS["PRIMARY"] = dict(F=F_of(c), s=g(c, 3, "s"), XF=1.0)
JOBS["V1_our_d_slope2777"] = dict(F=[10 ** g(c, t, "d_s2777") for t in (1, 2, 3)], s=SREF, XF=1.0)
JOBS["V2_record_d_our_s"] = dict(F=[10 ** 0.005] * 3, s=g(c, 3, "s"), XF=1.0)
JOBS["V3_xcop_calibrated"] = dict(F=[10 ** (g(c, t, "d") - dX) for t in (1, 2, 3)], s=g(c, 3, "s"), XF=1.0)
JOBS["PRIMARY_d_minus_1sig"] = dict(F=[10 ** (g(c, t, "d") - (g(c, 3, "d_sig") if t == 3 else 0)) for t in (1, 2, 3)], s=g(c, 3, "s"), XF=1.0)
JOBS["PRIMARY_d_plus_1sig"] = dict(F=[10 ** (g(c, t, "d") + (g(c, 3, "d_sig") if t == 3 else 0)) for t in (1, 2, 3)], s=g(c, 3, "s"), XF=1.0)
JOBS["PRIMARY_s_minus_1sig"] = dict(F=F_of(c), s=max(1.0, g(c, 3, "s") - g(c, 3, "s_sig")), XF=1.0)
JOBS["PRIMARY_s_plus_1sig"] = dict(F=F_of(c), s=g(c, 3, "s") + g(c, 3, "s_sig"), XF=1.0)
for lab, r in S.items():
    if lab == "central": continue
    JOBS["SW_" + lab.replace(" ", "_").replace("(", "").replace(")", "")] = dict(F=F_of(r), s=g(r, 3, "s"), XF=1.0, sweep=lab)
xs = sorted(v["d_X"] for v in X.values() if v["d_X"] == v["d_X"])
JOBS["XCOP_sym_central"] = dict(F=F_of(c), s=g(c, 3, "s"), XF=10 ** dX)
JOBS["XCOP_sym_min"] = dict(F=F_of(c), s=g(c, 3, "s"), XF=10 ** xs[0]); JOBS["XCOP_sym_max"] = dict(F=F_of(c), s=g(c, 3, "s"), XF=10 ** xs[-1])
LIST = [dict(tag=PFX + k, fs=fs, **{a: b for a, b in v.items() if a != "sweep"}) for k, v in JOBS.items() for fs in FS]
def one(J):
    f = os.path.join(HERE, "cache_grade", f"{J['tag']}_{J['fs']}.json")
    if not os.path.exists(f):
        jf = os.path.join(HERE, "tmp", f"job_{J['tag']}_{J['fs']}.json"); json.dump([J], open(jf, "w"))
        p = subprocess.run([sys.executable, os.path.join(HERE, "raw13b_grade.py"), jf], capture_output=True, text=True)
        if not os.path.exists(f): raise SystemExit(f"grade job {J['tag']} {J['fs']} failed: {p.stdout[-400:]} {p.stderr[-1500:]}")
    return json.load(open(f))
with ThreadPoolExecutor(4) as ex: R = list(ex.map(one, LIST))
RES = {}
for J, r in zip(LIST, R): RES.setdefault(J["tag"][len(PFX):], {})[J["fs"]] = r
def Zc(tag, ft, fs): return {h: RES[tag][fs]["cells"][ft][h]["G-OUT-M3"]["Z"] for h in HH}
def word(tag, ft):
    ok = [all(Zc(tag, ft, fs)[h] <= 2 for h in HH) for fs in FS]
    return "Z <= 2 ON RAW GAS" if any(ok) else "FAILS ON RAW GAS"
def xok(tag, ft):
    x = RES[tag]["0.034"]["xcop"][ft]; return abs(x["mean"]) <= 0.05 and x["rms"] <= 0.10
# K0 (identity against RTG13's cache, |dZ| <= 1e-9)
k0 = 0.0
for fs in FS:
    a = json.load(open(os.path.join(HERE, "cache_grade", f"{PFX}K0_{fs}.json"))); b = json.load(open(os.path.join(HERE, "..", "..", "closure_2026_12_03", "RTG13_red_team_cluster_shear", "cache_jobs", f"BASE_{fs}.json")))
    for ft in FEET:
        for h in HH: k0 = max(k0, max(abs(a["cells"][ft][h][k]["Z"] - b["cells"][ft][h][k]["Z"]) for k in a["cells"][ft][h]))
P(f"RAW13b grade [{EMIS} emissivity] (ZN4's G-OUT-M3, KiDS-1000 stack, catalogue terciles), kappa = 1/2 and 5.41 FITTED; footings never pooled.")
P(f"K0 driver identity (10^0.005, s 2.777) against RTG13 / ZN4: max |dZ| {k0:.1e}: {'PASS' if k0 <= 1e-9 else 'FAIL'}")
P(f"raw gas: M1 d {g(c, 1, 'd'):+.3f}, M2 d {g(c, 2, 'd'):+.3f}, M3 d {g(c, 3, 'd'):+.3f} +- {g(c, 3, 'd_sig'):.3f}, M3 s {g(c, 3, 's'):.3f} +- {g(c, 3, 's_sig'):.3f}; X-COP d_X {dX:+.3f}")
WORD = {}; FRAG = {}; CAL = {}
for ft in FEET:
    P(f"-- {ft}")
    for tag in JOBS:
        z = {fs: Zc(tag, ft, fs) for fs in FS}
        P(f"  {tag:34s} " + " | ".join(f"f* {fs}: {z[fs]['h0672']:+.3f} / {z[fs]['h0686']:+.3f}" for fs in FS) + f"  -> {word(tag, ft)}" + (f"; X-COP line {'PASS' if xok(tag, ft) else 'FAIL'} (mean {RES[tag]['0.034']['xcop'][ft]['mean']:+.3f}, rms {RES[tag]['0.034']['xcop'][ft]['rms']:.3f})" if tag.startswith(("XCOP", "PRIMARY")) and tag in ("PRIMARY",) or tag.startswith("XCOP") else ""))
    w = word("PRIMARY", ft); WORD[ft] = w
    FRAG[ft] = [t for t in JOBS if (t.startswith("SW_") or t.startswith("PRIMARY_")) and word(t, ft) != w]
    CAL[ft] = word("V3_xcop_calibrated", ft)
    P(f"  PRIMARY {ft}: {w}; items that flip it: {', '.join(FRAG[ft]) if FRAG[ft] else 'none'}; X-COP-calibrated: {CAL[ft]}")
CTRL = dict(K0=k0 <= 1e-9, K1_slope_2777=FJ["K1"]["slope s 2.777"]["PASS"], K1_slope_2000=FJ["K1"]["slope s 2.000"]["PASS"],
            K1_level010=FJ["K1"]["level plant f 10^0.10"]["PASS"], K2_null=FJ["K2"]["PASS"], MUTATE=FJ["MUTATE_bites"])
P("controls: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in CTRL.items()))
FINAL = {}
for ft in FEET:
    if not all(CTRL.values()): FINAL[ft] = "NOT EVALUABLE"
    elif WORD[ft].startswith("Z <="): FINAL[ft] = "FRAGILE" if FRAG[ft] else "PASSES"
    else: FINAL[ft] = "FAILS"  # criteria section 3: FRAGILE is defined on a passing PRIMARY only; items that would cross are listed
    P(f"WORD {ft} (lane reading on raw gas, not the gate word): {FINAL[ft]}" + (f" ({'flipped by' if FINAL[ft] != 'FAILS' else 'items under the line, listed only'}: {', '.join(FRAG[ft])})" if FRAG[ft] else ""))
J = dict(jobs=JOBS, words=WORD, final_words=FINAL, fragile=FRAG, calibrated=CAL, controls=CTRL, k0_max_dZ=k0,
         Z={t: {ft: {fs: Zc(t, ft, fs) for fs in FS} for ft in FEET} for t in JOBS}, xcop_line={t: {ft: RES[t]["0.034"]["xcop"][ft] for ft in FEET} for t in JOBS})
json.dump(J, open(os.path.join(HERE, f"raw13b{SFX}.json"), "w"), indent=1, default=float); open(os.path.join(HERE, f"raw13b{SFX}.out"), "w").write("\n".join(OUT) + "\n")
# Lean certificate of the word arithmetic (numbers in 1e-6; the bookkeeping only)
def q(v): return int(round(v * 1e6))
L = ["/- RAW13b: the word arithmetic of raw13b.json (G13a on raw eRASS1 gas). Certifies the bookkeeping only: a footing reads",
     "'Z <= 2 ON RAW GAS' when some graded f* has Z <= 2 in both h cells. Z in 1e-6, order (f* 0.034: h 0.672, h 0.686;",
     "f* 0.0615: h 0.672, h 0.686). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing. -/", "namespace RAW13b", "",
     "def line : Int := 2000000", "def cell (z : Int) : Bool := decide (z ≤ line)",
     "def ok (p : Int × Int × Int × Int) : Bool := (cell p.1 && cell p.2.1) || (cell p.2.2.1 && cell p.2.2.2)",
     "-- word codes: 1 'Z <= 2 ON RAW GAS', -1 'FAILS ON RAW GAS'", "def word (p : Int × Int × Int × Int) : Int := if ok p then 1 else -1", ""]
TH = []
for ft in FEET:
    for tag in ["PRIMARY", "V3_xcop_calibrated"] + [t for t in JOBS if t.startswith(("SW_", "PRIMARY_"))]:
        z = [q(Zc(tag, ft, fs)[h]) for fs in FS for h in HH]; nm = f"{ft[:3]}_{tag}".replace("-", "m").replace(".", "p")
        L.append(f"def {nm} : Int × Int × Int × Int := ({z[0]}, {z[1]}, {z[2]}, {z[3]})")
        if tag == "PRIMARY": TH.append(f"theorem {ft[:3]}_primary : word {nm} = {1 if WORD[ft].startswith('Z <=') else -1} := by decide")
L += ["", "def controls : List Bool := [" + ", ".join("true" if CTRL[k] else "false" for k in sorted(CTRL)) + "]  -- " + ", ".join(sorted(CTRL))]
TH.append(f"theorem controls_state : controls.all id = {'true' if all(CTRL.values()) else 'false'} := by decide")
L += [""] + TH + ["", "end RAW13b", ""]
open(os.path.join(HERE, f"RAW13b{SFX.upper()}.lean"), "w").write("\n".join(L))
w0 = 1 if WORD["canonical"].startswith("Z <=") else -1
M = "\n".join(L).replace(f"theorem can_primary : word can_PRIMARY = {w0} := by decide", f"theorem can_primary : word can_PRIMARY = {-w0} := by decide")
open(os.path.join(HERE, f"RAW13b{SFX.upper()}_MUTATE.lean"), "w").write(M)
for f, want in ((f"RAW13b{SFX.upper()}.lean", 0), (f"RAW13b{SFX.upper()}_MUTATE.lean", 1)):
    p = subprocess.run(["lean", os.path.join(HERE, f)], capture_output=True, text=True); open(os.path.join(HERE, f.replace(".lean", "_lean.out")), "w").write(f"exit {p.returncode}\n{p.stdout}{p.stderr}".replace(HERE + os.sep, "./"))
    P(f"Lean {f}: exit {p.returncode} ({'as required' if (p.returncode == 0) == (want == 0) else 'NOT as required'})")
open(os.path.join(HERE, f"raw13b{SFX}.out"), "w").write("\n".join(OUT) + "\n")
