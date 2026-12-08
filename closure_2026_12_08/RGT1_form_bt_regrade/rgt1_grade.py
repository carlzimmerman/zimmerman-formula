#!/usr/bin/env python3
"""RGT1 grade: reads this lane's outputs and TSS1 add1's stored files; checks the controls; writes each touched row's word
per footing, the seventeen-row form B-T tally per footing, rgt1_grade.out / .json, RGT1.lean and RGT1_MUTATE.lean.
    python3 -I -B rgt1_grade.py ; lean RGT1.lean ; lean RGT1_MUTATE.lean
kappa = 1/2 and 5.41 FITTED; n and T* FITTED. Adopts nothing."""
import os, json, math
from scipy.stats import chi2 as C2
HERE = os.path.dirname(os.path.abspath(__file__)); TS = os.path.join(HERE, "../TSS1_smooth_tidal_screen")
J = lambda p: json.load(open(p)); FOOT = ("canonical", "alt"); K = lambda f: f"{f}|0.7|{10 ** (-203 / 8)!r}"
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}; CRIT = float(C2.isf(0.05, 7)); out = []; FAILS = []
def P(s): print(s); out.append(s)
def chk(k, ok, m): P(f"{k} {'PASS' if ok else 'FAIL'}: {m}"); (None if ok else FAILS.append(k))
ST = {m: J(os.path.join(TS, f"tss1_{m}_add1.json")) for m in ("sun", "bins", "g2")}
R = {(m, t): J(os.path.join(HERE, f"rgt1_tss1_{m}_add1{t}.json")) for m in ("bins", "g2") for t in ("", "_sp", "_sp_MUTATE")}
RS = J(os.path.join(HERE, "rgt1_tss1_sun_add1.json")); LO = J(os.path.join(HERE, "rgt1_local.json")); LM = J(os.path.join(HERE, "rgt1_local_MUTATE.json"))
SP = J(os.path.join(HERE, "rgt1_sparc.json"))
# ---------------- controls
e = 0.0
for f in FOOT:
    k = K(f)
    e = max(e, abs(R[("bins", "")]["points"][k]["chi2"] - ST["bins"]["points"][k]["chi2"]), abs(R[("g2", "")]["points"][k]["mean"] - ST["g2"]["points"][k]["mean"]),
            abs(R[("g2", "")]["points"][k]["ext"] - ST["g2"]["points"][k]["ext"]), abs(RS["points"][k]["park"] - ST["sun"]["points"][k]["park"]),
            max(abs(RS["points"][k]["planets"][p] - ST["sun"]["points"][k]["planets"][p]) for p in RS["points"][k]["planets"]))
chk("C_TSS1", e <= 1e-9, f"TSS1's code at this point reproduces TSS1 add1's stored chi2, gamma4, gamma16, Q2, planets: max |d| {e:.1e} (line 1e-9)")
inner = [c for J_ in [RS] + [R[x] for x in R] for c, v in J_["checks"].items() if not v["ok"]]
chk("C_TSS1_K", not inner, f"TSS1's own checks (K1 Cassini, KL, KH, K0-K2 bins, K0-K2 g2, KR) in every run of record: failed {inner}")
for c, v in LO["checks"].items(): chk(c, v["ok"], v["msg"])
pl = all(abs(R[("bins", t)]["RES" if False else "templates_ctrl"][f]["NEWTON"][0]) == 0 for t in ("", "_sp") for f in FOOT)
chk("C_planted_Newton", pl and not inner, "S = 0 rows (K2_bins chi2 27.67, K2_g2 0.9925 / 1.013125) pass in the template and carrier runs (S' off at n = infinity and S = 0)")
mb = min(min(abs(LM["G1"][f]["total_park"] - LO["G1"][f]["total_park"]) for f in FOOT),
         min(abs(R[("bins", "_sp_MUTATE")]["points"][K(f)]["chi2"] - R[("bins", "_sp")]["points"][K(f)]["chi2"]) for f in FOOT))
chk("MUTATE_bites", mb > 0.01, f"S' sign flipped: smallest change of G1 total (x Park) or G2 carrier chi2 {mb:.3g} (line 0.01)")
NE = bool(FAILS)
# ---------------- words
W = {f: {} for f in FOOT}; D = {f: {} for f in FOOT}; LEANI = {f: {} for f in FOOT}
for f in FOOT:
    k = K(f); g1 = LO["G1"][f]; W[f]["G1"] = g1["word"]; D[f]["G1"] = f"carrier Q2 {g1['total_park']:.3f} x Park ({g1['total_hees']:.3f} x Hees); template {g1['template_park']:.3f}, S' {g1['Sp_park']:.3f}, {g1['relation']}"
    LEANI[f]["G1"] = (math.ceil(g1["total_park"] * 1e4), 10000)
    b = R[("bins", "_sp")]["points"][k]; gg = R[("g2", "_sp")]["points"][k]; ok2 = b["chi2"] <= CRIT and BAND[f][0] <= gg["mean"] <= BAND[f][1] and BAND[f][0] <= gg["ext"] <= BAND[f][1]
    bt = R[("bins", "")]["points"][k]; gt = R[("g2", "")]["points"][k]
    W[f]["G2"] = "PASSES" if ok2 else "FAILS"
    D[f]["G2"] = (f"carrier: bins chi2 {b['chi2']:.2f} (line {CRIT:.3f}), gamma4 {gg['mean']:.4f}, gamma16 {gg['ext']:.4f} (band {BAND[f]}); template beside: chi2 {bt['chi2']:.2f}, "
                  f"gamma4 {gt['mean']:.4f}, gamma16 {gt['ext']:.4f}")
    LEANI[f]["G2"] = (math.floor(b["chi2"] * 1e4), math.floor(CRIT * 1e4))
    W[f]["G3"] = LO["G3"][f]["word"]; D[f]["G3"] = "worst planet / line " + f"{max(v['carrier_upper'] for v in LO['G3'][f]['planets'].values()):.3g}; PPN (Newtonian limit) {max(LO['G3'][f]['ppn_dphi_over_phi'].values()):.1e}"
    LEANI[f]["G3"] = (math.ceil(max(v["carrier_upper"] for v in LO["G3"][f]["planets"].values()) * 1e4), 10000)
    W[f]["G6"] = LO["G6"][f]["word"]; D[f]["G6"] = f"Pal 4 Delta >= {LO['G6'][f]['Delta_lower']:.2f} (AQUAL column {LO['G6'][f]['Delta_AQUAL']:.2f}; S min {LO['G6'][f]['Smin']:.4f}): NEWTON PREFERRED"
    LEANI[f]["G6"] = (384, math.floor(LO["G6"][f]["Delta_lower"] * 100))      # FAILS iff 384 <= Delta_lower x 100
    sp = SP["footings"][f]; W[f]["G10a"] = sp["word"]
    D[f]["G10a"] = f"rms {sp['readings']['T_A']['rms']:.5f} (line 0.0660); frozen S' bound {sp['sp_bound']:.3f} > margin {sp['margin']:.3f}; D1 beside: worst case rms {max(sp['D1_plus'], sp['D1_minus']):.5f} HOLDS"
    W[f]["G16"] = LO["G16"]["word"]; D[f]["G16"] = f"field-change bound {LO['G16']['bound']:.4f} (line 0.05); exact-field reading FAILS beside"
    if NE:
        for r in ("G1", "G2", "G3", "G6", "G10a", "G16"): W[f][r] = "NOT EVALUABLE"
# ---------------- the seventeen rows for form B-T
def tally(f):
    w = W[f]; row = {"G0": "FAILS", "G1": w["G1"], "G2": w["G2"], "G3": w["G3"], "G4": "NOT GRADED", "G5": "NOT GRADED", "G6": w["G6"], "G7": "PASSES",
                     "G8": "NOT GRADED", "G9": "NOT GRADED", "G10": "FAILS", "G11": "FAILS", "G12": "PASSES", "G13": "FAILS", "G14": "PASSES",
                     "G15": "NOT DECIDED", "G16": "NOT DECIDED" if w["G16"].startswith("NOT DECIDED") else "NOT GRADED"}
    c = {k: sorted([r for r, v in row.items() if v == k], key=lambda s: int(s[1:])) for k in ("PASSES", "FAILS", "NOT DECIDED", "NOT GRADED")}
    return row, c
RESJ = dict(words=W, deciding=D, rows={}, counts={}, crit95=CRIT, failed_controls=FAILS)
for f in FOOT:
    row, c = tally(f); RESJ["rows"][f] = row; RESJ["counts"][f] = {k: len(v) for k, v in c.items()}
    P(f"\n[{f}] touched rows:")
    for r in ("G1", "G2", "G3", "G6", "G10a", "G16"): P(f"   {r}: {W[f][r]} | {D[f][r]}")
    P(f"[{f}] FORM B-T TALLY: {len(c['PASSES'])} PASSES ({', '.join(c['PASSES'])}) / {len(c['FAILS'])} FAILS ({', '.join(c['FAILS'])}) / "
      f"{len(c['NOT DECIDED'])} NOT DECIDED ({', '.join(c['NOT DECIDED'])}) / {len(c['NOT GRADED'])} NOT GRADED FOR THIS COMPLETION ({', '.join(c['NOT GRADED'])})")
P(f"\nfailed controls: {FAILS}")
json.dump(dict(RESJ, lean=LEANI), open(os.path.join(HERE, "rgt1_grade.json"), "w"), indent=1); open(os.path.join(HERE, "rgt1_grade.out"), "w").write("\n".join(out) + "\n")
# ---------------- Lean
CODE = {"PASSES": 0, "FAILS": 1, "NOT DECIDED": 2, "NOT GRADED": 3}
body = ["-- RGT1: form B-T words for the touched rows and the seventeen-row tally per footing (written by rgt1_grade.py).",
        "-- G1, G3: (value x 10^4, line x 10^4), PASSES iff value <= line. G2: (carrier chi2 x 10^4, crit95 x 10^4), FAILS if chi2 > crit.",
        "-- G6: (384, Delta lower bound x 100), FAILS iff 384 <= bound. Codes: 0 PASSES, 1 FAILS, 2 NOT DECIDED, 3 NOT GRADED FOR THIS COMPLETION.",
        "-- kappa = 1/2 and 5.41 FITTED; n and T* FITTED. Adopts nothing.",
        "def le (p : Nat × Nat) : Bool := decide (p.1 ≤ p.2)",
        "def count (c : Nat) (l : List Nat) : Nat := (l.filter (fun x => x == c)).length"]
thms = []; muts = []
for f in FOOT:
    L = LEANI[f]; F = f.capitalize()
    for r in ("G1", "G2", "G3", "G6"):
        body.append(f"def {r.lower()}{F} : Nat × Nat := {L[r]}")
        passes = (W[f][r] == "PASSES")
        if r == "G6": stmt = f"le {r.lower()}{F} = {'false' if passes else 'true'}"
        else: stmt = f"le {r.lower()}{F} = {'true' if passes else 'false'}"
        thms.append(f"theorem {r.lower()}_{f}_{'passes' if passes else 'fails'} : {stmt} := by decide")
    row, c = tally(f); codes = [CODE[row[f'G{i}']] for i in range(17)]
    body.append(f"def rows{F} : List Nat := {codes}")
    thms.append(f"theorem tally_{f} : count 0 rows{F} = {len(c['PASSES'])} ∧ count 1 rows{F} = {len(c['FAILS'])} ∧ count 2 rows{F} = {len(c['NOT DECIDED'])} ∧ count 3 rows{F} = {len(c['NOT GRADED'])} := by decide")
    if f == "canonical": muts.append(f"theorem planted_wrong : count 1 rows{F} = {len(c['FAILS']) - 1} := by decide")
open(os.path.join(HERE, "RGT1.lean"), "w").write("\n".join(body + thms) + "\n")
open(os.path.join(HERE, "RGT1_MUTATE.lean"), "w").write("\n".join(body + ["-- PLANTED FALSE: one FAILS fewer on canonical. Must not compile."] + muts) + "\n")
