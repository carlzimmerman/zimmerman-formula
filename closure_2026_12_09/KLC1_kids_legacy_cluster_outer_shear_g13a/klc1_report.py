#!/usr/bin/env python3
"""KLC1 report (KLC1_CRITERIA.md sections 4-7): reads the grader job caches (cache_jobs/), the set infos and the LCDM caches,
applies the frozen word rule, variants and controls, and writes klc1.out / klc1.json. No computation beyond arithmetic.
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing; changes no gate word."""
import json, os, statistics
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
CJ = os.path.join(HERE, "cache_jobs"); RTG = os.path.join(REPO, "closure_2026_12_03", "RTG13_red_team_cluster_shear", "cache_jobs")
HH = ("h0672", "h0686"); FEET = ("canonical", "alt"); OUT = []
def say(s=""): print(s, flush=True); OUT.append(s)
def J(lab, fs="0.034"):
    p = os.path.join(CJ, f"{lab}_{fs}.json"); return json.load(open(p)) if os.path.exists(p) else None
def m3(O, ft, h): return O["cells"][ft][h]["G-OUT-M3"]
def zrow(O, ft): return {h: m3(O, ft, h)["Z"] for h in HH}
def word(z): return "PASSES" if all(abs(v) <= 2 for v in z.values()) else "FAILS"
def fz(z): return " / ".join(f"{z[h]:+.3f}" for h in HH)
say("KLC1: G13a form B side on PRX1's D13-B (KiDS-Legacy), ZN4's frozen G-OUT-M3 grader, only the shear stack replaced")
say("kappa = 1/2 and 5.41 FITTED; footings never pooled; KiDS-Legacy is a deeper release of KiDS, not an independent survey")
say("RESULT for Carl's decision; changes no gate word until he dates it.")
RES = {}
# ---------------- clusters
SI = json.load(open(os.path.join(HERE, "set_LEGACY", "set_info.json")))
say(f"\nclusters: {SI['n326_measured']} of ZN4's 326 accepted on Legacy; M3 {SI['m3_measured']} of {SI['m3_total']} (dropped {SI['m3_dropped']}); "
    f"dropped of 326: {SI['n326_dropped']}; candidates accepted on Legacy outside the 326 (discarded): {SI['extra_measured_not_in_326']}")
NE_CL = (SI["m3_total"] - SI["m3_measured"]) > 11
RES["clusters"] = SI
# ---------------- K0
K0N = json.load(open(os.path.join(HERE, "klc1_k0_npz.json")))
dk = 0.0
for fs in ("0.034", "0.0615"):
    a, b = J("K0REB", fs), json.load(open(os.path.join(RTG, f"BASE_{fs}.json")))
    dk = max(dk, max(abs(m3(a, ft, h)["Z"] - m3(b, ft, h)["Z"]) for ft in FEET for h in HH))
K0 = K0N["ok"] and dk <= 1e-6
say(f"\nK0 KiDS-1000 on disk through KLC1's chain: npz fields vs X7's / X2's committed {'PASS' if K0N['ok'] else 'FAIL'}; grader M3 Z vs RTG13's BASE max |dZ| {dk:.1e} (line 1e-6): {'PASS' if K0 else 'FAIL'}")
# ---------------- primary and KiDS-1000 beside
P = {fs: J("LEGACY", fs) for fs in ("0.034", "0.0615")}; KB = {fs: json.load(open(os.path.join(RTG, f"BASE_{fs}.json"))) for fs in ("0.034", "0.0615")}
say("\nG-OUT-M3 Z (h 0.672 / h 0.686), f* 0.034 primary:")
W = {}
for ft in FEET:
    z = zrow(P["0.034"], ft); W[ft] = word(z); zk = zrow(KB["0.034"], ft)
    say(f"  {ft:9s} LEGACY {fz(z)} -> {W[ft]}   (KiDS-1000 {fz(zk)})   A " + " / ".join(f"{m3(P['0.034'], ft, h)['meas']:.4f}" for h in HH) + "  pred " + " / ".join(f"{m3(P['0.034'], ft, h)['pred']:.4f}" for h in HH) + "  s " + " / ".join(f"{m3(P['0.034'], ft, h)['s']:.4f}" for h in HH))
RES["primary"] = {ft: dict(Z=zrow(P["0.034"], ft), word=W[ft], kids1000=zrow(KB["0.034"], ft), cells={h: m3(P["0.034"], ft, h) for h in HH}) for ft in FEET}
# ---------------- variants
say("\nfrozen variants (FRAGILE if any flips the word):")
V = {}
def addv(name, O, ft, z=None):
    z = z if z is not None else zrow(O, ft); V.setdefault(name, {})[ft] = dict(Z=z, word=word(z))
for ft in FEET:
    addv("F0615", P["0.0615"], ft)
    for lab in ("LEAK0", "RANDOFF", "PZ03"):
        O = J(lab)
        if O: addv(lab, O, ft)
    for nm, m in (("MLO", -0.03), ("MHI", 0.01)):
        k = (1 - 0.01) / (1 + m); z = {h: (k * m3(P["0.034"], ft, h)["meas"] - m3(P["0.034"], ft, h)["pred"]) / (k * m3(P["0.034"], ft, h)["s"]) for h in HH}; addv(nm, None, ft, z)
FR = {}
for ft in FEET:
    FR[ft] = sorted(n for n in V if V[n][ft]["word"] != W[ft])
    for n in V: say(f"  {n:8s} {ft:9s} {fz(V[n][ft]['Z'])} -> {V[n][ft]['word']}")
missing_v = [n for n in ("LEAK0", "RANDOFF", "PZ03") if n not in V]
RES["variants"] = V; RES["fragile"] = FR
# ---------------- controls
C = {}
X = J("XNULL")
xz = {ft: {h: m3(X, ft, h)["meas"] / m3(P["0.034"], ft, h)["s"] for h in HH} for ft in FEET}   # D4b: primary job's sigma
xz_coded = {ft: zrow(X, ft) for ft in FEET}
C["K2_cross_null"] = all(abs(v) <= 2 for ft in FEET for v in xz[ft].values())
say("\nK2 cross-shear null (D := Dx, no leakage): A_x / s_primary (D4b) " + "; ".join(f"{ft} {fz(xz[ft])}" for ft in FEET) + f": {'PASS' if C['K2_cross_null'] else 'FAIL'}")
zmut = {ft: {h: (m3(X, ft, h)["meas"] - m3(P["0.034"], ft, h)["pred"]) / m3(P["0.034"], ft, h)["s"] for h in HH} for ft in FEET}
mz = {ft: {h: zmut[ft][h] - m3(P["0.034"], ft, h)["Z"] for h in HH} for ft in FEET}
C["MUTATE"] = all(abs(v) > 2 for ft in FEET for v in mz[ft].values())
say("MUTATE (rotated shear read as the data): Z " + "; ".join(f"{ft} {fz(zmut[ft])}" for ft in FEET) + " (grader's own amplitude-scaled form, as coded: " + "; ".join(f"{ft} {fz(xz_coded[ft])}" for ft in FEET) + f"); moves {'; '.join(f'{ft} {fz(mz[ft])}' for ft in FEET)}: {'BITES' if C['MUTATE'] else 'DOES NOT BITE'}")
pc = J("PLANTN"); pcz = {ft: zrow(pc, ft) for ft in FEET}
PRc = [J(f"PLANT{r}") for r in range(5)]
say("K1 as coded (X7's C* template, D4a): noise-free Z " + "; ".join(f"{ft} {fz(pcz[ft])}" for ft in FEET) + "; noisy canonical " + " | ".join(fz(zrow(x, 'canonical')) for x in PRc) + ": FAIL as coded (template mismatch)")
RES["plant_as_coded"] = dict(noisefree=pcz, noisy=[{ft: zrow(x, ft) for ft in FEET} for x in PRc])
p0 = J("PLANTSN")
pz0 = {ft: zrow(p0, ft) for ft in FEET}
C["K1a_noisefree"] = all(abs(v) < 1 for v in pz0["canonical"].values())
say("K1a plant, corrected scale (D4a), noise-free: Z " + "; ".join(f"{ft} {fz(pz0[ft])}" for ft in FEET) + f" (line |Z| < 1, canonical): {'PASS' if C['K1a_noisefree'] else 'FAIL'}")
PR = [J(f"PLANTS{r}") for r in range(5)]; PR = [x for x in PR if x]
med = {ft: {h: statistics.median(abs(m3(x, ft, h)["Z"]) for x in PR) for h in HH} for ft in FEET}
C["K1b_noisy"] = len(PR) == 5 and all(v < 1 for v in med["canonical"].values())
say(f"K1b plant on {len(PR)} rotated realisations: Z per realisation canonical " + " | ".join(fz(zrow(x, 'canonical')) for x in PR) + f"; median |Z| " + "; ".join(f"{ft} {fz(med[ft])}" for ft in FEET) + f" (line < 1, canonical): {'PASS' if C['K1b_noisy'] else 'FAIL'}")
hits = {lab: J(lab)["redirect_hits"] for lab in ("LEGACY",)}
need = ("rebuild_2026_10_22/X7_cluster_core_significance/x7_measure_percluster.npz", "rebuild_2026_10_22/X7_cluster_core_significance/x7_analysis_results.json", "rebuild_2026_10_22/X2_cluster_outskirts/x2_replay_percluster.npz")
labs = ["LEGACY", "XNULL", "PLANTSN"] + [l for l in ("LEAK0", "RANDOFF", "PZ03") if J(l)]
C["redirect"] = all(all(J(l, fs)["redirect_hits"].get(k, 0) > 0 for k in need) for l in labs for fs in (("0.034", "0.0615") if l == "LEGACY" else ("0.034",))) and not J("TRACE")["redirect_hits"] if J("TRACE") else False
say(f"redirect hits: Legacy jobs all three files non-zero, committed job zero: {'PASS' if C['redirect'] else 'FAIL'} (LEGACY 0.034: {J('LEGACY')['redirect_hits']})")
C["K0"] = K0
CTRL = all(C.values()) and not NE_CL
RES["controls"] = C; RES["cross_null"] = xz; RES["plant_noisefree"] = pz0; RES["plant_median_absZ"] = med
# ---------------- LCDM information row
def lj(sub, job, fs):
    p = os.path.join(HERE, "cache_lcdm", "LEGACY", sub, f"{job}_{fs}.json"); return json.load(open(p)) if os.path.exists(p) else None
say("\nLCDM beside, INFORMATION ONLY (hsb1 / hsb1_a2 unchanged at current central values; the LCDM word needs D13-L1 or D13-L2, which do not exist):")
LC = {}
for sub, job, lab in (("cache_jobs", "RRC", "route L1, (1 - b) 0.925 RC (record-only central)"), ("cache_a2", "A2C", "route L2, eRASS1 WL M500, q = 1")):
    R = {fs: lj(sub, job, fs) for fs in ("0.034", "0.0615")}
    if not all(R.values()): say(f"  {lab}: NOT RUN"); continue
    for ft in FEET:
        z = {fs: zrow(R[fs], ft) for fs in R}; w = "PASSES" if any(all(abs(v) <= 2 for v in z[fs].values()) for fs in z) else "FAILS"
        LC.setdefault(job, {})[ft] = dict(Z=z, word=w)
        say(f"  {lab:52s} {ft:9s}: f* 0.034 {fz(z['0.034'])} | f* 0.0615 {fz(z['0.0615'])} -> {w} (information)")
off = {fs: lj("cache_jobs", "OFF", fs) for fs in ("0.034", "0.0615")}
if all(off.values()):
    d = max(abs(m3(off[fs], ft, h)["Z"] - m3(P[fs], ft, h)["Z"]) for fs in off for ft in FEET for h in HH); say(f"  LFX1 harness, injection off (form B) on the same set vs KLC1's grade: max |dZ| {d:.1e}"); RES["lcdm_off_vs_formB"] = d
RES["lcdm_info"] = LC
# ---------------- words
say("")
for ft in FEET:
    w = W[ft] + (", FRAGILE (" + ", ".join(FR[ft]) + ")" if FR[ft] else "")
    if not CTRL: w = f"NOT EVALUABLE (would read {w})"
    RES.setdefault("words", {})[ft] = w
    say(f"WORD {ft}: G13a form B on D13-B (KiDS-Legacy): {w}")
if missing_v: say(f"  variants not run: {missing_v}")
RES["missing_variants"] = missing_v
json.dump(RES, open(os.path.join(HERE, "klc1.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "klc1.out"), "w").write("\n".join(OUT) + "\n")
