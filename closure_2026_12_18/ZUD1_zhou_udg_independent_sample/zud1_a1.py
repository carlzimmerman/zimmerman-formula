#!/usr/bin/env python3
"""ZUD1 addendum A1: LCDM's eight LCU1 combinations on the 48 low-surface-brightness comparison rows of
Zhou et al. 2026 (ApJ 1009, 5), and the class contrast ultra-diffuse minus comparison rows under LCDM.

    python3 -I -B zud1_a1.py            -> zud1_a1.out, zud1_a1.json, zud1_a1_table.csv
    python3 -I -B zud1_a1.py --mutate   -> zud1_a1_MUTATE.out, zud1_a1_MUTATE.json   (LCDM halo mass -> 0)

Criteria: ADDENDUM_A1_CRITERIA.md (committed alone before this script).  zud1.py is executed read-only and unedited
up to its main block, never in its mutated mode; it in turn executes LCU1 (and HIW1) up to their main blocks.
Adopts nothing.  kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Cold dark energy is a gravitating field
component, never a particle; LCDM's component is called LCDM's halo.
"""
import os, sys, json, math, csv, time
import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
MUT = "--mutate" in sys.argv
TAG = "zud1_a1_MUTATE" if MUT else "zud1_a1"
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

# ------------------------------------------------------------------ zud1.py executed up to its main block (read-only)
ZUD = os.path.join(HERE, "zud1.py")
_src = open(ZUD).read()
_cut = _src.index("\n# " + "=" * 66 + " main\n") + 1          # the line itself, not the literal inside zud1.py
_argv = sys.argv[:]; sys.argv = [ZUD]
Z = {"__file__": ZUD, "__name__": "zud1_exec"}
exec(compile(_src[:_cut], ZUD, "exec"), Z)
sys.argv = _argv
assert Z["MUT"] is False
G, MSUN, KPC, ND = Z["G"], Z["MSUN"], Z["KPC"], Z["ND"]
run_lcdm, run_law, grade = Z["run_lcdm"], Z["run_law"], Z["NS"]["grade"]
build, delta, stat, fmt, sep_arcmin = Z["build"], Z["delta"], Z["stat"], Z["fmt"], Z["sep_arcmin"]
CHAINS, COMBOS, FOOTS, LEIS = Z["CHAINS"], Z["COMBOS"], Z["FOOTS"], Z["LEIS"]
CH = ("P", "Z")
LAWS = (("canonical", "form B canonical"), ("alt", "form B alt"), ("M", "MOND 1.2e-10"), ("N", "Newton"))
def key(rel, prof): return f"LCDM {rel}+{prof}"

def boot_diff_arr(da, sa, db, sb, seed=21, nb=4000):
    """ZUD1's boot_diff with the residuals handed in as arrays (same draws in the same order)."""
    rng = np.random.default_rng(seed)
    da, sa, db, sb = (np.asarray(x, float) for x in (da, sa, db, sb)); dd = []
    for _ in range(nb):
        i1 = rng.integers(0, len(da), len(da)); i2 = rng.integers(0, len(db), len(db))
        dd.append(np.median(da[i1] + rng.normal(0, 1, len(da)) * sa[i1]) - np.median(db[i2] + rng.normal(0, 1, len(db)) * sb[i2]))
    q = np.percentile(dd, [2.5, 97.5])
    return dict(diff=float(np.median(da) - np.median(db)), ci95=[float(q[0]), float(q[1])], n_a=len(da), n_b=len(db))
def fd(b): return f"{b['diff']:+.3f} [{b['ci95'][0]:+.3f}, {b['ci95'][1]:+.3f}]"
def fm2(r): return f"median {r['median']:+.3f}  p_low {r['p_low']:.4g}  {r['word']}"

# ------------------------------------------------------------------ rows (K4 filter as in the graded run)
agc = {x["agc"] for x in LEIS}; drop = {}
for r in Z["UDG"] + Z["LSB"]:
    why = []
    if r["survey"] == "ALFALFA" and r["ID"] in agc: why.append("AGC number in Leisman's table")
    m = min(sep_arcmin(r["RAoc"], r["DEoc"], x["ra"], x["de"]) for x in LEIS)
    if m <= 1.0: why.append(f"position within {m:.2f} arcmin of a Leisman source")
    if why: drop[r["Name"]] = "; ".join(why)
UDG = [r for r in Z["UDG"] if r["Name"] not in drop]; LSB = [r for r in Z["LSB"] if r["Name"] not in drop]
OBJ = {"UDG": {}, "LSB": {}}; SKIP = {}
for c in CH:
    OBJ["UDG"][c], _ = build(UDG, **CHAINS[c]); OBJ["LSB"][c], SKIP[c] = build(LSB, **CHAINS[c])

# ================================================================== main
P(f"ZUD1 addendum A1 {'MUTATE (LCDM halo mass -> 0)' if MUT else ''}  ultra-diffuse rows {len(UDG)}, comparison rows {len(LSB)} "
  f"(Leisman matches dropped: {len(drop)} {drop})")
for c in CH:
    P(f"  chain {c}: comparison rows graded {len(OBJ['LSB'][c])}" + (f", not graded {SKIP[c]}" if SKIP[c] else ""))
RES = {"table_sha256": Z["ZT"].RAW_SHA256, "mutate": MUT, "n_udg": len(UDG), "n_lsb": len(LSB), "dropped": drop,
       "n_graded": {c: len(OBJ["LSB"][c]) for c in CH}, "not_graded": SKIP}

if MUT:
    P("\n== MUTATE ==")
    base = json.load(open(os.path.join(HERE, "zud1_a1.json")))
    worst = 0.0; m1 = None
    for c in CH:
        lawN = np.array([delta(o, "N") for o in OBJ["LSB"][c]])
        for i, (rel, prof) in enumerate(COMBOS):
            r, _, _ = run_lcdm(OBJ["LSB"][c], rel, prof, {}, 100 + i, halo_off=True)
            d = float(np.max(np.abs(np.array(r["D"]) - lawN))); worst = max(worst, d)
            if (c, rel, prof) == ("P", "R1", "NFW"): m1 = r["median"]
            P(f"  chain {c} LCDM {rel}+{prof:5s} halo mass 0: max |D_LCDM - D_Newton| = {d:.2e}; median {r['median']:+.4f}  {r['word']}")
    m0 = base["lcdm"]["P"][key("R1", "NFW")]["median"]
    moved = abs(m1 - m0) > 0.10
    P(f"  chain P R1+NFW class median {m0:+.4f} -> {m1:+.4f} (moved {m1 - m0:+.3f}): {'bites' if moved else 'DOES NOT BITE'}")
    ok = bool(worst < 1e-12 and moved)
    P(f"MUTATE {'PASS (the twin bites)' if ok else 'FAIL'}: worst LCDM-Newton difference {worst:.2e}")
    RES["mutate_pass"] = ok; RES["worst"] = worst; RES["median_P_R1NFW"] = [m0, m1]
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit()

ZJ = json.load(open(os.path.join(HERE, "zud1.json")))
KA = {}

# ---------------- KA1: the sixteen LCDM medians on the ultra-diffuse rows reproduce zud1.json
P("\n== Controls ==")
UD = {c: {} for c in CH}; worst1 = 0.0
for c in CH:
    for i, (rel, prof) in enumerate(COMBOS):
        r, _, _ = run_lcdm(OBJ["UDG"][c], rel, prof, {}, 100 + i)
        UD[c][(rel, prof)] = np.array(r["D"])
        worst1 = max(worst1, abs(r["median"] - ZJ["lcdm"][c][key(rel, prof)]["median"]))
KA["KA1"] = worst1 < 1e-9
P(f"KA1 sixteen LCDM class medians on the {len(UDG)} ultra-diffuse rows against zud1.json: worst difference {worst1:.1e}: "
  f"{'PASS' if KA['KA1'] else 'FAIL'}")

# ---------------- KA2: the law's class medians on the comparison rows reproduce zud1.json
LST = {c: {f: stat(OBJ["LSB"][c], f) for f in FOOTS} for c in CH}
worst2 = max(abs(LST[c][f]["median"] - ZJ["reported"][f"LSB_{c}"][f]["median"]) for c in CH for f in FOOTS)
KA["KA2"] = worst2 < 1e-12
P(f"KA2 the law's class medians on the comparison rows against zud1.json: worst difference {worst2:.1e}: {'PASS' if KA['KA2'] else 'FAIL'}")

# ---------------- KA3: the array form of the contrast reproduces zud1.json's P3
worst3 = 0.0; LAWC = {c: {} for c in CH}
for c in CH:
    for f in FOOTS:
        b = boot_diff_arr([delta(o, f) for o in OBJ["UDG"][c]], [o["s"] for o in OBJ["UDG"][c]],
                          [delta(o, f) for o in OBJ["LSB"][c]], [o["s"] for o in OBJ["LSB"][c]])
        ref = ZJ["post_hoc"][f"P3_{c}"][f]; LAWC[c][f] = b
        worst3 = max(worst3, abs(b["diff"] - ref["diff"]), abs(b["ci95"][0] - ref["ci95"][0]), abs(b["ci95"][1] - ref["ci95"][1]))
KA["KA3"] = worst3 < 1e-9
P(f"KA3 array form of the contrast against zud1.json's P3 (difference and both interval ends): worst {worst3:.1e}: "
  f"{'PASS' if KA['KA3'] else 'FAIL'}")

# ---------------- KA4: one comparison row by hand in SI (Newton residual, chain P)
r4 = LSB[0]; o4 = OBJ["LSB"]["P"][0]
V4 = r4["W50"] / (2 * 0.866) * 1e3; Mb4 = (10 ** r4["logMs"] + 1.33 * 10 ** r4["logMHI"]) * MSUN; R4 = 3 * r4["Reff"] * KPC
h4 = 2 * math.log10(V4) + math.log10(R4) - math.log10(G * Mb4); m4 = delta(o4, "N")
KA["KA4"] = abs(h4 - m4) < 1e-6 and o4["name"] == r4["Name"]
P(f"KA4 by hand in SI, {r4['Name']}, Newton residual: {h4:+.7f} vs module {m4:+.7f}: {'PASS' if KA['KA4'] else 'FAIL'}")

# ---------------- the graded runs on the comparison rows
P("\n== The 48 comparison rows: LCU1's graded statistic, form B and LCDM like for like ==")
LC = {}; LRUN = {c: {} for c in CH}
for c in CH:
    objs = OBJ["LSB"][c]; LC[c] = {}
    for law, nm in LAWS:
        r = run_law(objs, law, 11); LC[c][nm] = {k: r[k] for k in ("median", "p_low", "z", "word", "n", "sim_med_95")}
        P(f"  chain {c} {nm:18s} {fm2(r)}")
    for i, (rel, prof) in enumerate(COMBOS):
        r, dr, ref = run_lcdm(objs, rel, prof, {}, 100 + i); LRUN[c][(rel, prof)] = (r, dr, ref)
        LC[c][key(rel, prof)] = {k: r[k] for k in ("median", "p_low", "z", "word", "n", "sim_med_95")}
        P(f"  chain {c} LCDM {rel}+{prof:5s}      {fm2(r)}")
    lw = [LC[c][key(*cb)]["word"] for cb in COMBOS]; med = [LC[c][key(*cb)]["median"] for cb in COMBOS]
    LC[c]["class_word"] = lw[0] if len(set(lw)) == 1 else "NO VERDICT"
    LC[c]["lcdm_words"] = {w: lw.count(w) for w in sorted(set(lw))}
    P(f"  chain {c} LCDM class word: {LC[c]['class_word']} (medians {min(med):+.3f} to {max(med):+.3f}; words {LC[c]['lcdm_words']})")
RES["lcdm"] = LC; RES["law_boot"] = LST

# ---------------- KA5: planted skies on the 48, chain P, R1 + NFW
objsP = OBJ["LSB"]["P"]; assert [o["name"] for o in objsP] == [r["Name"] for r in LSB]
_, dr0, ref0 = LRUN["P"][("R1", "NFW")]
rng = np.random.default_rng(505); NSKY = 100
wL = []; wN = []; mL = []; mN = []
for k in range(NSKY):
    obsL = []; obsN = []
    for i, (o, r) in enumerate(zip(objsP, LSB)):
        si = math.sqrt(1 - rng.random() ** 2)                    # random orientation: cos i uniform
        R = float(o["R"][0]) * KPC
        for lst, g in ((obsL, 10 ** float(dr0[i][int(rng.integers(0, ND))])), (obsN, float(o["gbar"][0]))):
            W = max(2 * math.sqrt(g * R) / 1e3 * si + rng.normal(0, r["e_W50"]), 1.0)
            lst.append(math.log10((W / (2 * 0.866) * 1e3) ** 2 / R))
    gL = grade(objsP, dr0, ref0, np.array(obsL), 1000 + k); gN = grade(objsP, dr0, ref0, np.array(obsN), 2000 + k)
    wL.append(gL["word"]); wN.append(gN["word"]); mL.append(gL["median"]); mN.append(gN["median"])
fL = wL.count("FAILS LOW") / NSKY; fN = wN.count("FAILS LOW") / NSKY
KA["KA5"] = fL <= 0.05 and abs(float(np.median(mL))) < 0.10 and fN >= 0.95
P(f"\nKA5 planted skies ({NSKY}), chain P, R1+NFW on the 48: planted LCDM reads FAILS LOW in {fL:.2f} of skies, class median "
  f"{np.median(mL):+.3f} [{np.percentile(mL, 2.5):+.3f}, {np.percentile(mL, 97.5):+.3f}], words {{{', '.join(f'{w}: {wL.count(w)}' for w in sorted(set(wL)))}}}; "
  f"planted Newton reads FAILS LOW in {fN:.2f}, class median {np.median(mN):+.3f}: {'PASS' if KA['KA5'] else 'FAIL'}")
RES["controls"] = {k: bool(v) for k, v in KA.items()}
RES["KA5"] = dict(frac_low_planted_lcdm=fL, median_planted_lcdm=float(np.median(mL)), frac_low_planted_newton=fN,
                  median_planted_newton=float(np.median(mN)), words_planted_lcdm={w: wL.count(w) for w in sorted(set(wL))})

# ---------------- words of the addendum
P("\n== Words of the addendum, per chain ==")
WORD = {}
for c in CH:
    fb = [LC[c][nm]["word"] for _, nm in LAWS[:2]]; lw = [LC[c][key(*cb)]["word"] for cb in COMBOS]
    nlow = lw.count("FAILS LOW"); nhigh = lw.count("FAILS HIGH")
    if len(OBJ["LSB"][c]) < 30 or not all(KA.values()): w = "NOT EVALUABLE"
    elif all(x == "FAILS LOW" for x in fb) and LC[c]["class_word"] == "FAILS LOW": w = "SHARED LOW"
    elif not any(x.startswith("FAILS") for x in fb + lw): w = "NEITHER FAILS"
    else: w = "SPLIT"
    WORD[c] = dict(word=w, form_b=dict(zip(FOOTS, fb)), lcdm_fails_low=nlow, lcdm_fails_high=nhigh, lcdm_words=LC[c]["lcdm_words"])
    P(f"  chain {c}: {w}.  form B canonical {fb[0]}, alt {fb[1]}; LCDM FAILS LOW in {nlow} of 8, FAILS HIGH in {nhigh} of 8 "
      f"(words {LC[c]['lcdm_words']})")
RES["words"] = WORD

# ---------------- class contrast under LCDM
P("\n== Class contrast under LCDM: ultra-diffuse minus comparison rows, 95 % interval ==")
CT = {}
for c in CH:
    CT[c] = {}; sU = [o["s"] for o in OBJ["UDG"][c]]; sL = [o["s"] for o in OBJ["LSB"][c]]
    for cb in COMBOS:
        b = boot_diff_arr(UD[c][cb], sU, np.array(LRUN[c][cb][0]["D"]), sL)
        b["word"] = "DISTINCT" if (b["ci95"][0] > 0 or b["ci95"][1] < 0) else "NOT DISTINCT"; CT[c][key(*cb)] = b
        P(f"  chain {c} LCDM {cb[0]}+{cb[1]:5s} {fd(b)}  {b['word']}")
    nd = sum(1 for cb in COMBOS if CT[c][key(*cb)]["word"] == "DISTINCT"); CT[c]["n_distinct"] = nd
    P(f"  chain {c}: DISTINCT in {nd} of 8.  The law's own contrast (ZUD1 P3, not re-graded): canonical {fd(LAWC[c]['canonical'])}, alt {fd(LAWC[c]['alt'])}")
RES["contrast"] = CT; RES["law_contrast"] = LAWC

# ---------------- reported, no word
P("\n== Reported, no word ==")
REP = {}
for c in CH:
    sv = np.array([o["survey"] for o in OBJ["LSB"][c]]); REP[c] = {}
    for f in FOOTS:
        d = np.array([delta(o, f) for o in OBJ["LSB"][c]])
        REP[c][f"form B {f}"] = {s: float(np.median(d[sv == s])) for s in ("FASHI", "ALFALFA")}
    for cb in COMBOS:
        d = np.array(LRUN[c][cb][0]["D"]); REP[c][key(*cb)] = {s: float(np.median(d[sv == s])) for s in ("FASHI", "ALFALFA")}
    REP[c]["n"] = {s: int(np.sum(sv == s)) for s in ("FASHI", "ALFALFA")}
    P(f"  chain {c} by survey (FASHI n {REP[c]['n']['FASHI']} / ALFALFA n {REP[c]['n']['ALFALFA']}):")
    for nm in [f"form B {f}" for f in FOOTS] + [key(*cb) for cb in COMBOS]:
        P(f"    {nm:18s} FASHI {REP[c][nm]['FASHI']:+.3f}   ALFALFA {REP[c][nm]['ALFALFA']:+.3f}")
    r1 = LRUN[c][("R1", "NFW")][0]; d = np.array(r1["D"]); s = np.array([o["s"] for o in OBJ["LSB"][c]])
    REP[c]["frac_low_R1NFW"] = float(np.mean(d + 2 * s < 0)); REP[c]["frac_high_R1NFW"] = float(np.mean(d - 2 * s > 0))
    P(f"    rows LOW by two of their own errors under LCDM R1+NFW: {REP[c]['frac_low_R1NFW']:.2f}; HIGH: {REP[c]['frac_high_R1NFW']:.2f}")
RNG = {}
for nm, rows, objs in (("ultra-diffuse", UDG, OBJ["UDG"]["P"]), ("comparison", LSB, OBJ["LSB"]["P"])):
    RNG[nm] = dict(lMb=float(np.median([o["lMb"] for o in objs])), lMs=float(np.median([o["lMs"] for o in objs])),
                   lMHI=float(np.median([o["lMHI"] for o in objs])), W50=float(np.median([r["W50"] for r in rows])),
                   Rout=float(np.median([float(o["R"][0]) for o in objs])), V=float(np.median([o["V"] for o in objs])))
    P(f"  {nm:13s} rows, medians: log M_b {RNG[nm]['lMb']:.2f}, log M* {RNG[nm]['lMs']:.2f}, log M_HI {RNG[nm]['lMHI']:.2f}, "
      f"W50 {RNG[nm]['W50']:.0f} km/s, R_out {RNG[nm]['Rout']:.1f} kpc, chain P speed {RNG[nm]['V']:.0f} km/s")
RES["reported"] = REP; RES["ranges"] = RNG

# ---------------- outputs
ZO = {o["name"]: i for i, o in enumerate(OBJ["LSB"]["Z"])}
with open(os.path.join(HERE, "zud1_a1_table.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["name", "survey", "W50", "W20", "b/a", "log_Mb", "R_out_kpc", "V_P", "s_P", "D_P_canonical", "D_P_alt", "D_P_Newton"]
               + [f"D_P_LCDM_{a}{b}" for a, b in COMBOS] + ["V_Z", "s_Z", "D_Z_canonical", "D_Z_alt"] + [f"D_Z_LCDM_{a}{b}" for a, b in COMBOS])
    for i, (o, r) in enumerate(zip(OBJ["LSB"]["P"], LSB)):
        j = ZO.get(o["name"]); z = OBJ["LSB"]["Z"][j] if j is not None else None
        w.writerow([o["name"], r["survey"], r["W50"], r["W20"], r["ba"], f"{o['lMb']:.3f}", f"{float(o['R'][0]):.2f}", f"{o['V']:.2f}", f"{o['s']:.3f}",
                    f"{delta(o, 'canonical'):+.4f}", f"{delta(o, 'alt'):+.4f}", f"{delta(o, 'N'):+.4f}"]
                   + [f"{LRUN['P'][cb][0]['D'][i]:+.4f}" for cb in COMBOS]
                   + ([f"{z['V']:.2f}", f"{z['s']:.3f}", f"{delta(z, 'canonical'):+.4f}", f"{delta(z, 'alt'):+.4f}"]
                      + [f"{LRUN['Z'][cb][0]['D'][j]:+.4f}" for cb in COMBOS] if z else [""] * 12))
RES["runtime_s"] = time.time() - T0
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
P(f"\nruntime {time.time() - T0:.0f} s.  Adopts nothing; no gate word moves.  kappa = 1/2 and 5.41 FITTED; footings never pooled.")
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
