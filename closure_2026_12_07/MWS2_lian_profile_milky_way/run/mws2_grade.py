#!/usr/bin/env python3
"""MWS2 grade (MWS2_CRITERIA.md, committed alone: local 2d20be43f1 / origin 8bf7e3b0ef): controls C0, C1, K1-K7 and the
MUTATE twin; then HOLDS / FLIPS per row x footing on L1 (headline), L2 beside, and the shape effect (L1 vs MWS1's N1);
then MWS2.lean and MWS2_MUTATE.lean.
  python3 -B mws2_grade.py      -> run/mws2_grade.json, run/mws2_grade.out, ../MWS2.lean, ../MWS2_MUTATE.lean
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing."""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); ROOT = os.path.abspath(os.path.join(LANE, "..", ".."))
sys.path.insert(0, HERE)
MWS1 = os.path.join(ROOT, "closure_2026_12_07", "MWS1_milky_way_stellar_mass_census", "run")
FOOTS = ("canonical", "alt"); TAGS = ("mcm", "N1", "L1", "L2")
LOG, CHK = [], []


def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)


def J(*p):
    return json.load(open(os.path.join(*p)))


def check(ok, msg):
    CHK.append(bool(ok)); P(f"  [{'PASS' if ok else 'FAIL'}] {msg}")
    return bool(ok)


def flat(o, p=""):
    if isinstance(o, dict):
        for k, v in o.items():
            yield from flat(v, p + "/" + str(k))
    elif isinstance(o, list):
        for i, v in enumerate(o):
            yield from flat(v, p + f"[{i}]")
    else:
        yield p, o


def maxrel(a, b, skip=()):
    A, B = dict(flat(a)), dict(flat(b)); m = 0.0; bad = []
    for k, v in B.items():
        if any(s in k for s in skip):
            continue
        if k not in A:
            bad.append(k); continue
        if isinstance(v, (int, float)) and not isinstance(v, bool) and v is not None:
            m = max(m, abs(A[k] - v) / max(abs(v), 1e-300))
        elif A[k] != v:
            bad.append(k)
    bad += [k for k in A if k not in B and not any(s in k for s in skip)]
    return m, bad


rows = {t: J(HERE, t, "rows.json") for t in TAGS}
kz = {t: J(HERE, t, "kzd1_dr4.json") for t in TAGS}
mw = {t: J(HERE, t, "mwr1_run.json") for t in TAGS}
tab = {t: J(HERE, f"tab_{t}.json") for t in TAGS + ("L1_MUTATE",)}
m1 = {t: J(MWS1, t, "rows.json") for t in ("mcm", "N1")}
KZC = J(ROOT, "closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_dr4.json")
MWC = J(ROOT, "closure_2026_12_04/MWR1_milky_way_rar_from_dr4/mwr1_run.json")
FTC = J(ROOT, "closure_2026_12_03/FTG1_footing_comparison_across_record/ftg1.json")
SEAL = J(ROOT, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json")
INP = J(HERE, "mws2_inputs.json")

P("MWS2 grade (criteria MWS2_CRITERIA.md, local 2d20be43f1 / origin 8bf7e3b0ef). Adopts nothing.")
P("=== controls (every census through the same hooked code path)")
mr, bad = maxrel(tab["mcm"]["predictions"], SEAL["predictions"])
mr2, bad2 = maxrel(tab["mcm"], J(MWS1, "tab_mcm.json"))
check(mr < 1e-9 and not bad and mr2 < 1e-9 and not bad2,
      f"C0 tab_mcm = sealed CFG553 predictions (max rel {mr:.1e}) and = MWS1 tab_mcm.json (max rel {mr2:.1e})")
mt, bt = maxrel(tab["N1"], J(MWS1, "tab_N1.json"))
mrr, brr = maxrel(rows["N1"], m1["N1"])
ph = {t: open(os.path.join(HERE, t, "PREDICTIONS_HASH.txt")).read().split()[0] for t in TAGS}
ph1 = open(os.path.join(MWS1, "N1", "PREDICTIONS_HASH.txt")).read().split()[0]
kz1 = J(MWS1, "N1", "kzd1_dr4.json"); mw1 = J(MWS1, "N1", "mwr1_run.json")
check(mt < 1e-9 and not bt and mrr < 1e-9 and not brr and ph["N1"] == ph1 and kz["N1"]["labels"] == kz1["labels"]
      and kz["N1"]["headline"] == kz1["headline"] and mw["N1"]["words"] == mw1["words"]
      and all(abs(mw["N1"]["a0"][r]["a0_med"] / mw1["a0"][r]["a0_med"] - 1) < 1e-9 for r in ("A", "B")),
      f"C1 N1 = MWS1 N1: tab (max rel {mt:.1e}), rows.json (max rel {mrr:.1e}), KZD1 predictions sha {ph['N1'][:12]} and labels, MWR1 words and medians")
g = rows["mcm"]["G12"]
check(round(g["canonical"]["chi2_F"], 2) == 7.72 and round(g["canonical"]["chi2_L_best"], 2) == 7.24 and round(g["canonical"]["delta"], 2) == -0.48
      and round(g["alt"]["chi2_F"], 2) == 7.01 and round(g["alt"]["chi2_L_best"], 2) == 7.24 and round(g["alt"]["delta"], 2) == 0.23
      and all(set(g[f]["mwb1_labels"].values()) == {"NOT DIAGNOSTIC"} for f in FOOTS) and all(g[f]["word"] == "PASSES" for f in FOOTS),
      "K1 G12 at mcm: LFL1 7.72 / 7.24 / -0.48 and 7.01 / 7.24 / +0.23; MWB1 all NOT DIAGNOSTIC; PASSES / PASSES")
k = rows["mcm"]["KDR4"]
check(k["canonical"]["variants"]["s1"]["kappa_best"] == 0.58 and k["alt"]["variants"]["s1"]["kappa_best"] == 0.4825
      and k["canonical"]["envelope68"] == [0.4675, 0.735] and k["alt"]["envelope68"] == [0.3875, 0.6075],
      "K2 KDR4 at mcm: 0.5800 / 0.4825, envelopes 0.4675-0.7350 / 0.3875-0.6075")
check(all(abs(rows["mcm"]["FTG1"][f]["kappa"] / FTC["direct"][f]["kappa"] - 1) < 1e-9 for f in FOOTS), "K3 FTG1 (iii) at mcm equals ftg1.json")
check(ph["mcm"] == KZC["predictions_sha256"] and kz["mcm"]["labels"] == KZC["labels"] and kz["mcm"]["headline"] == KZC["headline"],
      f"K4 KZD1 at mcm: predictions sha {ph['mcm'][:12]} = committed; labels and headline equal")
check(mw["mcm"]["words"] == MWC["words"] and all(abs(mw["mcm"]["a0"][r]["a0_med"] / MWC["a0"][r]["a0_med"] - 1) < 1e-6 for r in ("A", "B", "Bp")),
      "K5 MWR1 at mcm: words and a0 medians equal mwr1_run.json")
check(all(rows[t]["K6"] for t in TAGS), "K6 (MWS1's) census s list and B1_s1 stellar grid mass in every tab")

# K7: the shape is really used. Expected Sigma11_baryon(R0) at s1 from the density functions directly.
import contextlib, io
import lian_profile as LP
SRC = os.path.join(ROOT, "campaign_fresh_gravity", "CFG532_mw_gaia_rotation_curves", "cfg532_mw_curves.py")
src = open(SRC).read(); head = src.split("\n# ------------------------------------------------------------------ controls\n")[0]
head = head.replace("CR, CV, CE = parse_compilation(REVIEW_TEX)", "CR, CV, CE = np.array([10.0, 20.0]), np.array([220.0, 200.0]), np.array([5.0, 5.0])")
N5 = {"__file__": SRC}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(head, "cfg532_head", "exec"), N5)
GR = N5["GR"]; rst = N5["ns"]["ns"]["rho_stars_only"]; rmcm = N5["rho_mcm"]; R0 = N5["ns"]["R0"]
mg = lambda f: float(2 * np.sum(2 * math.pi * f(GR.RR, GR.ZZ) * GR.VOL))
NORM = mg(rst) / mg(LP.rho_lian)
zc = np.linspace(0.0, 1.1, 2201); Rc = np.full_like(zc, R0)
S11 = lambda f: float(2 * np.trapz(f(Rc, zc), zc) / 1e6)
gas11 = S11(lambda R, z: rmcm(R, z) - rst(R, z))
k7 = {}
for t in ("L1", "L2", "L1_MUTATE"):
    s1 = tab[t]["settings"]["s_list"][2]
    want = s1 * NORM * S11(LP.rho_lian) + gas11; mcmv = s1 * S11(rst) + gas11
    got = tab[t]["predictions"]["canonical"]["RMv"]["B1_s1"]["P3"]["Sigma11_baryon_Msun_pc2"]
    k7[t] = dict(got=got, want_lian=want, mcmillan_shape=mcmv, ok=abs(got / want - 1) < 1e-6 and abs(want / mcmv - 1) > 0.01)
    P(f"  K7 {t}: tab Sigma11_baryon(R0) {got:.4f}; Lian shape expects {want:.4f}; McMillan shape would give {mcmv:.4f}")
logs = {t: open(os.path.join(HERE, f"log_tab_{t}.txt")).read() for t in ("L1", "L2")}
check(k7["L1"]["ok"] and k7["L2"]["ok"] and all("cfg532_mw_curves.py" in v and "lian norm None" not in v for v in logs.values()),
      "K7 shape used in L1 and L2 (Sigma11 at R0 equals the Lian density, differs from McMillan's shape; CFG532 line patched, Lian norm set)")
check(not k7["L1_MUTATE"]["ok"], "MUTATE (L1_MUTATE, shape hook skipped) caught by K7: DETECTED")
ctrl = all(CHK)
P(f"controls {sum(CHK)}/{len(CHK)}" + ("" if ctrl else "  -> NO GRADE IS READ"))
if not ctrl:
    open(os.path.join(HERE, "mws2_grade.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1)


# ------------------------------------------------------------------ words
def kz_words(d, f):
    w = {r: (v["formB_kill"], v["lfl_bracket"], v["lfl_RMv"]) for r, v in d["labels"][f].items()}
    w["H"] = (d["headline"][f"H|{f}"]["label"], d["headline"][f"H|{f}"]["disc_vs_round"])
    return w


committed = {}
for f in FOOTS:
    committed[f"G12|{f}"] = "PASSES"
    committed[f"KDR4|{f}"] = "INSIDE"
    committed[f"FTG1(iii)|{f}"] = "WITHIN 2 SIGMA"
    committed[f"KZD1|{f}"] = kz_words(KZC, f)
for w in ("a0_A", "a0_B", "kernel_alt"):
    committed[f"MWR1 {w}"] = MWC["words"][w]


def word(t, key):
    r = rows[t]
    if key.startswith(("G12", "KDR4", "FTG1")):
        return r[key.split("|")[0].replace("(iii)", "")][key.split("|")[1]]["word"]
    if key.startswith("KZD1"):
        return kz_words(kz[t], key.split("|")[1])
    return mw[t]["words"][key.split(" ")[1]]


def show(t, key):
    w = word(t, key)
    if isinstance(w, str):
        return w
    c = committed[key]
    ch = {q: v for q, v in w.items() if v != c.get(q)}
    return "every label as committed" if not ch else ch


res = {}
P("\n=== HOLDS / FLIPS against the committed word (full-string); L1 = MWS2 word; L2 beside; shape effect = L1 vs MWS1 N1")
for key, cw in committed.items():
    hl = {t: ("HOLDS" if word(t, key) == cw else "FLIPS") for t in ("N1", "L1", "L2")}
    shape = "SAME AS N1" if word("L1", key) == word("N1", key) else "DIFFERS FROM N1"
    res[key] = dict(committed=cw if isinstance(cw, str) else "every label as committed", N1=hl["N1"], L1=hl["L1"], L2=hl["L2"],
                    shape_effect=shape, new={t: show(t, key) for t in ("N1", "L1", "L2")}, word=hl["L1"])
    P(f"  {key:<20} L1 {hl['L1']:<6} (L2 {hl['L2']}; N1 {hl['N1']}; shape effect {shape})")
    for t in ("L1", "L2"):
        if hl[t] == "FLIPS" or shape != "SAME AS N1":
            P(f"      {t}: {res[key]['new'][t]}")

P("\n=== numbers")
for t in ("N1", "L1", "L2"):
    r = rows[t]
    for f in FOOTS:
        gg = r["G12"][f]; kk = r["KDR4"][f]; ff = r["FTG1"][f]
        P(f"  {t} [{f}] G12 {gg['word']}: form B chi2 {gg['chi2_F']:.2f} vs predicted halo {gg['chi2_L_best']:.2f} (M200 {gg['best_mass'] / 1e12:.2f}e12), "
          f"Delta {gg['delta']:+.2f}, {gg['lfl1_vector']}; MWB1 excluded {gg['mwb1_excluded']}")
        P(f"  {t} [{f}] KDR4 kappa_best {kk['variants']['s1']['kappa_best']:.4f}, envelope {kk['envelope68'][0]:.4f}-{kk['envelope68'][1]:.4f} -> {kk['word']}; "
          f"FTG1 kappa {ff['kappa']:.3f}, z {ff['z_kappa_half']:+.2f} -> {ff['word']}")
        v = kz[t]["primary_detail"][f]["vector"]
        P(f"  {t} [{f}] KZD1 vector bracket Delta {v['lfl_bracket_delta']:+.2f}; K_z(R0,1.1) {kz[t]['scalars']['Kz11_R0'][0]:.2f}")
    for rd in ("A", "B"):
        a = mw[t]["a0"][rd]
        P(f"  {t} MWR1 a0 {rd}: median {a['a0_med']:.3e}, 3 sigma {a['lo3s']:.3e}-{a['hi3s']:.3e}, z can {a['z_canonical']:+.2f} alt {a['z_alt']:+.2f}{' EDGE' if a['edge'] else ''} -> {mw[t]['words']['a0_' + rd]}")
for t in ("L1", "L2"):
    p = os.path.join(HERE, t, "mwr1_wide.json")
    if os.path.exists(p):
        j = J(p)
        for rd in ("A", "B"):
            a = j["a0"][rd]
            P(f"  {t} MWR1 wide grid (information) a0 {rd}: median {a['a0_med']:.3e}, z can {a['z_canonical']:+.2f} alt {a['z_alt']:+.2f}{' EDGE' if a['edge'] else ''}")

# ------------------------------------------------------------------ Lean
num = {}
for t in ("L1", "L2"):
    r = rows[t]; n = num[t] = {}
    for f in FOOTS:
        n[f"g12_delta_{f}"] = round(100 * r["G12"][f]["delta"]); n[f"g12_excl_{f}"] = len(r["G12"][f]["mwb1_excluded"])
        n[f"g12_rival_{f}"] = int(r["G12"][f]["lfl1_vector"] in ("PREDICTED HALO PREFERRED", "BOTH EXCLUDED"))
        e = r["KDR4"][f]["envelope68"]; n[f"kdr4_lo_{f}"] = round(1e4 * e[0]); n[f"kdr4_hi_{f}"] = round(1e4 * e[1])
        n[f"ftg1_z_{f}"] = round(100 * r["FTG1"][f]["z_kappa_half"])
        n[f"kzd1_changed_{f}"] = sum(1 for q, w in kz_words(kz[t], f).items() if w != committed[f"KZD1|{f}"].get(q))
    for rd in ("A", "B"):
        a = mw[t]["a0"][rd]; n[f"mwr1_{rd}_lo3s"] = round(a["lo3s"] * 1e14); n[f"mwr1_{rd}_hi3s"] = round(a["hi3s"] * 1e14)
L = ["/- MWS2: the Milky Way rows on Lian+2025's own stellar profile (MWS2_CRITERIA.md; run/mws2_grade.out). decide only.",
     "Integer scales: Delta chi2 x 100 (gap -900); kappa x 1e4 (1/2 = 5000); z x 100 (2 sigma = 200); a0 x 1e14 m/s^2",
     "(canonical 9360, alt 11300). L1 = Lian shape + published normalisation (headline); L2 = APOGEE normalisation (beside).",
     f"Controls {sum(CHK)}/{len(CHK)} pass (C0, C1, K1-K7, MUTATE detected). Adopts nothing. -/", "namespace MWS2", ""]


def thm(name, prop):
    L.append(f"theorem {name} : {prop} := by decide")


for t in ("L1", "L2"):
    n = num[t]; T = t.lower()
    for f in FOOTS:
        F = f[:3]
        d, x, rv = n[f"g12_delta_{f}"], n[f"g12_excl_{f}"], n[f"g12_rival_{f}"]
        if rows[t]["G12"][f]["word"] == "PASSES":
            thm(f"{T}_g12_{F}_passes", f"(({d} : Int) > -900) ∧ ({x} = 0) ∧ ({rv} = 0)")
        else:
            thm(f"{T}_g12_{F}_fails", f"(({d} : Int) ≤ -900) ∨ ({x} > 0) ∨ ({rv} > 0)")
        lo, hi = n[f"kdr4_lo_{f}"], n[f"kdr4_hi_{f}"]
        if rows[t]["KDR4"][f]["word"] == "INSIDE":
            thm(f"{T}_kdr4_{F}_half_inside", f"{lo} ≤ 5000 ∧ 5000 ≤ {hi}")
        else:
            thm(f"{T}_kdr4_{F}_half_outside", f"5000 < {lo} ∨ {hi} < 5000")
        z = n[f"ftg1_z_{f}"]
        if rows[t]["FTG1"][f]["word"] == "WITHIN 2 SIGMA":
            thm(f"{T}_ftg1_{F}_within", f"((-200 : Int) < {z}) ∧ (({z} : Int) < 200)")
        else:
            thm(f"{T}_ftg1_{F}_outside", f"(({z} : Int) ≥ 200) ∨ (({z} : Int) ≤ -200)")
        c = n[f"kzd1_changed_{f}"]
        thm(f"{T}_kzd1_{F}_" + ("holds" if c == 0 else "flips"), f"{c} = 0" if c == 0 else f"{c} > 0")
    for rd in ("A", "B"):
        lo, hi = n[f"mwr1_{rd}_lo3s"], n[f"mwr1_{rd}_hi3s"]
        oc = f"(9360 < {lo} ∨ {hi} < 9360)"; oa = f"(11300 < {lo} ∨ {hi} < 11300)"
        w = mw[t]["words"][f"a0_{rd}"]
        if "SEPARATES THE FOOTINGS (canonical" in w:
            thm(f"{T}_mwr1_{rd}_separates_canonical_out", f"{oc} ∧ ¬{oa}")
        elif "both footings outside" in w:
            thm(f"{T}_mwr1_{rd}_both_out", f"{oc} ∧ {oa}")
        else:
            thm(f"{T}_mwr1_{rd}_neither_out", f"¬{oc} ∧ ¬{oa}")
    L.append("")
L.append("-- controls (booleans from run/mws2_grade.out)")
thm("controls_all_pass", f"{sum(CHK)} = {len(CHK)}")
L += ["end MWS2", ""]
open(os.path.join(LANE, "MWS2.lean"), "w").write("\n".join(L))
d1 = num["L1"]["g12_delta_canonical"]; g1 = rows["L1"]["G12"]["canonical"]["word"]
if g1 == "PASSES":
    mut = f"theorem l1_g12_can_fails : (({d1} : Int) ≤ -900) := by decide"; claim = f"G12 canonical FAILS on L1 (Delta {d1 / 100:+.2f} at or below -9)"
else:
    x1, r1 = num["L1"]["g12_excl_canonical"], num["L1"]["g12_rival_canonical"]
    mut = f"theorem l1_g12_can_passes : (({d1} : Int) > -900) ∧ ({x1} = 0) ∧ ({r1} = 0) := by decide"; claim = "G12 canonical PASSES on L1"
open(os.path.join(LANE, "MWS2_MUTATE.lean"), "w").write(
    f"/- MWS2 MUTATE: one L1 comparison negated: claims {claim}. Must FAIL. -/\nnamespace MWS2M\n{mut}\nend MWS2M\n")
json.dump(dict(controls_pass=ctrl, checks=CHK, k7=k7, rows=res, lean_numbers=num), open(os.path.join(HERE, "mws2_grade.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "mws2_grade.out"), "w").write("\n".join(LOG) + "\n")
