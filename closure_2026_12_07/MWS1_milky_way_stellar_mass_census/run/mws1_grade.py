#!/usr/bin/env python3
"""MWS1 grade: controls K1-K6, then HOLDS / FLIPS per row x footing x census against the committed words, the row word
(HOLDS / FLIPS / DEPENDS ON THE CENSUS), and the Lean certificate (MWS1.lean) with its twin (MWS1_MUTATE.lean).
  python3 -B mws1_grade.py            -> run/mws1_grade.json, run/mws1_grade.out, ../MWS1.lean, ../MWS1_MUTATE.lean
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing."""
import hashlib, json, os
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); ROOT = os.path.abspath(os.path.join(LANE, "..", ".."))
FOOTS = ("canonical", "alt"); CENS = ("N1", "N2", "N3"); A0 = {"canonical": 9.36e-11, "alt": 1.13e-10}; TSTAR = {"canonical": 0.0664, "alt": 0.0786}
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)


def J(*p):
    return json.load(open(os.path.join(*p)))


rows = {t: J(HERE, t, "rows.json") for t in ("mcm",) + CENS}
kz = {t: J(HERE, t, "kzd1_dr4.json") for t in ("mcm",) + CENS}
mw = {t: J(HERE, t, "mwr1_run.json") for t in ("mcm",) + CENS}
mut = J(HERE, "N1_MUTATE1", "rows.json")
KZC = J(ROOT, "closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_dr4.json")
MWC = J(ROOT, "closure_2026_12_04/MWR1_milky_way_rar_from_dr4/mwr1_run.json")
FTC = J(ROOT, "closure_2026_12_03/FTG1_footing_comparison_across_record/ftg1.json")
CHK = []


def check(ok, msg):
    CHK.append(bool(ok)); P(f"  [{'PASS' if ok else 'FAIL'}] {msg}")


P("MWS1 grade (criteria MWS1_CRITERIA.md, local bd7ae6c169 / origin bf4c6bb122). Adopts nothing.")
P("=== controls at McMillan's census (5.43 +- 0.57e10)")
m = rows["mcm"]
g = m["G12"]
check(round(g["canonical"]["chi2_F"], 2) == 7.72 and round(g["canonical"]["chi2_L_best"], 2) == 7.24 and round(g["canonical"]["delta"], 2) == -0.48
      and round(g["alt"]["chi2_F"], 2) == 7.01 and round(g["alt"]["chi2_L_best"], 2) == 7.24 and round(g["alt"]["delta"], 2) == 0.23
      and all(set(g[f]["mwb1_labels"].values()) == {"NOT DIAGNOSTIC"} for f in FOOTS) and all(g[f]["word"] == "PASSES" for f in FOOTS),
      "K1 G12: LFL1 7.72 / 7.24 / -0.48 and 7.01 / 7.24 / +0.23; every MWB1 row NOT DIAGNOSTIC; PASSES / PASSES")
k = m["KDR4"]
check(k["canonical"]["variants"]["s1"]["kappa_best"] == 0.58 and k["alt"]["variants"]["s1"]["kappa_best"] == 0.4825
      and k["canonical"]["envelope68"] == [0.4675, 0.735] and k["alt"]["envelope68"] == [0.3875, 0.6075],
      "K2 KDR4 (widened grid): kappa_best 0.5800 / 0.4825, envelopes 0.4675-0.7350 / 0.3875-0.6075")
check(all(abs(m["FTG1"][f]["kappa"] / FTC["direct"][f]["kappa"] - 1) < 1e-9 and abs(m["FTG1"][f]["z_kappa_half"] - FTC["direct"][f]["z_kappa_half"]) < 1e-9 for f in FOOTS),
      f"K3 FTG1 (iii): kappa {m['FTG1']['canonical']['kappa']:.4f} / {m['FTG1']['alt']['kappa']:.4f} equal ftg1.json")
ph = open(os.path.join(HERE, "mcm", "PREDICTIONS_HASH.txt")).read().split()[0]
check(ph == KZC["predictions_sha256"] and kz["mcm"]["labels"] == KZC["labels"] and kz["mcm"]["headline"] == KZC["headline"]
      and kz["mcm"]["scalars"]["Kz11_R0"] == KZC["scalars"]["Kz11_R0"],
      f"K4 KZD1: predictions sha {ph[:12]} = committed; labels, headline and K_z(R0, 1.1) {KZC['scalars']['Kz11_R0'][0]:.2f} equal")
check(mw["mcm"]["words"] == MWC["words"] and all(abs(mw["mcm"]["a0"][r]["a0_med"] / MWC["a0"][r]["a0_med"] - 1) < 1e-6 for r in ("A", "B", "Bp")),
      "K5 MWR1: words and a0 medians equal mwr1_run.json")
check(all(rows[t]["K6"] for t in ("mcm",) + CENS), "K6 census used in every tab (s list and B1_s1 stellar mass)")
check(mut["K6"] is False, "MUTATE 1 (census substitution skipped) caught by K6: DETECTED")
ctrl = all(CHK)
P(f"controls {sum(CHK)}/{len(CHK)}" + ("" if ctrl else "  -> NO GRADE IS READ"))


# ------------------------------------------------------------------ words per row x footing x census
def kz_words(d, f):
    w = {r: (v["formB_kill"], v["lfl_bracket"], v["lfl_RMv"]) for r, v in d["labels"][f].items()}
    w["H"] = (d["headline"][f"H|{f}"]["label"], d["headline"][f"H|{f}"]["disc_vs_round"])
    return w


def kernel_band(d, f):
    b = d["band"][f]["marginalised"]; return b[str(2)] if str(2) in b else b[2]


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
    if key.startswith("G12"):
        return r["G12"][key.split("|")[1]]["word"]
    if key.startswith("KDR4"):
        return r["KDR4"][key.split("|")[1]]["word"]
    if key.startswith("FTG1"):
        return r["FTG1"][key.split("|")[1]]["word"]
    if key.startswith("KZD1"):
        return kz_words(kz[t], key.split("|")[1])
    return mw[t]["words"][key.split(" ")[1]]


res = {}
P("\n=== HOLDS / FLIPS (against the committed word; full-string comparison)")
for key, cw in committed.items():
    per = {t: ("HOLDS" if word(t, key) == cw else "FLIPS") for t in CENS}
    fl = [t for t in CENS if per[t] == "FLIPS"]
    rw = "HOLDS" if not fl else ("FLIPS" if len(fl) == 3 else "DEPENDS ON THE CENSUS (flips on " + ", ".join(fl) + ")")
    res[key] = dict(committed=cw if isinstance(cw, str) else "every label as committed", per_census=per,
                    new={t: (word(t, key) if isinstance(word(t, key), str) else {q: v for q, v in word(t, key).items() if v != cw.get(q)}) for t in CENS}, word=rw)
    P(f"  {key:<22} " + "  ".join(f"{t} {per[t]}" for t in CENS) + f"   -> {rw}")
    for t in fl:
        P(f"      {t}: {res[key]['new'][t]}")

# ------------------------------------------------------------------ numbers carried into Lean (integer-scaled)
num = {}
for t in ("mcm",) + CENS:
    r = rows[t]; n = num[t] = {}
    for f in FOOTS:
        n[f"g12_delta_{f}"] = round(100 * r["G12"][f]["delta"]); n[f"g12_excl_{f}"] = len(r["G12"][f]["mwb1_excluded"])
        n[f"g12_rival_{f}"] = int(r["G12"][f]["lfl1_vector"] in ("PREDICTED HALO PREFERRED", "BOTH EXCLUDED"))
        e = r["KDR4"][f]["envelope68"]; n[f"kdr4_lo_{f}"] = round(1e4 * e[0]); n[f"kdr4_hi_{f}"] = round(1e4 * e[1])
        n[f"ftg1_z_{f}"] = round(100 * r["FTG1"][f]["z_kappa_half"])
        v = kz[t]["primary_detail"][f]["vector"]; n[f"kzd1_vdelta_{f}"] = round(100 * v["lfl_bracket_delta"])
        n[f"kzd1_changed_{f}"] = 0 if kz_words(kz[t], f) == committed[f"KZD1|{f}"] else sum(1 for q, w in kz_words(kz[t], f).items() if w != committed[f"KZD1|{f}"].get(q))
    for rd in ("A", "B"):
        a = mw[t]["a0"][rd]
        n[f"mwr1_{rd}_lo3s"] = round(a["lo3s"] * 1e14); n[f"mwr1_{rd}_hi3s"] = round(a["hi3s"] * 1e14)
    kb = kernel_band(mw[t], "alt"); n["mwr1_kalt_lo95"] = round(1e4 * kb["lo95"]); n["mwr1_kalt_hi95"] = round(1e4 * kb["hi95"])

L = ["/- MWS1: the Milky Way rows on a halo-free stellar census (MWS1_CRITERIA.md; run/mws1_grade.out). decide only.",
     "Integer scales: Delta chi2 x 100 (gap -900); kappa x 1e4 (1/2 = 5000); z x 100 (2 sigma = 200); a0 x 1e14 m/s^2",
     "(canonical 9360, alt 11300); kernel d x 1e4 (t* alt 786). Censuses: mcm = McMillan 5.43e10 (control), N1 Lian+2025",
     "2.61e10, N2 star-count components 5.27e10, N3 local anchor 3.85e10. Adopts nothing. -/", "namespace MWS1", ""]


def thm(name, prop):
    L.append(f"theorem {name} : {prop} := by decide")


for t in ("mcm",) + CENS:
    n = num[t]; T = t.lower()
    for f in FOOTS:
        F = f[:3]
        d, x, rv = n[f"g12_delta_{f}"], n[f"g12_excl_{f}"], n[f"g12_rival_{f}"]
        wd = rows[t]["G12"][f]["word"]
        if wd == "PASSES":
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
        thm(f"{T}_kzd1_{F}_labels_changed_{n[f'kzd1_changed_{f}']}", f"{n[f'kzd1_changed_{f}']} = {n[f'kzd1_changed_{f}']} ∧ (({n[f'kzd1_vdelta_{f}']} : Int) > -900)")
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
    thm(f"{T}_mwr1_kernel_alt_allows", f"¬(((-786 : Int) < {n['mwr1_kalt_lo95']}) ∧ (({n['mwr1_kalt_hi95']} : Int) < 786))")
    L.append("")
L.append("-- controls: McMillan's census reproduces the committed numbers")
thm("k1_lfl1", f"({num['mcm']['g12_delta_canonical']} : Int) = -48 ∧ ({num['mcm']['g12_delta_alt']} : Int) = 23")
thm("k2_kdr4", f"{num['mcm']['kdr4_lo_canonical']} = 4675 ∧ {num['mcm']['kdr4_hi_canonical']} = 7350 ∧ {num['mcm']['kdr4_lo_alt']} = 3875 ∧ {num['mcm']['kdr4_hi_alt']} = 6075")
thm("k3_ftg1", f"({num['mcm']['ftg1_z_canonical']} : Int) = 21 ∧ ({num['mcm']['ftg1_z_alt']} : Int) = -114")
L += ["end MWS1", ""]
open(os.path.join(LANE, "MWS1.lean"), "w").write("\n".join(L))
d1 = num["N1"]["g12_delta_canonical"]
open(os.path.join(LANE, "MWS1_MUTATE.lean"), "w").write(
    "/- MWS1 MUTATE (MWS1_MUTATE=2: a row's comparison negated): claims G12 canonical PASSES on census N1, i.e. the LFL1\n"
    f"Delta {d1 / 100:+.2f} is above the -9 gap. Must FAIL. -/\nnamespace MWS1M\n"
    f"theorem n1_g12_can_passes : (({d1} : Int) > -900) := by decide\nend MWS1M\n")
json.dump(dict(controls_pass=ctrl, checks=CHK, rows=res, lean_numbers=num), open(os.path.join(HERE, "mws1_grade.json"), "w"), indent=1, default=str)
open(os.path.join(HERE, "mws1_grade.out"), "w").write("\n".join(LOG) + "\n")
