#!/usr/bin/env python3
"""Flagship v1.22 audit: every number this version introduced is read again from the file that produced it and looked for in the paper.

  python3 -B FLAGSHIP_v1_22_audit.py            writes FLAGSHIP_v1_22_audit.out
  python3 -B FLAGSHIP_v1_22_audit.py --mutate   every source number is shifted first; every entry must then fail
kappa = 1/2 is derived only inside the TVP completion and FITTED in frozen v3s. Footings never pooled. Adopts nothing.
"""
import os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..")); MUT = "--mutate" in sys.argv
rd = lambda *p: open(os.path.join(ROOT, *p), encoding="utf-8").read()
D = "closure_2026_12_21"; tex = " ".join(open(os.path.join(HERE, "kappa_half_flagship_2026.tex"), encoding="utf-8").read().split())


def one(pat, text):
    m = re.search(pat, text, re.S)
    if not m: sys.exit(f"AUDIT CANNOT READ ITS SOURCE: {pat}")
    return m.groups()


def v(x, n):   # the number moved away from zero in a --mutate run
    x = float(x); return x + (0.37 if x >= 0 else -0.37) if MUT else x
F = lambda x, n=2: f"{v(x, n):.{n}f}"
S = lambda x, n=2: f"{v(x, n):+.{n}f}"
I = lambda x: int(x) + (1 if MUT else 0)

mgr, mcc = rd(D, "MGR1_milky_way_gate_rescore", "RESULT.md"), rd(D, "MCC1_monari_cepheid_curve", "mcc1_lfl1.out")
gdc, lsc = rd(D, "GDC1_cluster_gas_decider", "RESULT.md"), rd(D, "LSC1_one_lensing_scale", "RESULT.md")
g13 = rd(D, "JCF1_joint_cluster_fit", "CARLS_DECISION_2026-12-21_G13A_NOT_DECIDED.md"); r5 = rd(D, "CLD_ten_cluster_doors", "CARLS_DECISION_2026-12-21_RULE5_AS_WRITTEN_FOR_CLUSTERS.md")
readme, cut = rd("README.md"), rd("closure_2026_12_20", "CUT2_lab_floor_regrade", "CUT2_RESULT.md")
swp = rd(D, "SWP1_every_paper_since_gaia_dr4", "RESULT.md")
gap = lambda block, foot: one(rf"### {block}\n.*?\[{foot}\] vector:.*?Delta ([-+][\d.]+);", mcc)[0]
E = []; add = lambda name, want: E.append((name, want))
c = one(r"\*\*(\d+) PASS / (\d+) FAILS / (\d+) NOT DECIDED\*\*", readme); mx = one(r"\*\*(\d+)/17\*\* \(the ten passes, G15 and G16\), with the present theory from \d+/17 to \*\*(\d+)/17", r5)
add("card, abstract", f"stands at {I(c[0])} PASS / {I(c[1])} FAILS (G0b POSTULATED, G2, G10c, G11a) / {I(c[2])} NOT DECIDED (G12, G13a, G15, G16) on each footing; the reachable maximum on the adopted rules is {I(mx[0])}/17")
add("card, highlights", f"stands at {I(c[0])} PASS / {I(c[1])} FAILS / {I(c[2])} NOT DECIDED (max {I(mx[0])}/17)")
add("card, section 7.2", f"\\textbf{{{I(c[0])} PASS / {I(c[1])} FAILS / {I(c[2])} NOT DECIDED}} on each footing. On the adopted rules the reachable maximum is \\textbf{{{I(mx[0])}/17}}")
add("maximum with the present theory", f"and {I(mx[1])}/17 with the present theory")
add("card, outlook", f"{I(c[0])} PASS / {I(c[1])} FAILS / {I(c[2])} NOT DECIDED (21 December 2026) with a reachable maximum of {I(mx[0])}/17")
a, b, h, da, db = (*one(r"Delta (-6\.\d+) \(chi2 form B (4\d\.\d), best halo (3\d\.\d)\)", mgr), *one(r"Delta (\+2\.\d+) \((3\d\.\d), 3\d\.\d\)", mgr))
add("G12, repaired speeds", f"${F(b, 1)}/{F(db, 1)}$ against ${F(h, 1)}$, a gap of ${S(a)}/{{{S(da)}}}$ where $-9$ fails")
x = one(r"χ² (7\.\d+) / (7\.\d+) against (7\.\d+)", readme); add("G12, release-day curve", f"${F(x[0])}/{F(x[1])}$ (canonical/alt) against ${F(x[2])}$")
add("G12, power", f"pass at least {I(one(r'at least (\d+) times in 100', mgr)[0])} times in 100")
add("G12, published curve, canonical", f"gap ${S(gap('curve_external', 'canonical'), 2)}$, or ${S(gap('curve_external_sys3', 'canonical'), 2)}$ with 3\\,km\\,s$^{{-1}}$ added")
add("G12, published curve, alt", f"(alt ${S(gap('curve_external', 'alt'), 2)}$, ${S(gap('curve_external_sys3', 'alt'), 2)}$)")
x = one(r"That is (\d+\.\d) \+- (\d\.\d),", swp); can, alt = ([float(q) for q in one(rf"form B {k} \| [^|]*\| (\d\.\d), (\d\.\d), (\d\.\d) sigma", swp)] for k in ("canonical", "alt"))
add("G12, the 50 kpc mass", f"its ${F(x[0], 1)}\\pm{F(x[1], 1)}$\\,km\\,s$^{{-1}}$ lies ${F(min(can), 1)}$ to ${F(max(can), 1)}\\sigma$ below the theory on canonical, short of the $3\\sigma$ line, and ${F(min(alt), 1)}$ to ${F(max(alt), 1)}\\sigma$ below it on alt")
x = one(r"\+(1\.25\d) / \+(1\.54\d) .*?\(h = (0\.\d+) / (0\.\d+)\)", readme); add("G13a, the withdrawn pass", f"$Z={S(x[0], 3)}/{{{S(x[1], 3)}}}$ ($h={F(x[2], 3)}/{F(x[3], 3)}$)")
add("G13a, signed after", f"signed {F(one(r'signed (46\.\d) h', g13)[0], 1)} hours after its number")
x = one(r"\+(0\.\d+) \+- (0\.\d+)\*\* \(median[^|]*\| (\d+) \|", gdc); add("G13a, gas offset", f"${F(x[0], 3)}\\pm{F(x[1], 3)}$\\,dex above Chandra/XMM gas on {I(x[2])} clusters")
x = one(r"A4 gas\) \| [^|]*\| \*\*\+([\d.]+) / \+([\d.]+)\*\*", lsc); add("G13a, survey calibration", f"${S(x[0])}/{{{S(x[1])}}}$ against 2")
x = one(r"measured stars, catalogue gas \| [^|]*\| \*\*\+([\d.]+) / \+([\d.]+)\*\*", lsc); add("G13a, measured stars", f"${S(x[0])}/{{{S(x[1])}}}$ with measured stars and catalogue gas")
x = one(r"to \*\*([\d.]+) meV\*\*", cut) + one(r"([\d.]+) to ([\d.]+) meV\. At the old floor", cut); add("cutoff, lower edge", f"${F(x[0], 1)}$\\,meV (${F(x[1], 1)}$--${F(x[2], 1)}$\\,meV over the registered variants)")

row = lambda g: one(rf"\\\\ {g} & ([^&]+) &", tex)[0].replace("\\newline", "").strip()
X = [("the printed words give the card's counts", (len(re.findall(r"G\d+", one(r"\\midrule (G1, [^&]+) & PASS", tex)[0])), sum(row(g).startswith("FAILS") for g in ("G0b", "G2", "G10c", "G11a")), sum(row(g).startswith("NOT") for g in ("G12", "G13a", "G15", "G16"))) == tuple(map(int, c)) if "\\midrule G1, " in tex else False),
     ("the old card is printed once, in the correction note", tex.count("11 PASS") == 1 and tex.count("14/17") == 1),
     ("no citation without its entry, no entry named twice", not ({k.strip() for g in re.findall(r"\\cite\{([^}]*)\}", tex) for k in g.split(",")} - set(re.findall(r"\\bibitem\{([^}]*)\}", tex))) and len(re.findall(r"\\bibitem\{", tex)) == len(set(re.findall(r"\\bibitem\{([^}]*)\}", tex)))),
     ("the wrong reference is gone", "Relativistic MOND theory and cosmology" not in tex and "044041" not in tex),
     ("the vote against alt is said to be fragile and not yet counted", "The vote is fragile" in tex and "this card does not count it yet" in tex and "not yet scored" in tex),
     ("frozen v3s still says FITTED", "Frozen v3s stays FITTED" in tex)]
out = [f"{'pass' if w in tex else 'FAIL'}  {n}: {w}" for n, w in E]; good = sum(w in tex for _, w in E); bad = [n for n, ok in X if not ok]
if MUT: last = f"MUTATE: {len(E) - good} of {len(E)} entries fail (every one must)"; code = int(good != 0)
else: out += [f"{'pass' if ok else 'FAIL'}  extra: {n}" for n, ok in X]; last = f"AUDIT: {good} of {len(E)} entries pass; extra checks failed: {len(bad)} of {len(X)}"; code = int(good != len(E) or bool(bad))
print("\n".join(out + [last])); open(os.path.join(HERE, "FLAGSHIP_v1_22_audit" + ("_MUTATE" if MUT else "") + ".out"), "w").write("\n".join(out + [last]) + "\n"); sys.exit(code)
