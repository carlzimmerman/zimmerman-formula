#!/usr/bin/env python3
"""Flagship v1.22 audit: every number this version introduced is read again from the file that produced it and looked for in the paper.

  python3 -B FLAGSHIP_v1_22_audit.py            writes FLAGSHIP_v1_22_audit.out
  python3 -B FLAGSHIP_v1_22_audit.py --mutate   every source number is shifted first; every entry must then fail
kappa = 1/2 is derived only inside the TVP completion and FITTED in frozen v3s. Footings never pooled. Adopts nothing.
"""
import json, os, re, subprocess, sys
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
cut = rd("closure_2026_12_20", "CUT2_lab_floor_regrade", "CUT2_RESULT.md")
swp = rd(D, "SWP1_every_paper_since_gaia_dr4", "RESULT.md")
dec, who, reach = (rd(D, "MGR1_milky_way_gate_rescore", f) for f in ("CARLS_DECISION_2026-12-22_G12_ALT_FAILS.md", "CARLS_DECISION_2026-12-21b_G12_WHO_DECIDES.md", "g12_reach.out"))
rerun, dil = rd("closure_2026_12_02", "DR4MWV1_milky_way_blind_rerun", "BLIND_RERUN.md"), rd("closure_2026_12_20", "DR4LIT6_scan_and_mwb1_score", "RESULT.md")
rhoc, sun = rd(D, "RHOC1_critical_density_regrade", "RESULT.md"), rd(D, "SUN1_solar_motion_test", "RESULT.md")
gap = lambda block, foot: one(rf"### {block}\n.*?\[{foot}\] vector:.*?Delta ([-+][\d.]+);", mcc)[0]
E = []; add = lambda name, want: E.append((name, want))
c = one(r"canonical: \*\*(\d+) PASS / (\d+) FAILS\*\* \(G0b, G2, G10c, G11a\) \*\*/ (\d+) NOT DECIDED\*\* \(G12, G13a, G15, G16\)", dec)
al = one(r"alt: \*\*(\d+) PASS / (\d+) FAILS\*\* \(G0b, G2, G10c, G11a, G12\) \*\*/ (\d+) NOT DECIDED\*\* \(G13a, G15, G16\)", dec)
mx = one(r"adopted rules: nine passes \+ G15 \+ G16 = (\d+)/17; present theory: nine passes \+ G15 = (\d+)/17", reach)
C, A, M = f"{I(c[0])} PASS / {I(c[1])} FAILS / {I(c[2])} NOT DECIDED", " / ".join(str(I(q)) for q in al), f"{I(mx[0])}/17"
add("card, abstract", f"stands at {I(c[0])} PASS / {I(c[1])} FAILS (G0b POSTULATED, G2, G10c, G11a) / {I(c[2])} NOT DECIDED (G12, G13a, G15, G16) on the canonical footing and at {A} on the alt footing, where G12 fails too")
add("maximum, abstract", f"the reachable maximum on the adopted rules is {M} on each, and 17/17 is unreachable")
add("card, highlights", f"stands at {C} on the canonical footing and {A} on alt (max {M} on each)")
add("card, correction note", f"The card is now {I(c[0])} / {I(c[1])} / {I(c[2])} on canonical and {A} on alt, and the maximum is {M} on each")
add("card, section 7.2", f"\\textbf{{{C}}} on the canonical footing and \\textbf{{{I(al[0])} PASS / {I(al[1])} FAILS / {I(al[2])} NOT DECIDED}} on the alt footing, where G12 fails too. On the adopted rules the reachable maximum is \\textbf{{{M}}} on each footing")
add("maximum with the present theory", f"and {I(mx[1])}/17 with the present theory")
add("card, outlook", f"{C} on the canonical footing and {A} on alt (22 December 2026), with a reachable maximum of {M} on each")
a, b, h, da, db = (*one(r"Delta (-6\.\d+) \(chi2 form B (4\d\.\d), best halo (3\d\.\d)\)", mgr), *one(r"Delta (\+2\.\d+) \((3\d\.\d), 3\d\.\d\)", mgr))
add("G12, repaired speeds", f"${F(b, 1)}/{F(db, 1)}$ against ${F(h, 1)}$, a gap of ${S(a)}/{{{S(da)}}}$ where $-9$ fails")
x = one(r"form B (7\.\d+) / (7\.\d+); predicted halo [\d.]+ / [\d.]+ / (7\.\d+) / [\d.]+", rerun); add("G12, release-day curve", f"${F(x[0])}/{F(x[1])}$ (canonical/alt) against ${F(x[2])}$")
add("G12, power", f"pass at least {I(one(r'at least (\d+) times in 100', mgr)[0])} times in 100")
add("G12, published curve, canonical", f"gap ${S(gap('curve_external', 'canonical'), 2)}$, or ${S(gap('curve_external_sys3', 'canonical'), 2)}$ with 3\\,km\\,s$^{{-1}}$ added")
add("G12, published curve, alt", f"(alt ${S(gap('curve_external', 'alt'), 2)}$, ${S(gap('curve_external_sys3', 'alt'), 2)}$)")
x = one(r"V\(20 kpc\) = (\d+\.\d) \+- (\d\.\d) km/s lies (\d\.\d) sigma above form B canonical and (\d\.\d) above alt", who); y = one(r"Dillamore et al\.'s (\d+\.\d) ± (\d\.\d) km/s, which does qualify, sits (\d\.\d)σ \(canonical\) and (\d\.\d)σ \(alt\)", dil)
add("G12, the two speeds at 20 kpc", f"${F(x[0], 1)}\\pm{F(x[1], 1)}$\\,km\\,s$^{{-1}}$ \\cite{{Monari2026}} by ${F(x[2], 1)}\\sigma$, a vote against it, and ${F(y[0], 1)}\\pm{F(y[1], 1)}$ \\cite{{Dillamore2026}} by ${F(y[2], 1)}\\sigma$, short of the $3\\sigma$ line (alt ${F(x[3], 1)}\\sigma$, ${F(y[3], 1)}\\sigma$)")
x = one(r"That is (\d+\.\d) \+- (\d\.\d),", swp); can, alt = ([float(q) for q in one(rf"form B {k} \| [^|]*\| (\d\.\d), (\d\.\d), (\d\.\d) sigma", swp)] for k in ("canonical", "alt"))
add("G12, the 50 kpc mass", f"means ${F(x[0], 1)}\\pm{F(x[1], 1)}$\\,km\\,s$^{{-1}}$, ${F(min(can), 1)}$ to ${F(max(can), 1)}\\sigma$ below the theory on canonical and ${F(min(alt), 1)}$ to ${F(max(alt), 1)}\\sigma$ below it on alt, so the row FAILS on alt since 2026-12-22")
fit = rd(D, "SWP1_every_paper_since_gaia_dr4", "addendum_a", "swp1a_fit.out"); x = one(r"star counts at (\d\.\d+), but the formula it puts it in gives only (\d\.\d) to (\d\.\d) at 35 to 50 kpc", dec); line = one(r"line for the vote on alt: (\d+\.\d) km/s", fit)[0]
case = [float(q) for q in re.findall(r"part [ab], scale \d+ kpc: x [\d.]+ +-> +(\d+\.\d) km/s, above the line", fit)]
add("G12, why that vote is fragile", f"fixes the outer slope of its star counts at ${F(x[0])}$, but its formula gives only ${F(x[1], 1)}$ to ${F(x[2], 1)}$ at $35$ to $50$\\,kpc. With the counts it cites, the same star speeds would give ${F(min(case), 0)}$ to ${F(max(case), 0)}$\\,km\\,s$^{{-1}}$, and the vote needs ${F(line, 1)}$ or less, so it would probably go. That is not certain")
x = [float(q) for q in one(r"Cepheids \+(\d+\.\d) \+- 1\.5 \(alt \+(\d+\.\d) \+- 1\.5\), giants \+(\d+\.\d) \+- 2\.7 \(alt \+(\d+\.\d) \+- 2\.7\)", mgr) + one(r"\| canonical \| \+(\d+\.\d) \+- 3\.5 [^|]*\| \+(\d+\.\d)", sun) + one(r"\| alt \| \+(\d+\.\d) \+- 3\.5 [^|]*\| \+(\d+\.\d)", sun)]
add("the outer excess", f"the excess over the theory grows by ${F(min(x), 0)}$ to ${F(max(x), 0)}$\\,km\\,s$^{{-1}}$ beyond $12$\\,kpc on either footing")
x = one(r'"\+(1\.25\d) / \+(1\.54\d)" printed for G13a.*?\(h = (0\.\d+) / (0\.\d+)\) on the canonical footing', rhoc); add("G13a, the withdrawn pass", f"$Z={S(x[0], 3)}/{{{S(x[1], 3)}}}$ ($h={F(x[2], 3)}/{F(x[3], 3)}$)")
add("G13a, signed after", f"signed {F(one(r'signed (46\.\d) h', g13)[0], 1)} hours after its number")
x = one(r"\+(0\.\d+) \+- (0\.\d+)\*\* \(median[^|]*\| (\d+) \|", gdc); add("G13a, gas offset", f"${F(x[0], 3)}\\pm{F(x[1], 3)}$\\,dex above Chandra/XMM gas on {I(x[2])} clusters")
x = one(r"A4 gas\) \| [^|]*\| \*\*\+([\d.]+) / \+([\d.]+)\*\*", lsc); add("G13a, survey calibration", f"${S(x[0])}/{{{S(x[1])}}}$ against 2")
x = one(r"measured stars, catalogue gas \| [^|]*\| \*\*\+([\d.]+) / \+([\d.]+)\*\*", lsc); add("G13a, measured stars", f"${S(x[0])}/{{{S(x[1])}}}$ with measured stars and catalogue gas")
x = one(r"to \*\*([\d.]+) meV\*\*", cut) + one(r"([\d.]+) to ([\d.]+) meV\. At the old floor", cut); add("cutoff, lower edge", f"${F(x[0], 1)}$\\,meV (${F(x[1], 1)}$--${F(x[2], 1)}$\\,meV over the registered variants)")

row = lambda g: one(rf"\\\\ {g} & ([^&]+) &", tex)[0].replace("\\newline", "").strip()
fig = " ".join(subprocess.run(["pdftotext", "-layout", os.path.join(HERE, "figures", "fig_gateboard.pdf"), "-"], capture_output=True, text=True).stdout.replace("·", " ").split())
npass = len(re.findall(r"G\d+", one(r"\\midrule (G1, [^&]+) & PASS", tex)[0])); nfail = sum(row(g).startswith("FAILS") for g in ("G0b", "G2", "G10c", "G11a")); nnd = sum(row(g).startswith("NOT DECIDED") for g in ("G13a", "G15", "G16"))
split = row("G12").split() == ["NOT", "DECIDED", "(canonical),", "FAILS", "(alt)"]
new = json.load(open(os.path.join(HERE, "FLAGSHIP_v1_22.zenodo.json"), encoding="utf-8"))["metadata"]["description"]; allc = re.findall(r"(\d+) PASS[^/<]*/ (\d+) FAILS / (\d+) NOT DECIDED", new); tail = new[new.rindex("The paper also states"):]; new = new.split("<b>Version 1.21")[0]
X = [("the printed words give each footing's counts", split and (npass, nfail, nnd + 1) == tuple(map(int, c)) and (npass, nfail + 1, nnd) == tuple(map(int, al))),
     ("the figure prints the same card, maximum and date", all(w in fig for w in (f"canonical: {c[0]} PASS {c[1]} FAILS (G0b POSTULATED, G2, G10c, G11a) {c[2]} NOT DECIDED (G12, G13a, G15, G16)", f"alt: {al[0]} PASS {al[1]} FAILS (the same four and G12) {al[2]} NOT DECIDED (G13a, G15, G16)", f"Reachable maximum {mx[0]}/17 on each footing", "gate card at 2026-12-22"))),
     ("the record description prints the same card and maximum", f"reads {c[0]} PASS / {c[1]} FAILS / {c[2]} NOT DECIDED on the canonical footing and {al[0]} PASS / {al[1]} FAILS / {al[2]} NOT DECIDED on the alt footing, and the reachable maximum is {mx[0]} out of 17 on each" in new),
     ("every other card in the description is this one, the closing paragraph included", sorted(set(allc)) == sorted({("11", "4", "2"), tuple(c), tuple(al)}) and allc.count(("11", "4", "2")) == 1 and f"at 22 December 2026: {c[0]} PASS / {c[1]} FAILS / {c[2]} NOT DECIDED on the canonical footing and {al[0]} PASS / {al[1]} FAILS / {al[2]} NOT DECIDED on the alt footing" in tail),
     ("the maximum of 21 December is gone", not any("12/17" in q or "12 out of 17" in q for q in (tex, fig, new))),
     ("the old card is printed once, in the correction note", tex.count("11 PASS") == 1 and tex.count("14/17") == 1),
     ("no citation without its entry, no entry named twice", not ({k.strip() for g in re.findall(r"\\cite\{([^}]*)\}", tex) for k in g.split(",")} - set(re.findall(r"\\bibitem\{([^}]*)\}", tex))) and len(re.findall(r"\\bibitem\{", tex)) == len(set(re.findall(r"\\bibitem\{([^}]*)\}", tex)))),
     ("the wrong reference is gone", "Relativistic MOND theory and cosmology" not in tex and "044041" not in tex),
     ("the vote against alt counts, and is said to be fragile", tex.count("That vote is fragile") == 2 and "not count it yet" not in tex and "not yet scored" not in tex and "it does not change the word" in tex),
     ("what speaks against the note is said: the lowest case is within the error, the radial speeds prefer the printed formula", len(case) == 4 and 0 < min(case) - float(line) < float(one(r"\n      C    beta [^\n]*V \d+\.\d \+- (\d\.\d) km/s", fit)[0])
          and [int(c) > max(int(a), int(b)) for a, b, c in re.findall(r"measured, kept +beta 0\.\d: P10 chi2 (\d+) at \d+ km/s, P20 chi2 (\d+) at \d+ km/s, C chi2 (\d+)", fit)] == [True] * 3
          and "the lowest case clears the line by less than the error of the calculation, and the measured radial speeds fit the printed formula better than the cited counts" in tex),
     ("frozen v3s still says FITTED", "Frozen v3s stays FITTED" in tex)]
out = [f"{'pass' if w in tex else 'FAIL'}  {n}: {w}" for n, w in E]; good = sum(w in tex for _, w in E); bad = [n for n, ok in X if not ok]
if MUT: last = f"MUTATE: {len(E) - good} of {len(E)} entries fail (every one must)"; code = int(good != 0)
else: out += [f"{'pass' if ok else 'FAIL'}  extra: {n}" for n, ok in X]; last = f"AUDIT: {good} of {len(E)} entries pass; extra checks failed: {len(bad)} of {len(X)}"; code = int(good != len(E) or bool(bad))
print("\n".join(out + [last])); open(os.path.join(HERE, "FLAGSHIP_v1_22_audit" + ("_MUTATE" if MUT else "") + ".out"), "w").write("\n".join(out + [last]) + "\n"); sys.exit(code)
