#!/usr/bin/env python3
"""Flagship v1.23 audit: every number this version introduced or still leans on in its gate card is read again from the file that
produced it and looked for in the paper.

  python3 -B FLAGSHIP_v1_23_audit.py            writes FLAGSHIP_v1_23_audit.out
  python3 -B FLAGSHIP_v1_23_audit.py --mutate   every source number is shifted first; every entry must then fail
kappa = 1/2 is derived only inside the TVP completion and FITTED in frozen v3s. Footings never pooled. Adopts nothing.
"""
import json, math, os, re, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", "..")); MUT = "--mutate" in sys.argv
rd = lambda *p: open(os.path.join(ROOT, *p), encoding="utf-8").read()
js = lambda *p: json.load(open(os.path.join(ROOT, *p), encoding="utf-8"))
tex = " ".join(open(os.path.join(HERE, "kappa_half_flagship_2026.tex"), encoding="utf-8").read().split())


def one(pat, text):
    m = re.search(pat, text, re.S)
    if not m: sys.exit(f"AUDIT CANNOT READ ITS SOURCE: {pat}")
    return m.groups()


def v(x, n=2):   # the number moved away from zero in a --mutate run, by more where it is printed as a whole number
    x = float(x); d = 0.37 if n else 1.37; return x + (d if x >= 0 else -d) if MUT else x
F = lambda x, n=2: f"{v(x, n):.{n}f}"
S = lambda x, n=2: f"{v(x, n):+.{n}f}"
I = lambda x: int(x) + (1 if MUT else 0)
E = []; add = lambda name, want: E.append((name, want))
D, D22, KM = "closure_2026_12_21", "closure_2026_12_22", "\\,km\\,s$^{-1}$"

# ---------------------------------------------------------------- 1. the gate card
G = "MGR1_milky_way_gate_rescore"
dec, reach, dens = rd(D, G, "CARLS_DECISION_2026-12-26_G12_DENSITY_COUNTS.md"), rd(D, G, "g12_reach.out"), rd(D, G, "g12_density.out")
c = one(r"canonical: \*\*(\d+) PASS / (\d+) FAILS\*\* \(G0b, G2, G10c, G11a, G12\) \*\*/ (\d+) NOT DECIDED\*\* \(G13a, G15, G16\)", dec)
al = one(r"alt: \*\*(\d+) PASS / (\d+) FAILS\*\* \(the same five\) \*\*/ (\d+) NOT DECIDED\*\*", dec)
mx = one(r"adopted rules: nine passes \+ G15 \+ G16 = (\d+)/17; present theory: nine passes \+ G15 = (\d+)/17", reach)
mx2 = one(r"reachable maximum stays (\d+)/17\*\* on the adopted rules and \*\*(\d+)/17\*\* with the present theory", dec)
C, M = f"{I(c[0])} PASS / {I(c[1])} FAILS / {I(c[2])} NOT DECIDED", f"{I(mx[0])}/17"
add("card, abstract", f"stands at {I(c[0])} PASS / {I(c[1])} FAILS (G0b POSTULATED, G2, G10c, G11a, G12) / {I(c[2])} NOT DECIDED (G13a, G15, G16) on each footing since 26 December 2026")
add("maximum, abstract", f"The reachable maximum on the adopted rules is {M}, and 17/17 is unreachable")
add("card, highlights", f"the gate card stands at {C} on each footing (max {M})")
add("card, correction note", f"\\emph{{The gate card}} is now {C} on each footing. Since 26 December gate G12 also counts")
add("card, section 7.2", f"\\textbf{{{C}}} on each footing. On the adopted rules the reachable maximum is \\textbf{{{M}}} on each footing")
add("maximum with the present theory", f"and {I(mx[1])}/17 with the present theory")
add("card, outlook", f"{C} on each footing (26 December 2026), with a reachable maximum of {M}")

# ---------------------------------------------------------------- 2. G12
mgr, mcc = rd(D, G, "RESULT.md"), rd(D, "MCC1_monari_cepheid_curve", "mcc1_lfl1.out")
swp, who, sun = rd(D, "SWP1_every_paper_since_gaia_dr4", "RESULT.md"), rd(D, G, "CARLS_DECISION_2026-12-21b_G12_WHO_DECIDES.md"), rd(D, "SUN1_solar_motion_test", "RESULT.md")
alt22, fit = rd(D, G, "CARLS_DECISION_2026-12-22_G12_ALT_FAILS.md"), rd(D, "SWP1_every_paper_since_gaia_dr4", "addendum_a", "swp1a_fit.out")
rerun, dil = rd("closure_2026_12_02", "DR4MWV1_milky_way_blind_rerun", "BLIND_RERUN.md"), rd("closure_2026_12_20", "DR4LIT6_scan_and_mwb1_score", "RESULT.md")
lit7 = rd("deepseek_push", "AGENTS_2026_12_21_DR4_SWING2", "DR4LIT7_third_party_dr4_mw_score", "RESULT.md")
oc1 = rd("closure_2026_12_18", "DR4OC1_v1_3_correction", "DR4OC1_v1_3_correction_2026.tex")
gap = lambda block, foot: one(rf"### {block}\n.*?\[{foot}\] vector:.*?Delta ([-+][\d.]+);", mcc)[0]
a, b, h, da, db = (*one(r"Delta (-6\.\d+) \(chi2 form B (4\d\.\d), best halo (3\d\.\d)\)", mgr), *one(r"Delta (\+2\.\d+) \((3\d\.\d), 3\d\.\d\)", mgr))
add("G12, repaired speeds", f"${F(b, 1)}/{F(db, 1)}$ against ${F(h, 1)}$, a gap of ${S(a)}/{{{S(da)}}}$ where $-9$ fails")
x = one(r"form B (7\.\d+) / (7\.\d+); predicted halo [\d.]+ / [\d.]+ / (7\.\d+) / [\d.]+", rerun)
add("G12, release-day curve", f"${F(x[0])}/{F(x[1])}$ (canonical/alt) against ${F(x[2])}$")
add("G12, power", f"pass at least {I(one(r'at least (\d+) times in 100', mgr)[0])} times in 100")
add("G12, published curve, canonical", f"gap ${S(gap('curve_external', 'canonical'))}$, or ${S(gap('curve_external_sys3', 'canonical'))}$ with 3{KM} added")
add("G12, published curve, alt", f"(alt ${S(gap('curve_external', 'alt'))}$, ${S(gap('curve_external_sys3', 'alt'))}$)")
x = one(r"V\(20 kpc\) = (\d+\.\d) \+- (\d\.\d) km/s lies (\d\.\d) sigma above form B canonical and (\d\.\d) above alt", who)
y = one(r"Dillamore et al\.'s (\d+\.\d) ± (\d\.\d) km/s, which does qualify, sits (\d\.\d)σ \(canonical\) and (\d\.\d)σ \(alt\)", dil)
add("G12, the two speeds at 20 kpc", f"${F(x[0], 1)}\\pm{F(x[1], 1)}${KM} \\cite{{Monari2026}} by ${F(x[2], 1)}\\sigma$, a vote against it, and ${F(y[0], 1)}\\pm{F(y[1], 1)}$ \\cite{{Dillamore2026}} by ${F(y[2], 1)}\\sigma$ (alt ${F(x[3], 1)}\\sigma$, ${F(y[3], 1)}\\sigma$)")
x = one(r"That is (\d+\.\d) \+- (\d\.\d),", swp); can, alt = ([float(q) for q in one(rf"form B {k} \| [^|]*\| (\d\.\d), (\d\.\d), (\d\.\d) sigma", swp)] for k in ("canonical", "alt"))
add("G12, the 50 kpc mass", f"means ${F(x[0], 1)}\\pm{F(x[1], 1)}${KM}, ${F(min(alt), 1)}$ to ${F(max(alt), 1)}\\sigma$ below the theory (canonical ${F(min(can), 1)}$ to ${F(max(can), 1)}\\sigma$), since 2026-12-22")
x = one(r"star counts at (\d\.\d+), but the formula it puts it in gives only (\d\.\d) to (\d\.\d) at 35 to 50 kpc", alt22); line = one(r"line for the vote on alt: (\d+\.\d) km/s", fit)[0]
case = [float(q) for q in re.findall(r"part [ab], scale \d+ kpc: x [\d.]+ +-> +(\d+\.\d) km/s, above the line", fit)]
add("G12, why the alt vote is fragile", f"fixes the outer slope of its star counts at ${F(x[0])}$, but its formula gives only ${F(x[1], 1)}$ to ${F(x[2], 1)}$ at $35$ to $50$\\,kpc. With the counts it cites, the same star speeds would give ${F(min(case), 0)}$ to ${F(max(case), 0)}${KM}, and the vote needs ${F(line, 1)}$ or less, so it would probably go. That is not certain")
x = [float(q) for q in one(r"Cepheids \+(\d+\.\d) \+- 1\.5 \(alt \+(\d+\.\d) \+- 1\.5\), giants \+(\d+\.\d) \+- 2\.7 \(alt \+(\d+\.\d) \+- 2\.7\)", mgr) + one(r"\| canonical \| \+(\d+\.\d) \+- 3\.5 [^|]*\| \+(\d+\.\d)", sun) + one(r"\| alt \| \+(\d+\.\d) \+- 3\.5 [^|]*\| \+(\d+\.\d)", sun)]
add("G12, the outer excess", f"the excess over the theory grows by ${F(min(x), 0)}$ to ${F(max(x), 0)}${KM} beyond $12$\\,kpc on either footing")
rho = one(r"the density is (0\.\d+) \+- (0\.\d+) solar masses per cubic parsec \(Khoperskov et al\., arXiv:2612\.26826\)", dens)
dc, da2 = (one(rf"\[{k} *\] speeds only: [A-Z ]+\. The density lies (\d\.\d+) sigma from the nearest", dens)[0] for k in ("canonical", "alt")); fast = one(r"exclusion also holds on alt \((\d\.\d+)σ\)", lit7)[0]
add("G12, the density near the Sun", f"${F(rho[0], 4)}\\pm{F(rho[1], 4)}\\,M_\\odot\\,\\mathrm{{pc}}^{{-3}}$, ${F(dc)}\\sigma$ above the nearest value sealed for the theory (alt ${F(da2)}\\sigma$, short of the line of 3, but ${F(fast)}\\sigma$ for one of the paper's two solutions alone), counted since 2026-12-26")
add("G12, how little lifts it", f"and a further error of ${F(one(r'and (0\.\d+) more would lift the label', dec)[0], 4)}\\,M_\\odot\\,\\mathrm{{pc}}^{{-3}}$, added in quadrature, would lift it")
x = one(r"finds [\d.]+e11 inside 50 kpc, (\d+) \+- (\d) km/s, (\d\.\d) sigma higher", swp); add("G12, another mass inside 50 kpc", f"DESI's stars, with older motions, give ${F(x[0], 0)}\\pm{F(x[1], 0)}${KM} inside $50$\\,kpc (arXiv:2611.05518), ${F(x[2], 1)}\\sigma$ above the value of \\cite{{Brooks2026}}; that has no vote")
bare = {round(float(q), 1) for q in re.findall(r"bare +halos: density [^,]*, (\d\.\d+) sigma off", dens)}; tight = {round(float(q), 1) for q in re.findall(r"tightened halos: density [^,]*, (\d\.\d+) sigma off", dens)}
add("ordinary halos and the density", f"and by the density near the Sun (${F(max(bare), 1)}\\sigma$ too low). Drawn in by the galaxy it fails only by the mass inside $50$\\,kpc, the same fragile vote, and its density is allowed (${F(max(tight), 1)}\\sigma$ too low)")
x = one(r"Brooks et al\., halo stars: 50 kpc & [^&]*& [^&]*& [^&]*& \$-(0\.\d+)\$", oc1) + one(r"the one fitted to earlier data by 2\.82 sigma and the predicted one by (\d\.\d)", oc1)
y = one(r"halo predicted in advance \| [^|]*\| (0\.\d), (0\.\d), (0\.\d) sigma", swp) + one(r"lies (\d\.\d+) sigma below the predicted halo's band", oc1)
add("the predicted halos' band", f"None of the main speeds of the DR4 papers lies outside it by more than ${F(x[0])}\\sigma$ (other cuts of the mass inside $50$\\,kpc by up to ${F(max(map(float, y[:3])), 1)}\\sigma$, the speed at the Sun by ${F(y[3], 1)}\\sigma$ with the other priors of \\cite{{Monari2026}}), and the density lies ${F(x[1], 1)}\\sigma$ above it")

# ---------------------------------------------------------------- 3. G13a, G11a, the cutoff
rhoc, g13 = rd(D, "RHOC1_critical_density_regrade", "RESULT.md"), rd(D, "JCF1_joint_cluster_fit", "CARLS_DECISION_2026-12-21_G13A_NOT_DECIDED.md")
gdc, lsc = rd(D, "GDC1_cluster_gas_decider", "RESULT.md"), rd(D, "LSC1_one_lensing_scale", "RESULT.md")
x = one(r'"\+(1\.25\d) / \+(1\.54\d)" printed for G13a.*?\(h = (0\.\d+) / (0\.\d+)\) on the canonical footing', rhoc); add("G13a, the withdrawn pass", f"$Z={S(x[0], 3)}/{{{S(x[1], 3)}}}$ ($h={F(x[2], 3)}/{F(x[3], 3)}$)")
add("G13a, signed after", f"signed {F(one(r'signed (46\.\d) h', g13)[0], 1)} hours after its number")
x = one(r"\+(0\.\d+) \+- (0\.\d+)\*\* \(median[^|]*\| (\d+) \|", gdc); add("G13a, gas offset", f"${F(x[0], 3)}\\pm{F(x[1], 3)}$\\,dex above Chandra/XMM gas on {I(x[2])} clusters")
x = one(r"A4 gas\) \| [^|]*\| \*\*\+([\d.]+) / \+([\d.]+)\*\*", lsc); add("G13a, survey calibration", f"${S(x[0])}/{{{S(x[1])}}}$ against 2")
x = one(r"measured stars, catalogue gas \| [^|]*\| \*\*\+([\d.]+) / \+([\d.]+)\*\*", lsc); add("G13a, measured stars", f"${S(x[0])}/{{{S(x[1])}}}$ with measured stars and catalogue gas")
rev = rd(D, "NWT_new_ways_to_a_theory", "NWT32R_blind_review", "REVIEW.md")
x = one(r"gate as stored \(control, returns exactly\) \| (\d+\.\d) / (\d+\.\d) \|", rev) + one(r"line (73\.68)", rev) + one(r"early-type \+ 0\.15 kept\*\* \| \*\*(\d+\.\d) / (\d+\.\d)\*\*", rev)
add("G11a, by how much", f"$\\chi^2$ ${F(x[0], 1)}/{F(x[1], 1)}$ where ${F(x[2])}$ is allowed, and by ${F(x[3], 1)}/{F(x[4], 1)}$ with the lens masses put right")
cut2, cut1 = rd("closure_2026_12_20", "CUT2_lab_floor_regrade", "CUT2_RESULT.md"), rd("closure_2026_12_19", "CUT1_uv_cutoff_cherenkov", "CUT1_RESULT.md")
x = one(r"to \*\*([\d.]+) meV\*\*", cut2) + one(r"([\d.]+) to ([\d.]+) meV\. At the old floor", cut2); add("cutoff, lower edge", f"${F(x[0], 1)}$\\,meV (${F(x[1], 1)}$--${F(x[2], 1)}$\\,meV over the registered variants)")
x = one(r"an edge between (2\.\d+) and (2\.\d+) eV", cut1); add("cutoff, upper edge", f"up to an edge between ${F(x[0])}$ and ${F(x[1])}$\\,eV for $\\Lambda_{{\\rm HL}}$")
add("cutoff, upper edge, read together", f"lies below an edge at ${F(x[0], 1)}$--${F(x[1], 1)}$\\,eV; the mildly superluminal causal branch")
add("cutoff, upper edge, outlook", f"unless $\\Lambda_{{\\rm HL}}$ lies below ${F(x[0], 1)}$--${F(x[1], 1)}$\\,eV, and the mildly")

# ---------------------------------------------------------------- 4. the measured kappa and a draw of a0 per galaxy
CF = "campaign_fresh_gravity", "CFG493_kappa_combined"; cfg, readme = js(*CF, "cfg493_kappa_combined_results.json"), rd(*CF, "README.md")
KA = "deepseek_push", "another_kappa_attempt"; k19, k19m, k11 = js(*KA, "kappa19_results.json"), js(*KA, "kappa19_results_MUTATE.json"), js(*KA, "kappa11_results.json")
ft = ("canonical", "alt"); km = [cfg["combined"][f]["kappa"] for f in ft]; ks = [cfg["combined"][f]["sigma"] for f in ft]
am, asg = [k19["B"][f]["alpha"] for f in ft], [k19["B"][f]["alpha_sigma"] for f in ft]
P = lambda key: [k19["B"][f]["pulls"][key] for f in ft]; half, jx, pme, swap, unruh = P("Gaussian TVP (d=3,p=2)"), P("full Jx (K9)"), P("P-ME / p=1 (d=3)"), P("swapped dictionary"), P("kappa = pi (Unruh matching)")
sig = cfg["combined"]["sigma"]; pct = F(100 * sig * math.log(10), 0); floor = one(r"\*\*0\.0385 dex \((\d+\.\d)%\)\*\*", readme)[0]
row = {r["name"]: r for r in k11["rows"]}; near, fme = 100 * row["p=4 Gaussian (d=3)"]["f_req"], 100 * row["P-ME / p=1 (d=3)"]["f_req"]
add("measured kappa, abstract", f"The measured value, ${F(km[0], 3)}\\pm{F(ks[0], 3)}$ on the canonical and ${F(km[1], 3)}\\pm{F(ks[1], 3)}$ on the alt footing")
add("pulls of 1/2, abstract", f"lies below $1/2$ by ${F(half[0])}$ and ${F(half[1])}$ standard errors in $\\log a_0$")
add("measured kappa, correction note", f"is ${F(km[0], 3)}\\pm{F(ks[0], 3)}$ (canonical) and ${F(km[1], 3)}\\pm{F(ks[1], 3)}$ (alt) \\cite{{CFG493}}")
add("precision, highlights", f"$a_0$ must be known to ${F(near)}\\%$; today's error is ${pct}\\%$")
add("precision, correction note", f"takes $a_0$ to ${F(near)}\\%$, not about $3\\%$")
add("precision, introduction", f"its error is still ${pct}\\%$")
add("measured alpha, TVP-T", f"The measured $\\alpha=2\\kappa$ is ${F(am[0])}\\pm{F(asg[0])}$ on the canonical and ${F(am[1])}\\pm{F(asg[1])}$ on the alt footing")
add("Unruh matching", f"It rules out $\\alpha=2\\pi$ (${F(unruh[0], 1)}\\sigma$ and ${F(unruh[1], 1)}\\sigma$ in $\\log a_0$) and allows $\\alpha=1$, which lies ${F(half[0])}\\sigma$ and ${F(half[1])}\\sigma$ above it")
add("Milgrom's scale and the measured value", f"near $cH_0/2\\pi$, and the measured value in force lies ${F(one(r'Milgrom.s cH₀/2π at (\d\.\d+)σ', readme)[0])}\\sigma$ below that (${F(one(r'and cH_Λ/2π at (\d\.\d+)σ', readme)[0])}\\sigma$ below the canonical $cH_\\Lambda/2\\pi$)")
rms = 100 * (float(one(r'gives c\* = 6\.6086 and kappa = (0\.\d+)', rd(*KA, "claude_review_2026_12_17", "REVIEW.md"))[0]) - 0.5); add("the J_x law matched by its own rms", f"(and to ${F(rms)}\\%$ for the $J_x$ law matched by its own rms)"); add("the same, falsifiers", f"$1.473\\%$, or ${F(rms)}\\%$ when that law is matched by its own rms")
add("measured alpha, table", f"measured $\\alpha={F(am[0])}\\pm{F(asg[0])}$ (canonical), ${F(am[1])}\\pm{F(asg[1])}$ (alt)")
add("measured a0", f"is $a_0={F(cfg['combined']['a0'] * 1e11)}\\times10^{{-11}}\\,\\mathrm{{m\\,s^{{-2}}}}$ with an error of ${F(sig, 4)}$\\,dex (${pct}\\%$)")
add("measured kappa, section 5.2", f"$\\kappa={F(km[0], 3)}\\pm{F(ks[0], 3)}$, $\\alpha={F(am[0])}\\pm{F(asg[0])}$ on the canonical footing and $\\kappa={F(km[1], 3)}\\pm{F(ks[1], 3)}$, $\\alpha={F(am[1])}\\pm{F(asg[1])}$ on alt; $\\kappa=1/2$ lies ${F(half[0])}\\sigma$ and ${F(half[1])}\\sigma$ above it")
q = next(x for n, x in cfg["variants"].items() if n.startswith("V3 kernel = quadrature")); add("the other interpolating function", f"the quadrature form gives $\\kappa={F(q['kappa_L'], 3)}$ and ${F(q['kappa_c'], 3)}$")
foot = [float(one(p, tex)[0]) * s for p, s in ((r"giving \$a_0=(9\.\d+)\\times10\^\{-11\}", 1e-11), (r"giving \$a_0=(1\.\d+)\\times10\^\{-10\}", 1e-10))]
add("the usual fit read as kappa", f"reads $\\kappa={F(1.20e-10 / (2 * foot[0]))}$ and ${F(1.20e-10 / (2 * foot[1]))}$, above $1/2$")
add("what tells 1/2 from P-ME", f"a ${F(fme, 1)}\\%$ determination of $a_0$ ($\\sigma_\\kappa\\simeq{F((row['P-ME / p=1 (d=3)']['value'] - 0.5) / 2, 3)}$) would separate the two at $2\\sigma$, but the calibrations that the three routes share leave ${F(floor, 1)}\\%$")
add("pulls, K9", f"in $\\log a_0$, $1/2$ by ${F(half[0])}\\sigma$ (canonical) and ${F(half[1])}\\sigma$ (alt), $\\kappa_{{\\rm Jx}}$ by ${F(jx[0])}\\sigma$ and ${F(jx[1])}\\sigma$")
add("candidates within two errors", f"${I(k19['B']['canonical']['within2'])}$ (canonical) and ${I(k19['B']['alt']['within2'])}$ (alt) lie within $2\\sigma$ of the measured value, and the nearest to it is not $1/2$ but the swapped dictionary's $4/(3\\pi)=0.4244$ (${F(swap[0])}\\sigma$ and ${F(swap[1])}\\sigma$)")
add("falsifiers, today's error", f"Today's error is ${pct}\\%$, and the calibrations shared by the present methods leave ${F(floor, 1)}\\%$")
add("falsifiers, pulls", f"$1/2$ lies ${F(half[0])}\\sigma$ (canonical) and ${F(half[1])}\\sigma$ (alt) high, $\\kappa_{{\\rm Jx}}$ ${F(jx[0])}\\sigma$ and ${F(jx[1])}\\sigma$, P-ME ${F(pme[0])}\\sigma$ and ${F(pme[1])}\\sigma$; ${I(k19['B']['canonical']['within2'])}$ and ${I(k19['B']['alt']['within2'])}$ of the 11 candidate rows are within $2\\sigma$")
k19out = rd(*KA, "kappa19_data_side.out"); nsky = int(one(r"IN 175 SPARC GALAXIES, (\d+) SKIES", k19out)[0]); n3 = lambda x: f"{v(math.floor(1000 * x + 0.5) / 1000):.3f}"
add("a planted draw", f"${n3(k19['canonical']['w'][1])}$\\,dex (canonical) and ${n3(k19['alt']['w'][1])}$\\,dex (alt), where that grader finds ${F(k19['canonical']['observed_weighted'], 4)}$ and ${F(k19['alt']['observed_weighted'], 4)}$ in the real galaxies")
add("skies above the real scatter", f"The draws exceed the real scatter in ${I(round(nsky * k19['canonical']['share_above_weighted']))}$ and ${I(round(nsky * k19['alt']['share_above_weighted']))}$ of ${nsky}$ skies")
add("star masses held", f"the draws would leave ${n3(k19m['canonical']['w'][1])}$ and ${n3(k19m['alt']['w'][1])}$\\,dex and exceed it in ${I(round(nsky * k19m['canonical']['share_above_weighted']))}$ and ${I(round(nsky * k19m['alt']['share_above_weighted']))}$")
sb = rd("deepseek_push", "AGENTS_2026_12_17_KRXIV_HARVEST", "SB2_SPARC_replication_2612_25635.md"); row3 = lambda k: one(rf"\| {k} \| [^|]*\| \*\*(0\.\d+)\*\* [^|]*\| \+(0\.\d+) \+- (0\.\d+) [^|]*\| (\d+)/(\d+) \|", sb); co, ind = row3("correlated"), row3("independent")
add("the spread fitted galaxy by galaxy", f"by ${F(co[0], 3)}$\\,dex \\cite{{SB2}}, close to the ${F(k19['sd_log_a0'], 3)}$\\,dex of such draws, with errors in distance, inclination and star mass already allowed for")
add("how sure that spread is", f"None of three ways to model the errors of a curve removes the spread, but its size hangs on the choice (${F(co[0])}$ to ${F(ind[0])}$\\,dex), and ${I(int(co[4]) - int(co[3]))}$ of the ${I(co[4])}$ galaxies drop out of the fit that gives ${F(co[0], 3)}$")
add("the slope with surface brightness, falsifiers", f"and a slope with surface brightness, $+{F(co[1], 3)}\\pm{F(co[2], 3)}$ \\cite{{SB2}}. None of three noise models removes the spread (${F(co[0])}$ to ${F(ind[0])}$\\,dex), and the slope stays positive in all three, though by only ${F(min(float(r[1]) / float(r[2]) for r in (co, ind, row3('error floor'))), 1)}\\sigma$ in one")

# ---------------------------------------------------------------- 5. the wider theory
rb2 = rd("closure_2026_11_09", "RB2_form_b_hosted_rows", "RESULT.md")
cls = lambda name: one(rf"\| \**{name} \((\d+)\)\** \| [^|]*\| \+(0\.\d+) \[[^|]*?\] / \+(0\.\d+) \[", rb2); uf, m31, coma, mw = cls("MW ultra-faint"), cls("bright M31"), cls("Coma UDGs"), cls("MW classical")
add("satellites and Andromeda's dwarfs", f"stars of {I(uf[0])} ultra-faint satellites of the Milky Way are pulled ${F(uf[1])}/{F(uf[2])}$\\,dex harder than it says, and those of {I(m31[0])} bright dwarfs of Andromeda ${F(m31[1])}/{F(m31[2])}$\\,dex")
word = {8: "eight", 9: "nine", 10: "ten"}
add("Coma and the classical dwarfs", f"{word[I(coma[0])].capitalize()} ultra-diffuse galaxies in Coma (${S(coma[1])}/{S(coma[2])}$) and {word[I(mw[0])]} classical dwarfs (${S(mw[1])}/{S(mw[2])}$) agree with it")
x = one(r"\*\*DF2 and DF4\*\* sit (0\.\d+) and (0\.\d+) dex below", rb2); add("DF2 and DF4", f"DF2 and DF4 lie ${F(x[0])}$ and ${F(x[1])}$\\,dex below it (canonical)")
rgs = rd(D22, "RGS1_right_disc_sizes", "RESULT.md"); pair = lambda lab: one(rf"{lab} \| RULED OUT \| [^|]*\| [^|]*\| (\d\.\d) / (\d\.\d) \|", rgs)
a, b, h = pair("the law alone, no reach limit"), pair(r"with a reach limit \(n 8\)"), pair('"with any amount of cold halo"')
add("straight discs, how many", f"{I(one(r'whether (\d,\d+) disc galaxies', rgs)[0].replace(',', '')):,} edge-on discs")
add("straight discs, the law alone", f"the discs lie ${F(a[0], 1)}\\sigma/{F(a[1], 1)}\\sigma$ from the least bend it allows")
add("straight discs, limited reach", f"With a limited reach it is strained (${F(b[0], 1)}\\sigma$, fragile)"); add("straight discs, cold halo", f"it is not ruled out (${F(h[0], 1)}\\sigma/{F(h[1], 1)}\\sigma$)")
SY = D, "SYN_joins_and_outside_equations"; s17, s18, clf = rd(*SY, "SYN17_no_outside_pull", "RESULT.md"), rd(*SY, "SYN18_action_without_outside_pull", "RESULT.md"), rd(D22, "CLF4_moving_galaxy", "RESULT.md")
x = one(r"least L\* rises to (\d+\.\d) / (\d+\.\d) pc", s17); add("no outside pull, the price in L*", f"the fitted $L_*$ rises to ${F(x[0], 1)}/{F(x[1], 1)}$\\,pc")
x = one(r"chi2 worse by (\d+\.\d+) / (\d+\.\d+) without it", s17); add("no outside pull, the lens sample", f"($\\Delta\\chi^2={F(x[0])}/{F(x[1])}$, for the law without its outer edge)")
x = one(r"\*\*(\d\.\d) errors\*\* too strong \| [^|]*\*\*(\d\.\d) errors\*\*", s18); add("the action with the rule in it", f"it pulls too hard toward the disc at the Sun, by ${F(x[0], 1)}\\sigma/{F(x[1], 1)}\\sigma$")
fall = one(r"B\. Fall of companions at mu_K (\d), (\d), (\d\.\d) per Mpc \([^)]*\) \| ([^|]*) \| ([^|]*) \|", clf); add("how slowly a galaxy may fall", f"strain for $\\mu_K={I(fall[0])}$ and ${I(fall[1])}\\,\\mathrm{{Mpc}}^{{-1}}$ and allow for ${F(fall[2], 1)}$")
gsh, smd = rd(D22, "GSH1_gas_share_of_equal_discs", "RESULT_A2.md"), rd("closure_2026_12_26", "SMD2_wallaby_distances_mended", "RESULT.md")
x = one(r"with star-mass errors of single galaxies taken out \| -0\.\d+ \(-(\d\.\d)\)[^|]*\| -0\.\d+ \(-(\d\.\d)\)", gsh) + one(r"\n(\d+) fresh galaxies", gsh); y = one(r"\| the same, blind \| -0\.\d+ \(-(\d\.\d)\)[^|]*\| -0\.\d+ \(-(\d\.\d)\)", gsh)
add("gas-rich discs", f"In {I(x[2])} galaxies with measured curves this miss grows from the inside of the disc to its edge, by ${F(x[0], 1)}\\sigma/{F(x[1], 1)}\\sigma$ once random errors of the star masses are taken out (${F(y[0], 1)}\\sigma/{F(y[1], 1)}\\sigma$ in a second program)")
x = one(r"\*\*It is about (\d\.\d) errors from the law", smd) + one(r"the main question\*\* \| (\d+) \|", smd) + one(r"goes with about (\d+) per cent less speed", smd); add("gas-rich discs, again", f"In {I(x[1])} further discs, read a second time after a fault in their distances was mended, ten times the ratio of gas to stars goes with ${I(x[2])}\\%$ less speed at the edge than that law says, about ${F(x[0], 1)}\\sigma$")
y = [float(one(p, gsh)[0]) for p in (r"With disc length in the fit, the fresh edge minus inside falls to -(0\.\d+)", r"26 mag isophote, gives -(0\.\d+)", r"\| the law, edge minus inside \| -(0\.\d+)")]
add("gas-rich discs, the size of the disc", ("with the disc's scale length in the fit most of the first miss goes, with a second measure of size about a quarter of it" if not MUT and y[0] < y[2] / 2 and abs(1 - y[1] / y[2] - 0.25) < 0.03 else "the sizes do not do this"))
add("gas-rich discs, what the second sample leans on", f"without its {I(one(r'It leans on the (\d+) or so nearest dwarfs', smd)[0])} or so nearest dwarfs the second sample cannot tell")
sur = rd("closure_2026_12_24", "SUR1_what_a0_follows", "RESULT.md")
e, t = (one(rf"\| \*\*{k}\*\* [^|]*\| 1 \| ([-+]0\.\d+) \+- (0\.\d+) \| \+?(0\.\d+) \+- (0\.\d+) \|", sur) for k in ("E", "T"))
add("what a0 follows", f"the slopes are ${S(e[0])}\\pm{F(e[1])}$ and ${S(t[0])}\\pm{F(t[1])}$ where such laws need $1$, and ${F(e[2])}\\pm{F(e[3])}$ and ${S(t[2])}\\pm{F(t[3])}$ once crowding is held fixed")
m1, l1 = rd("rebuild_2026_10_22", "M1_trilemma", "README.md"), rd("rebuild_2026_10_22", "L1_khronon_pm", "README.md")
x = one(r"μ_K = (\d+\.\d) h/Mpc", m1) + one(r"\*\*(\d+\.\d)×\*\* the cap", m1) + one(r"needs μ_K ≥ (\d+) h/Mpc", m1)
add("growth, linear", f"$\\mu_K\\le{F(x[0], 1)}\\,h\\,{{\\rm Mpc}}^{{-1}}$ is ${F(x[1], 1)}\\times$ below the $\\sim{I(x[2])}\\,h\\,{{\\rm Mpc}}^{{-1}}$ needed")
add("growth, non-linear", f"The runs agree between ${I(one(r'converged with (\d+)³ to', l1)[0])}^3$ and ${I(one(r'\| (\d+)³ \| [^|]*\| [^|]*\| does not restore growth \(KX below LIN\); converged', l1)[0])}^3$ cells. Most assume a dust background, and those with an early history that allows nucleosynthesis fail too. The ${I(one(r'Only the frozen (\d+)³ cells decide those', l1)[0])}^3$ runs that were to give the verdict have not been made")
syn, nwt = rd(*SY, "SYNTHESIS.md"), rd(D, "NWT_new_ways_to_a_theory", "SYNTHESIS.md")
ran = {int(n) for ln in syn.split("\n") if re.match(r"\| (\*\*)?SYN\d", ln) and "not opened" not in ln for n in re.findall(r"\d+", ln.split("|")[1].split("(")[0])}
add("the two rounds of lanes", f"two rounds of {I(len(ran))} and {I({'Thirty-four': 34}[one(r'(Thirty-four) lanes and one quick look', nwt)[0]])} lanes looked for a complete theory")

# ---------------------------------------------------------------- 6. words, and what no single number shows
cell = lambda g: one(rf"\\\\ {g} & ([^&]+) &", tex)[0].replace("\\newline", "").strip()
fig = " ".join(subprocess.run(["pdftotext", "-layout", os.path.join(HERE, "figures", "fig_gateboard.pdf"), "-"], capture_output=True, text=True).stdout.replace("·", " ").split())
npass = len(re.findall(r"G\d+", one(r"\\midrule (G1, [^&]+) & PASS", tex)[0])); fails = ("G0b", "G2", "G10c", "G11a", "G12"); open_ = ("G13a", "G15", "G16")
meta = json.load(open(os.path.join(HERE, "FLAGSHIP_v1_23.zenodo.json"), encoding="utf-8"))["metadata"]; desc = meta["description"]
new, tail = desc[desc.index("<b>Version 1.23</b>"):desc.index("<b>Version 1.22</b>")], desc[desc.rindex("The paper also states"):]
cites = {k.strip() for g in re.findall(r"\\cite\{([^}]*)\}", tex) for k in g.split(",")}; bib = re.findall(r"\\bibitem\{([^}]*)\}", tex)
bibtext = tex[tex.index("\\begin{thebibliography}"):].replace("\\_", "_").replace("\\allowbreak", "").replace(" ", "")
LIB = re.findall(r"\\\\ \\texttt\{(\w+)\} & \d+ &", tex[tex.index("library & theorems & content"):]) ; LIB = [re.search(r"\\midrule \\texttt\{(\w+)\}", tex[tex.index("library & theorems & content"):]).group(1)] + LIB
X = [("the words of the table give the counts", (npass, sum(cell(g).startswith("FAILS") for g in fails), sum(cell(g).startswith("NOT DECIDED") for g in open_)) == tuple(map(int, c)) == tuple(map(int, al))),
     ("both sources give the same maximum", mx == mx2),
     ("the figure prints the same card, maximum and date", all(w in fig for w in (f"{c[0]} PASS {c[1]} FAILS (G0b POSTULATED, G2, G10c, G11a, G12) {c[2]} NOT DECIDED (G13a, G15, G16)", f"Reachable maximum {mx[0]}/17", "gate card at 2026-12-26, the same on both footings", "(fragile)"))),
     ("the description prints the same card and maximum", f"{c[0]} PASS / {c[1]} FAILS / {c[2]} NOT DECIDED on each footing" in new and f"{mx[0]} out of 17" in new and f"at 26 December 2026: {c[0]} PASS / {c[1]} FAILS / {c[2]} NOT DECIDED on each footing" in tail),
     ("the description gives the measured kappa in force and names the old one once", f"{km[0]:.3f} +- {ks[0]:.3f} on the canonical and {km[1]:.3f} +- {ks[1]:.3f} on the alt footing" in new and desc.count("0.530146") == 1 and "0.530146" in new),
     ("the old cards and the old kappa stand in the correction notes only", tex.count("11 PASS") == 1 and tex.count("14/17") == 1 and "PASS / 4 FAILS / 4" not in tex and tex.count("0.530146") == 1),
     ("no citation without its entry, no entry named twice, no entry never cited", not cites - set(bib) and len(bib) == len(set(bib)) and not set(bib) - cites),
     ("G12: the word is fragile in the decision, the table, the text and the figure", "FAILS, FRAGILE" in dec and cell("G12") == "FAILS, fragile" and "The fail is fragile" in tex and "That vote is fragile too" in tex),
     ("G12: the order of events is told as it was", all(w in dec for w in ("registered on 24 November, before the data", "It was read on 20 December", "taken with the result known")) and "This row was registered on 24 November 2026, before the data" in tex and "counts by a decision of 26 December, taken with the result known" in tex),
     ("what speaks against our own check of the alt vote is said", len(case) == 4 and 0 < min(case) - float(line) < float(one(r"\n      C    beta [^\n]*V \d+\.\d \+- (\d\.\d) km/s", fit)[0])
          and [int(c3) > max(int(a3), int(b3)) for a3, b3, c3 in re.findall(r"measured, kept +beta 0\.\d: P10 chi2 (\d+) at \d+ km/s, P20 chi2 (\d+) at \d+ km/s, C chi2 (\d+)", fit)] == [True] * 3
          and "the lowest case clears the line by less than the error of the calculation, and the measured radial speeds fit the printed formula better than the cited counts" in tex),
     ("like for like: the published note and the paper use the same words", "None of them prefers form B. Two read LEVEL on both footings. The other two prefer the predicted halo, one on the canonical footing and one on the alt footing." in " ".join(oc1.split())
          and "on both footings at 40 and 50 kpc, because form B's band lies inside the halo's there" in " ".join(oc1.split()) and "prefers the theory nowhere: two read level" in tex),
     ("the exclusion of a draw per galaxy falls, in the program and in the paper", k19["joint"] == k19["canonical"]["word"] == k19["alt"]["word"] == "THE EXCLUSION FALLS" and "Scatter does not exclude one classical draw per galaxy" in tex and tex.count("SINGLE-DRAW-EXCLUDED") == 1),
     ("the words on satellites, on falling galaxies and on what a0 follows are those of their pages", "**Lane label: B FAILS ON THE HOSTED ROWS.**" in rb2 and all(w.replace("*", "").split(", ") == ["STRAINED", "STRAINED", "ALLOWED"] for w in fall[3:]) and all(re.search(rf"\| \*\*{k}\*\* [^\n]*\*\*RULED OUT\*\* \|", sur) for k in "ET")),
     ("over two thousand routes to kappa, none derives it", "**NO DERIVATION FOUND.**" in rd("kappa_1000", "README.md") and sum(int(q.replace(",", "")) for q in one(r"Here are (1,\d+) routes .*? on top of the (1,\d+) earlier attempts", rd("kappa_1000", "README.md"))) > 2000),
     ("every folder the new entries name is on disk", all(re.sub(r"\s", "", p) in bibtext and os.path.isdir(os.path.join(ROOT, p)) for p in ("campaign_fresh_gravity/CFG493_kappa_combined", "closure_2026_11_09/RB2_form_b_hosted_rows", "closure_2026_12_22/RGS1_right_disc_sizes", "closure_2026_12_22/CLF4_moving_galaxy", "closure_2026_12_22/GSH1_gas_share_of_equal_discs", "closure_2026_12_26/SMD2_wallaby_distances_mended", "closure_2026_12_24/SUR1_what_a0_follows", "closure_2026_12_19/CUT1_uv_cutoff_cherenkov", "closure_2026_12_22/CLR1_closing_rule", "closure_2026_12_21/MBF_moving_body_form_b"))),
     ("the second candidate action fails where its pages say, and the growth runs gave no verdict", "**FAILS AT: star clusters (P6)**" in rd(*SY, "SYN20_peaks", "RESULT.md") and "PASS on the heaviest census row" in rd(*SY, "SYN20_peaks", "RESULT.md") and "| **the lane's word** | **FAILS AT D** |" in rd(*SY, "SYN22_moving", "RESULT.md") and "**Production has not been run.**" in l1 and "it fails at star clusters, by one cluster, and in motion at the Magellanic Clouds" in tex and "Pal 14 alone carries it" in rd(*SY, "SYN20_peaks", "RESULT.md") and "also with ordinary matter only, gives 3 to 4 in the same program" in " ".join(rd(*SY, "SYN22_moving", "RESULT.md").split()) and "except the DBI cells, whose early K is BS25's" in l1 and "Every cell \"does not restore growth\"" in l1
          and all(w in rd(D22, "PKW_peaked_windows", "CLOSING.md") for w in ("**fails: +27 / +29 per cent (line 5)**", "| Milky Way curve (G12's rule) | fails | fails; so does the plain round law on the same matter |", "**An action can leave outside pulls out.**"))),
     ("fourteen libraries: the table, the text and the build file agree", len(LIB) == 14 and "Fourteen libraries are installed" in tex and all(f'"{n}"' in rd("fable_independent_2026", "lean_2026", "lakefile.toml") for n in LIB) and "Eight libraries" not in tex),
     ("a spread of a0 is not called harmless: the paper says it would speak against TVP and frozen v3s", "they are a problem for both, as for every law with one $a_0$" in tex and "That does not prove such draws" in tex and "We do not count it as proved" in tex and "a problem for every constant-a0 law" in " ".join(rd("closure_2026_12_17", "TSC1_tvp_a0_scatter", "TSC1_RESULT.md").split())),
     ("frozen v3s still says FITTED, and so does the project", "Frozen v3s stays FITTED" in tex and "the project as a whole counts it as fitted" in tex and "The project has no complete theory" in tex)]
out = [f"{'pass' if w in tex else 'FAIL'}  {n}: {w}" for n, w in E]; good = sum(w in tex for _, w in E); bad = [n for n, ok in X if not ok]
if MUT: last = f"MUTATE: {len(E) - good} of {len(E)} entries fail (every one must)"; code = int(good != 0)
else: out += [f"{'pass' if ok else 'FAIL'}  extra: {n}" for n, ok in X]; last = f"AUDIT: {good} of {len(E)} entries pass; extra checks failed: {len(bad)} of {len(X)}"; code = int(good != len(E) or bool(bad))
print("\n".join(out + [last])); open(os.path.join(HERE, "FLAGSHIP_v1_23_audit" + ("_MUTATE" if MUT else "") + ".out"), "w").write("\n".join(out + [last]) + "\n"); sys.exit(code)
