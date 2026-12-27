#!/usr/bin/env python3
"""Flagship v1.24 audit: every number this version introduced or still leans on in its gate card is read again from the file that
produced it and looked for in the paper.

  python3 -B FLAGSHIP_v1_24_audit.py            writes FLAGSHIP_v1_24_audit.out
  python3 -B FLAGSHIP_v1_24_audit.py --mutate   every source number is shifted first; every entry must then fail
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

R = lambda d, p: math.exp(0.5 * (math.lgamma((d + 2) / p) + math.lgamma(d / p)) - math.lgamma((d + 1) / p))   # rms over mean, worked out here
KPT = math.sqrt(2 / (3 * math.pi)); kap = lambda d, p: KPT * R(d, p)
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
g11 = rd(D, "RHOC2_all_rows_swing", "G11a", "RESULT.md"); y = one(r"A/F = (0\.\d+) from `fdp1\.json`", g11) + one(r"needs \*\*m ≥ (0\.\d+) on alt [^*]*\*\* and ≥ (0\.\d+) on canonical", g11) + one(r"m_min, record values\.\*\* (0\.\d+) \(canonical\) / (0\.\d+) \(alt\)", g11)
add("G11a, the repair", f"the supply is ${F(y[0], 6)}$ of the shape it needs, and the data ask for ${F(y[2], 6)}/{F(y[1], 6)}$ (for one variant of the edge alone ${F(y[3], 6)}/{F(y[4], 6)}$)")
add("G11a, by how much", f"$\\chi^2$ ${F(x[0], 1)}/{F(x[1], 1)}$ where ${F(x[2])}$ is allowed, and by ${F(x[3], 1)}/{F(x[4], 1)}$ with the lens masses put right")
cut2, cut1 = rd("closure_2026_12_20", "CUT2_lab_floor_regrade", "CUT2_RESULT.md"), rd("closure_2026_12_19", "CUT1_uv_cutoff_cherenkov", "CUT1_RESULT.md")
x = one(r"to \*\*([\d.]+) meV\*\*", cut2) + one(r"([\d.]+) to ([\d.]+) meV\. At the old floor", cut2); add("cutoff, lower edge", f"${F(x[0], 1)}$\\,meV (${F(x[1], 1)}$--${F(x[2], 1)}$\\,meV over the registered variants)")
x = one(r"an edge between (2\.\d+) and (2\.\d+) eV", cut1); add("cutoff, upper edge", f"up to an edge between ${F(x[0])}$ and ${F(x[1])}$\\,eV for $\\Lambda_{{\\rm HL}}$")
x4 = one(r"about √2\.476 × 2\.62 ≈ (4)\.1 eV", cut1) + one(r"a band integral (2\.476) times the dense", cut1); add("cutoff, what a finer sum would do", f"which overstates the loss about ${F(x4[1], 1)}$ times where it was checked; a finer sum would put it near ${I(x4[0])}$\\,eV")
add("superluminal branch, its edge", f"with its $z=3$ completion confined to $\\Lambda_{{\\rm HL}}\\lesssim{F(one(r'(2\.6) eV', rd('closure_2026_12_19', 'SPC1_superluminal_branch_cherenkov', 'SPC1_RESULT.md'))[0], 1)}$\\,eV")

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
add("precision, highlights", f"(that is $p=3$, $0.490140$) at $2\\sigma$, $a_0$ must be known to ${F(100 * (1 - 2 * kap(3, 3)) / 2)}\\%$; today's error is ${pct}\\%$")
add("precision, correction note", f"to exclude it takes $a_0$ to ${F(100 * (1 - 2 * kap(3, 3)) / 2)}\\%$, not ${F(near)}\\%$")
add("precision, introduction", f"its error is still ${pct}\\%$")
add("measured alpha, TVP-T", f"The measured $\\alpha=2\\kappa$ is ${F(am[0])}\\pm{F(asg[0])}$ on the canonical and ${F(am[1])}\\pm{F(asg[1])}$ on the alt footing")
add("Unruh matching", f"It rules out $\\alpha=2\\pi$ (${F(unruh[0], 1)}\\sigma$ and ${F(unruh[1], 1)}\\sigma$ in $\\log a_0$) and allows $\\alpha=1$, which lies ${F(half[0])}\\sigma$ and ${F(half[1])}\\sigma$ above it")
add("Milgrom's scale and the measured value", f"The measured value in force lies ${F(one(r'Milgrom.s cH₀/2π at (\d\.\d+)σ', readme)[0])}\\sigma$ below $cH_0/2\\pi$ and ${F(one(r'and cH_Λ/2π at (\d\.\d+)σ', readme)[0])}\\sigma$ below the canonical $cH_\\Lambda/2\\pi$")
rms = 100 * (float(one(r'gives c\* = 6\.6086 and kappa = (0\.\d+)', rd(*KA, "claude_review_2026_12_17", "REVIEW.md"))[0]) - 0.5); add("the same, falsifiers", f"$1.473\\%$, or ${F(rms)}\\%$ when that law is matched by its own rms")
add("measured alpha, table", f"measured $\\alpha={F(am[0])}\\pm{F(asg[0])}$ (canonical), ${F(am[1])}\\pm{F(asg[1])}$ (alt)")
add("measured a0", f"is $a_0={F(cfg['combined']['a0'] * 1e11)}\\times10^{{-11}}\\,\\mathrm{{m\\,s^{{-2}}}}$ with an error of ${F(sig, 4)}$\\,dex (${pct}\\%$)")
add("measured kappa, section 5.2", f"$\\kappa={F(km[0], 3)}\\pm{F(ks[0], 3)}$, $\\alpha={F(am[0])}\\pm{F(asg[0])}$ on the canonical footing and $\\kappa={F(km[1], 3)}\\pm{F(ks[1], 3)}$, $\\alpha={F(am[1])}\\pm{F(asg[1])}$ on alt; $\\kappa=1/2$ lies ${F(half[0])}\\sigma$ and ${F(half[1])}\\sigma$ above it")
q = next(x for n, x in cfg["variants"].items() if n.startswith("V3 kernel = quadrature")); add("the other interpolating function", f"the quadrature form gives $\\kappa={F(q['kappa_L'], 3)}$ and ${F(q['kappa_c'], 3)}$")
foot = [float(one(p, tex)[0]) * s for p, s in ((r"gives \$a_0=(9\.\d+)\\times10\^\{-11\}", 1e-11), (r"gives \$a_0=(1\.\d+)\\times10\^\{-10\}", 1e-10))]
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
x = one(r"\*\*DF2 and DF4\*\* sit (0\.\d+) and (0\.\d+) dex below", rb2); y = one(r"\*\*NGC 147\*\* \(an M31 dE\) sits (0\.\d+) / ", rb2) + one(r"\*\*IC 1613\*\* [^.]*? sits (0\.\d+) / ", rb2); add("single galaxies that lie too low", f"DF2 and DF4 by ${F(x[0])}$ and ${F(x[1])}$\\,dex, NGC~147 and IC~1613 by ${F(y[0])}$ and ${F(y[1])}$ (canonical)")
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
x = one(r"\*\*It is about (\d\.\d) errors from the law", smd) + one(r"the main question\*\* \| (\d+) \|", smd) + one(r"goes with about (\d+) per cent less speed", smd); s3 = rd("closure_2026_12_26", "SMD3_the_pilot_discs_left", "RESULT.md"); q = one(r"with SMD2's (93) \| (147) \| no \| -(0\.\d+) / -(0\.\d+) \+- (0\.\d+): LAG SHOWS, FRAGILE [^|]*\| -(0\.\d+) / -(0\.\d+) \+- (0\.\d+): LAG SHOWS, FRAGILE", s3); n54 = one(r"the new discs alone \| (54) \| yes \| [^|]*CANNOT TELL, not fragile \| [^|]*CANNOT TELL, not fragile \| \*\*CANNOT TELL\*\*", s3)[0]
add("gas-rich discs, again", f"In {I(q[1])} further discs the speed at the edge falls behind that law again, by ${I(round(100 * (1 - 10 ** -float(q[2]))))}$ to ${I(round(100 * (1 - 10 ** -float(q[6]))))}\\%$ for ten times the ratio of gas to stars (slope $-{F(q[2], 3)}/-{F(q[3], 3)}\\pm{F(q[4], 3)}$ in the logarithm; second program $-{F(q[5], 3)}/-{F(q[6], 3)}\\pm{F(q[7], 3)}$). Of these, {I(q[0])} were read a second time after a fault in their distances was mended, and {I(n54)} were new; the {I(n54)} alone cannot tell")
y = [float(one(p, gsh)[0]) for p in (r"With disc length in the fit, the fresh edge minus inside falls to -(0\.\d+)", r"26 mag isophote, gives -(0\.\d+)", r"\| the law, edge minus inside \| -(0\.\d+)")]
add("gas-rich discs, the size of the disc", ("with the disc's scale length in the fit most of the first miss goes, with a second measure of size about a quarter of it" if not MUT and y[0] < y[2] / 2 and abs(1 - y[1] / y[2] - 0.25) < 0.03 else "the sizes do not do this"))
bend = one(r"With a bend allowed: K -0\.\d+ / -0\.\d+ \+- 0\.\d+ \((\d\.\d) errors\), and -0\.\d+ \+- 0\.\d+ \((\d\.\d) errors\) if the new discs also get a level of their own", s3)
add("gas-rich discs, what the second sample leans on", (f"if the miss may bend with mass, about two errors are left in the 147 (${F(bend[1], 1)}$ if the new discs also get a level of their own); and without the nearest dwarfs one of the two programs cannot tell") if abs(float(bend[0]) - 2) < 0.3 and "in the first program only:** without them it says CANNOT TELL" in s3 else "the page does not say this")
q = one(r"the whole record \| (506) \| no \| -(0\.\d+) / -(0\.\d+) \+- (0\.\d+): LAG SHOWS, not fragile \| -(0\.\d+) / -(0\.\d+) \+- (0\.\d+): LAG SHOWS", s3) + one(r"goes with about (\d+) per cent less speed at the edge\.\*\* That is about (\d) errors in both programs", s3)
add("gas-rich discs, all of them", f"Over all {I(q[0])} discs read so far the slope is $-{F(q[1], 3)}/-{F(q[2], 3)}\\pm{F(q[3], 3)}$ (second program $-{F(q[4], 3)}\\pm{F(q[6], 3)}$), about ${I(q[7])}\\%$ less speed for ten times the gas")
sur = rd("closure_2026_12_24", "SUR1_what_a0_follows", "RESULT.md")
e, t = (one(rf"\| \*\*{k}\*\* [^|]*\| 1 \| ([-+]0\.\d+) \+- (0\.\d+) \| \+?(0\.\d+) \+- (0\.\d+) \|", sur) for k in ("E", "T"))
add("what a0 follows", f"the slopes are ${S(e[0])}\\pm{F(e[1])}$ and ${S(t[0])}\\pm{F(t[1])}$ where such laws need $1$, and ${F(e[2])}\\pm{F(e[3])}$ and ${S(t[2])}\\pm{F(t[3])}$ once crowding is held fixed")
m1, l1 = rd("rebuild_2026_10_22", "M1_trilemma", "README.md"), rd("rebuild_2026_10_22", "L1_khronon_pm", "README.md")
x = one(r"μ_K = (\d+\.\d) h/Mpc", m1) + one(r"\*\*(\d+\.\d)×\*\* the cap", m1) + one(r"needs μ_K ≥ (\d+) h/Mpc", m1)
add("growth, linear", f"the Blanchet--Skordis cap is $\\mu_K\\le{F(x[0], 1)}\\,h\\,{{\\rm Mpc}}^{{-1}}$. Linear growth then fails, because $\\sim{I(x[2])}\\,h\\,{{\\rm Mpc}}^{{-1}}$, ${F(x[1], 1)}$ times more, is needed")
add("growth, non-linear", f"The runs agree between ${I(one(r'converged with (\d+)³ to', l1)[0])}^3$ and ${I(one(r'\| (\d+)³ \| [^|]*\| [^|]*\| does not restore growth \(KX below LIN\); converged', l1)[0])}^3$ cells. Most assume a dust background, and those with an early history that allows nucleosynthesis fail too. The ${I(one(r'Only the frozen (\d+)³ cells decide those', l1)[0])}^3$ runs that were to give the verdict have not been made")
syn, nwt = rd(*SY, "SYNTHESIS.md"), rd(D, "NWT_new_ways_to_a_theory", "SYNTHESIS.md")
ran = {int(n) for ln in syn.split("\n") if re.match(r"\| (\*\*)?SYN\d", ln) and "not opened" not in ln for n in re.findall(r"\d+", ln.split("|")[1].split("(")[0])}
add("the two rounds of lanes", f"two rounds of {I(len(ran))} and {I({'Thirty-four': 34}[one(r'(Thirty-four) lanes and one quick look', nwt)[0]])} lanes looked for a complete theory")

# ---------------------------------------------------------------- 5b. what version 1.24 brought in: worked out here
from scipy import integrate, optimize, special
K20 = js(*KA, "kappa20_results.json"); k20 = {(a, b): c0 for a, b, c0 in K20["nearest"]}; near5 = [(2, 4), (6, 1), (2, 5), (5, 1), (2, 6)]
add("the nearest pairs of whole numbers", f"The nearest is $(2,4)$ with ${F(kap(2, 4), 6)}$, off by ${F(100 * abs(2 * kap(2, 4) - 1), 3)}\\%$; then come $(6,1)$ with ${F(kap(6, 1), 6)}$, $(2,5)$ with ${F(kap(2, 5), 6)}$, $(5,1)$ with ${F(kap(5, 1), 6)}$ and $(2,6)$ with ${F(kap(2, 6), 6)}$, all within one per cent")
add("the nearest with d = 3", f"With $d=3$ the nearest is $p=3$ with ${F(kap(3, 3), 6)}$, ${F(100 * (1 - 2 * kap(3, 3)))}\\%$ off")
root = lambda d, a, b: optimize.brentq(lambda p: kap(d, p) - 0.5, a, b, xtol=1e-13)
add("the curve of real numbers", f"which runs through $(2,{F(root(2, 4, 5), 4)})$, $(3,2)$ and $(4,{F(root(4, 1, 2), 4)})$")
st = [math.sqrt(8 / math.pi), math.sqrt(3), math.sqrt(2), 1.0]; pairs = sorted(KPT * b0 / a0 for i, a0 in enumerate(st) for j, b0 in enumerate(st) if (i, j) != (0, 1)); others = min(pairs, key=lambda q0: abs(q0 - 0.5))
add("the sixteen pairs of statistics", f"the other fifteen lie between ${F(pairs[0], 3)}$ and ${F(pairs[-1], 3)}$, the nearest at ${F(others, 3)}$, with $a_T$ as the mode and $a_0$ as the mean")
cH = KPT * 2 * math.pi   # cH_Lambda in units of c sqrt(G rho_Lambda)
add("Milgrom's models of 1999", f"whose models give $2cH_\\Lambda$ and $cH_\\Lambda$ instead, that is $\\kappa={F(2 * cH)}$ and ${F(cH)}$")
u = 0.5 / cH; add("the detector of de Sitter space", f"which is $a_0$ in this reading, is ${F(u)}\\,cH_\\Lambda$. At such accelerations the excess over $T_{{\\rm dS}}$ grows with the square, and is ${F(100 * (math.sqrt(1 + u * u) - 1), 1)}\\%$ of it at the rms")
def mean(mu): return math.sqrt(2 / math.pi) * math.exp(-mu * mu / 2) + (mu + 1 / mu) * math.erf(mu / math.sqrt(2))   # mean length of a 3D Gaussian moved by mu, sigma = 1
shift = lambda mu: 2 * KPT * math.sqrt(3 + mu * mu) / mean(mu) - 1; edge = optimize.brentq(lambda m0: shift(m0) + 0.01, 0.5, 3)
aT = KPT / 0.5; field = lambda m0: m0 * aT / mean(m0)   # the field in units of a0 when a_T stays the mean with the field in it
half_ = optimize.brentq(lambda m0: field(m0) - 0.5, 0.2, 2); add("a coherent outside field", f"moves $\\kappa$ by less than one per cent only up to about $\\mu={F(math.floor(10 * edge) / 10, 1)}\\sigma$, by $-{F(-100 * shift(math.sqrt(3)), 1)}\\%$ at $\\sqrt3\\sigma$ and by $-{F(-100 * shift(3), 1)}\\%$ at $3\\sigma$, and in the limit of a strong field $\\kappa$ becomes $\\kT={F(KPT, 4)}$ ($-{F(100 * (1 - 2 * KPT), 1)}\\%$)")
add("the field in units of a0, a_T the mean", f"${F(0.5, 1)}\\,a_0$ then moves $\\kappa$ by $-{F(-100 * shift(half_))}\\%$, one of ${F(field(edge))}\\,a_0$ by one per cent, of ${F(field(math.sqrt(3)))}\\,a_0$ (which is $\\sqrt3\\sigma$) by $-{F(-100 * shift(math.sqrt(3)), 1)}\\%$ and of ${F(field(3))}\\,a_0$ ($3\\sigma$) by $-{F(-100 * shift(3), 1)}\\%$. Beyond $a_T={F(aT)}\\,a_0$ there is no such state")
grow = lambda x0: 100 * (math.sqrt(1 + x0 * x0) - 1); add("the field in units of a0, sigma kept", f"by ${F(grow(0.1), 1)}\\%$ in a field of $0.1\\,a_0$, by ${F(grow(0.5), 0)}\\%$ at $0.5\\,a_0$ and by ${F(grow(1), 0)}\\%$ at $a_0$")
add("the same in the abstract", f"moves it by $-{F(-100 * shift(half_), 1)}\\%$ if $a_T$ stays the mean with that field in it (a reading that ends at ${F(aT)}\\,a_0$, with $-{F(100 * (1 - 2 * KPT), 1)}\\%$), but by $+{F(grow(0.5), 0)}\\%$ if the vacuum keeps its own $\\sigma$")
add("if a_T does not follow the field, table", f"if $\\sigma$ stays instead, $+{F(grow(1 / math.sqrt(3)), 0)}\\%$ at $\\mu=\\sigma$"); add("the central-rms reading", f"gives ${F(KPT * math.sqrt(3) / mean(1), 3)}$ at $\\mu=\\sigma$; it is not the dictionary")
def aniso(s2):   # rms over mean for a Gaussian with these three variances, by the angles
    f0 = lambda ct, ph: ((1 - ct * ct) * (math.cos(ph) ** 2 / s2[0] + math.sin(ph) ** 2 / s2[1]) + ct * ct / s2[2]) ** -2
    q0 = 8 * integrate.dblquad(f0, 0, math.pi / 2, 0, 1, epsabs=1e-10)[0]; return KPT * math.sqrt(sum(s2)) / (2 / ((2 * math.pi) ** 1.5 * math.sqrt(s2[0] * s2[1] * s2[2])) * q0)
an = lambda e0: 100 * (2 * aniso(((1 + e0) ** 2, (1 - e0) ** 2, 1)) - 1); an2 = lambda e0: 100 * (2 * aniso(((1 + e0) ** 2, (1 - e0 / 2) ** 2, (1 - e0 / 2) ** 2)) - 1)
add("anisotropy", f"at $\\varepsilon=0.1$ it is ${F(an(0.1))}\\%$ (${F(an2(0.1))}\\%$ in the second case), and one per cent takes $\\varepsilon\\approx{F(optimize.brentq(lambda e0: an(e0) - 1, 0.1, 0.5), 1)}$")
def quart(e0): z0 = [integrate.quad(lambda r0: r0 ** (2 + n0) * math.exp(-r0 * r0 / 2 - e0 * r0 ** 4), 0, 20)[0] for n0 in (0, 1, 2)]; return 100 * (2 * KPT * math.sqrt(z0[2] / z0[0]) / (z0[1] / z0[0]) - 1)
add("a quartic term", f"computed in full, with the term in the exponent, it moves it by $-{F(-quart(0.01), 1)}\\%$"); add("a quartic term, falsifiers", f"would move it by $-{F(-quart(0.01), 1)}\\%$, an anisotropy of $\\varepsilon=0.1$ by ${F(an(0.1))}\\%$")
Hs = [math.sqrt(0.6847) * 67.4e3 / 3.0856775814913673e22, 67.4e3 / 3.0856775814913673e22]; SdS = math.pi * 299792458.0 ** 5 / (6.67430e-11 * 1.054571817e-34 * Hs[0] ** 2); e10 = lambda x: (x / 10 ** math.floor(math.log10(x)), math.floor(math.log10(x)))
Lh = [2.99792458e5 / (h0 * 3.0856775814913673e19) / 1e3 for h0 in Hs]; add("the lengths", f"$L_T=\\hbar c/(k_BT_{{\\rm dS}})=2\\pi c/H_\\Lambda={F(2 * math.pi * Lh[0], 1)}$\\,Gpc"); add("the lengths on alt", f"On alt each is ${F(Lh[1] / Lh[0])}$ times as long"); add("the horizon", f"($c/H_\\Lambda={F(Lh[0])}$\\,Gpc)")
ts = [one(r"R-LOC V: .*?p95 ([\d.e-]+); .*?p95 ([\d.e-]+)\nR-LOC S: .*?p95 ([\d.e-]+); .*?p95 ([\d.e-]+)", rd("closure_2026_12_17", "TSC1_tvp_a0_scatter", f0)) for f0 in ("tsc1_tvp_scatter.out", "tsc1_alt.out")]
add("one a0 for all galaxies", f"at most ${F(1e3 * max(float(ts[0][0]), float(ts[0][2])), 1)}\\times10^{{-3}}$\\,dex on canonical and ${F(1e3 * max(float(ts[1][0]), float(ts[1][2])), 1)}\\times10^{{-3}}$ on alt (95th percentile, both forms), and a surface-brightness slope below ${F(math.ceil(1e4 * max(float(ts[0][1]), float(ts[0][3]))), 0)}\\times10^{{-4}}$ and ${F(math.ceil(1e5 * max(float(ts[1][1]), float(ts[1][3]))) / 10, 1)}\\times10^{{-4}}$\\,dex/dex")
m0, x0 = e10(SdS / (16 * math.pi)); m9, x9 = e10(4 * math.pi / SdS); mS, xS = e10(SdS)
add("the monodromy, put right", f"this needs $n=S_{{\\rm dS}}/16\\pi\\approx{F(m0)}\\times10^{{{x0}}}$ for the canonical $S_{{\\rm dS}}={F(mS, 3)}\\times10^{{{xS}}}$; the $\\kappa^2$ grid spacing is $4\\pi/S_{{\\rm dS}}={F(m9)}\\times10^{{{x9}}}$")
add("the menu of conversions", "times $\\kT$ give " + ", ".join(f"${F(KPT * q0, 4)}$" for q0 in (0.5, 1, 2 * math.pi, 1 / (2 * math.pi), 4 * math.pi / 3)) + f" and ${F(KPT * 8 * math.pi / 3, 4)}$")
add("the rivals, falsifiers", f"$p=3$ with ${F(kap(3, 3), 7)}$ (${F(100 * (1 - 2 * kap(3, 3)), 3)}\\%$ off, so $2\\sigma$ takes $a_0$ to ${F(50 * (1 - 2 * kap(3, 3)), 3)}\\%$)")
add("the rivals in other dimensions", f"$(4,2)$ gives ${F(kap(4, 2), 7)}$ (${F(100 * (1 - 2 * kap(4, 2)), 3)}\\%$, ${F(50 * (1 - 2 * kap(4, 2)), 3)}\\%$) and $(2,4)$ gives ${F(kap(2, 4), 6)}$ (${F(100 * (2 * kap(2, 4) - 1), 3)}\\%$)")
caps = {n0: len(re.findall(r"depends on axioms", rd(*KA, n0 + "_axioms.out"))) for n0 in re.findall(r"lake build (\w+)", rd(*KA, "build.sh"))}
add("theorems and libraries", f"({I(sum(caps.values()))} captured theorems in fifteen libraries, no \\texttt{{sorry}}, standard axioms only)")

# ---------------------------------------------------------------- 5c. what version 1.24 brought in: read from the record
db = rd("closure_2026_11_10", "DSB1_dwarf_systematics_blind", "RESULT.md"); DS = "closure_2026_12_27", "DSB2_satellites_with_the_short_range_stiffness"; DJ = js(*DS, "dsb2.json"); r2 = lambda s0: f"{v(s0):.2f}"
rowd = lambda k, L0: [[DJ[f]["classes"][k][L0]["median"], *DJ[f]["classes"][k][L0]["ci95"]] for f in ft]; br = lambda s0: f"${r2(s0[0])}\\,[{r2(s0[1])},{r2(s0[2])}]$"; u0, un, a1 = rowd("MW ultra-faint", "25"), rowd("MW ultra-faint", "none (DSB1)"), rowd("bright M31", "25")
add("the ultra-faints fail", f"Their stars are pulled harder than it says, by {br(u0[0])}\\,dex on canonical and {br(u0[1])} on alt"); add("the ultra-faints without the stiffness", f"Taken by itself the law misses them by {br(un[0])} and {br(un[1])}")
add("Andromeda's dwarfs have no power", f"{I(m31[0])} of Andromeda's miss by {br(a1[0])} and {br(a1[1])}\\,dex")
low = {f: {float(k): x0["label"] for k, x0 in DJ[f]["least"].items()} for f in ft}; first = max(min(k for k, w0 in low[f].items() if w0 == "B FAILS HIGH") for f in ft); s17n = one(r"L\* = (13\.\d) / (13\.\d) pc, the least that the outer star clusters allow", rd(*DS, "RESULT.md"))
add("the lengths that fail", f"and so does every length from about ${I(first)}$\\,pc up, while the star clusters ask for ${I(math.floor(float(s17n[0])))}$ or more")
sc = rd("closure_2026_11_13", "CJ1_candidate_completion", "SCORECARD.md"); w2, co = rd("closure_2026_11_14", "WLJ2_power_and_lensing_amplitude_exact_junction", "RESULT.md"), rd("closure_2026_11_09", "CO2_form_b_amplitude_pinned", "RESULT.md"); pv = [one(rf"\| Ec3 {k} \|[^\n]*? 1\d\d\.\d+ \((0\.\d+)\) \|", w2)[0] for k in ("can", "alt")]; x = one(r"is best at sigma8 \*\*(0\.\d+) \+- 0\.\d+\*\*", co) + one(r"The pinned fit gives (0\.\d+),", co) + one(r"With that taken out four ways, p is (0\.\d+) to (0\.\d+) \(TENSION\)", co)
add("the lensing amplitude", f"($\\sigma_8$ of ${F(x[1])}$ against ${F(x[0])}$). Compared in full, form~B's halos leave a chance of ${F(pv[0], 3)}/{F(pv[1], 3)}$"); add("the lensing amplitude, the noise taken out", f"a like comparison rises to between ${F(x[2], 3)}$ and ${F(x[3], 3)}$")
z0 = one(r"\| REF can \|[^\n]*? 1\d\d\.\d+ \((0\.\d+)\) \|", w2)[0]; add("the same without the law", f"A cold component without the law does little better (${F(z0, 3)}$)"); add("the same, in the list of references", f"(form~B's halos: $p={F(pv[0], 4)}/{F(pv[1], 4)}$; the reference alone ${F(z0, 4)}$)")
add("the calm simulated galaxy", f"shows false steps of ${F(one(r'rms \*\*(8\.\d) km/s\*\*', rd(D22, 'KTG1_known_truth_galaxies', 'RESULT.md'))[0], 1)}$\\,km\\,s$^{{-1}}$ (rms)")
DF = "closure_2026_12_27", "DFB1_do_lone_discs_test_form_b"; do, dd = rd(*DF, "dfb1.out"), rd(*DF, "dfb1_diffuse.out"); x = re.findall(r"last ring over R_3: largest (0\.\d+), median 0\.\d+; discs past the edge: 0 of (\d+)", do); add("no disc reaches the edge", f"({I(x[0][1])} discs; the outermost ring reaches at most ${F(max(q0[0] for q0 in x))}$ of the edge)")
fb, f6 = rd("closure_2026_12_05", "RTS1_relativistic_theory_specification", "FORM_B_RELATIVISTIC_THEORY.md"), rd("closure_2026_11_29", "FORM6_form_b_six_rules_adopted", "FORM_B_SIX_RULES.md"); x = one(r"\| v\*\(0\) \| (\d+\.\d) / (\d+\.\d) km/s", f6); add("form B's second rule", f"slower than ${F(x[0], 1)}/{F(x[1], 1)}$\\,km\\,s$^{{-1}}$ (today, canonical/alt)")
x = one(r"(2\.\d+) / (6\.\d+) against the gate at (4) \(XJ1", sc); add("the forest at matter level", f"passes on canonical (${F(x[0])}$ against a limit of ${I(x[2])}$) and fails on alt (${F(x[1])}$)")
w7 = one(r"\*\*way 1, three zones\*\* \| \*\*(0\.\d+) \+- (0\.\d+)\*\* \| \*\*(0\.\d+) \+- (0\.\d+)\*\*", rd("closure_2026_12_26", "WBM27_heavy_or_light_seen_apart", "RESULT.md")); add("wide pairs", f"they find ${F(w7[0])}\\pm{F(w7[1])}$ and ${F(w7[2])}\\pm{F(w7[3])}$ of the boost")
g5 = [float(q0) for q0 in re.findall(r"\| \*\*new, (?:canonical|alt)\*\* \| [^|]*\| [^|]*\| \*\*(0\.\d+) \+-", rd("closure_2026_12_26", "WBM25_do_the_two_readings_agree", "RESULT.md"))]; add("wide pairs, two readings", f"two ways of reading differ by about ${F(sum(g5) / 2, 1)}$")
h5 = one(r"That is (0\.\d+) to (0\.\d+) \(canonical\) and (0\.\d+) to (0\.\d+) \(alt\) of the law's pull", rd("closure_2026_12_25", "HBM5_why_the_two_programs_differ", "RESULT.md")); add("ultra-diffuse galaxies", f"read at ${F(h5[0])}$ to ${F(h5[1])}$ (canonical, fragile) and ${F(h5[2])}$ to ${F(h5[3])}$ (alt)")
lg = one(r"those (0\.10) to (0\.16) dex lighter than the average were NOT DECIDED [^.]*\. By the density they fail, (3\.7) sigma and more\. From (0\.2) dex lighter to (0\.1) dex heavier every one fails, on each footing", mgr.replace("(HEQ1 had tried one, 0.1 dex lighter)", "")); add("halos of other weights", f"from ${F(lg[3], 1)}$\\,dex lighter to ${F(lg[4], 1)}$\\,dex heavier than that average every one fails, on each footing, and those the speeds would let pass (${F(lg[0])}$ to ${F(lg[1])}$\\,dex lighter) fail by the density, by ${F(lg[2], 1)}\\sigma$ or more")
c5 = one(r"At μ_K/H = 4\.4e4 \(μ⁻¹ = (100) kpc\) the rate reaches [\d.e]+ H \(β = 1\) and (900) H \(β = 1e-3\)", rd("covariant_push_2026_10_22", "C5_health", "README.md")); add("the window with the dust", f"at up to about ${I(c5[1])}\\,H$ for $\\beta=10^{{-3}}$ and $1/\\mu_K={I(c5[0])}$\\,kpc")
s1 = rd("closure_2026_12_19", "SPC1_superluminal_branch_cherenkov", "SPC1_RESULT.md"); x = one(r"(168) points \((2) footings × (12) backgrounds incl\. y = 1e8 × (7) angles\)", s1); add("the superluminal branch, its points", f"at every one of {I(x[0])} points ({I(x[1])} footings, {I(x[2])} backgrounds with the cosmic ray's own field among them, {I(x[3])} angles)")
add("the superluminal branch, the loss", f"the energy-loss distance is at least ${F(one(r'the smallest D is (3\.8)e76 m', s1)[0], 1)}\\times10^{{76}}$\\,m")
gd = rd("closure_2026_12_20", "GDK1_superluminal_graviton_decay", "GDK1_RESULT.md"); nr = one(r"G2 PASS .*?; (\d+) NOT EVALUABLE cells", rd("closure_2026_12_20", "GDK1_superluminal_graviton_decay", "gdk1_decay.out"))[0]; nn = str(I(nr)); add("cells that could not be rated", f"{nn[:2]}\\,{nn[2:]} more cells could not be rated")

# ---------------------------------------------------------------- 6. words, and what no single number shows
cell = lambda g: one(rf"(?:\\\\|\\midrule) {g} & ([^&]+) &", tex)[0].replace("\\newline", "").strip()
fig = " ".join(subprocess.run(["pdftotext", "-layout", os.path.join(HERE, "figures", "fig_gateboard.pdf"), "-"], capture_output=True, text=True).stdout.replace("·", " ").split())
npass = len(re.findall(r"G\d+", one(r"\\midrule (G1, [^&]+) & PASS", tex)[0])); fails = ("G0b", "G2", "G10c", "G11a", "G12"); open_ = ("G13a", "G15", "G16")
meta = json.load(open(os.path.join(HERE, "FLAGSHIP_v1_24.zenodo.json"), encoding="utf-8"))["metadata"]; desc = meta["description"]
new, tail = desc[desc.index("<b>Version 1.24</b>"):desc.index("<b>Version 1.23</b>")], desc[desc.rindex("The paper also states"):]
cites = {k.strip() for g in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", tex) for k in g.split(",")}; bib = re.findall(r"\\bibitem\{([^}]*)\}", tex)
bibtext = tex[tex.index("\\begin{thebibliography}"):].replace("\\_", "_").replace("\\allowbreak", "").replace(" ", "")
refs = [p0.rstrip(".") for p0 in re.findall(r"(?:closure_2026|campaign_|deepseek_push|covariant_push|rebuild_2026|kappa_1000|qwen)[A-Za-z0-9_/.+-]*", bibtext)]
LIB = re.findall(r"\\\\ \\texttt\{(\w+)\} & \d+ &", tex[tex.index("library & theorems & content"):]) ; LIB = [re.search(r"\\midrule \\texttt\{(\w+)\}", tex[tex.index("library & theorems & content"):]).group(1)] + LIB
X = [("the words of the table give the counts", (npass, sum(cell(g).startswith("FAILS") for g in fails), sum(cell(g).startswith("NOT DECIDED") for g in open_)) == tuple(map(int, c)) == tuple(map(int, al))),
     ("both sources give the same maximum", mx == mx2),
     ("the figure prints the same card, maximum and date", all(w in fig for w in (f"{c[0]} PASS {c[1]} FAILS (G0b POSTULATED, G2, G10c, G11a, G12) {c[2]} NOT DECIDED (G13a, G15, G16)", f"Reachable maximum {mx[0]}/17", "gate card at 2026-12-26, the same on both footings", "(fragile)"))),
     ("the description prints the same card, and says that it does not move", "The gate card does not move" in new and f"at 26 December 2026: {c[0]} PASS / {c[1]} FAILS / {c[2]} NOT DECIDED on each footing" in tail),
     ("the description gives the measured kappa in force and names the old one once", f"{km[0]:.3f} +- {ks[0]:.3f} on the canonical and {km[1]:.3f} +- {ks[1]:.3f} on the alt footing" in desc and desc.count("0.530146") == 1),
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
     ("fifteen libraries: the table, the text and the build file agree", len(LIB) == 15 and "Fifteen libraries are installed" in tex and all(f'"{n}"' in rd("fable_independent_2026", "lean_2026", "lakefile.toml") for n in LIB) and "Eight libraries" not in tex),
     ("a spread of a0 is not called harmless: the paper says it would speak against TVP and frozen v3s", "they are a problem for both, as for every law with one $a_0$" in tex and "That does not prove such draws" in tex and "We do not count it as proved" in tex and "a problem for every constant-a0 law" in " ".join(rd("closure_2026_12_17", "TSC1_tvp_a0_scatter", "TSC1_RESULT.md").split())),
     ("K20's results: the program's list, its sabotage and this audit agree", K20["failed"] == [] and js(*KA, "kappa20_results_MUTATE.json")["failed"] == ["Q1", "Q3", "Q4"] and all(abs(k20[q0] - kap(*q0)) < 1e-12 for q0 in near5) and "& 5/5 & 2/5 & Q1, Q3, Q4 (third moment for the second)" in tex),
     ("the libraries of the build script are those of the table, with the numbers of theorems printed there", set(caps) == set(LIB) and all(re.search(rf"\\texttt\{{{n0}\}} & {k0} &", tex) for n0, k0 in caps.items()) and sum(caps.values()) == 95),
     ("seventeen scripts: the table and the lane agree", len(re.findall(r"kappa\d+\\_", tex[tex.index("script & normal & MUTATE"):tex.index("kappa19")])) == 17 and "seventeen scripts" in tex and "sixteen scripts" not in tex),
     ("the satellites: the words, five other ways and the lengths are those of the two programs", "Frozen reading STOPPED AT KA-c; amended reading NO POWER" in db and DJ["word"] == "FAILS AGAIN WITH THE STIFFNESS IN" and not any(DJ["fragile"].values()) and all([x0["label"] for x0 in DJ[f]["ultra_faint_variants"].values()] == ["B FAILS HIGH"] * 5 and [DJ[f]["classes"][k]["25"]["label"] for k in ("MW ultra-faint", "MW classical", "bright M31", "Coma UDGs")] == ["B FAILS HIGH"] + ["NO POWER"] * 3 and all((w0 == "B FAILS HIGH") == (k >= 6) for k, w0 in low[f].items()) for f in ft) and "This was computed after the fact, with the numbers for the scatter alone known, and in one program only" in tex),
     ("form B is told as its own pages tell it", "at P9 no static solution of the" in fb and "NOT CONSTRUCTIBLE in form B's action family" in fb and "**mu_K = 1e9 per Mpc (P9)**" in rd("closure_2026_12_03", "OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md") and "($\\mu_K=10^9\\,\\mathrm{Mpc}^{-1}$, chosen on 3 December 2026, after the data)" in tex and "no static solution of the action gives the law in galaxies" in tex and "neither the bend nor the slow fall arises" in clf),
     ("discs and diffuse galaxies lie inside form B's edge, and the paper says that they test it", do.count("discs past the edge: 0 of 506") == 2 and dd.count("past the edge: 0") == 4 and "CHECKS PASS" in do and "CHECKS PASS" in dd and tex.count("do not test form~B") == 1 and "(Versions up to 1.23 said that the discs do not test form~B.)" in tex and "Form~B asks the same pull of a lone one" in tex),
     ("the description on Zenodo gives the new numbers of the paper", all(w0 in new for w0 in (f"the rule gives {F(KPT, 4)} and not 1/2", f"moves it by -{F(-100 * shift(half_), 1)} percent in one reading and by +{F(grow(0.5), 0)} percent in another", f"p = 3 ({F(kap(3, 3), 6)})", f"takes a0 to {F(100 * (1 - 2 * kap(3, 3)) / 2)} percent", f"(a miss of {r2(u0[0][0])} dex on both footings; not a blind test)", "the project has no complete theory", "kappa stays fitted in the frozen action")) and r2(u0[0][0]) == r2(u0[1][0])),
     ("every path that the list of references names is on disk", len(refs) == 70 and all(os.path.exists(os.path.join(ROOT, p0)) for p0 in refs)),
     ("G11a: the paper says who sets the word, and that a page of the record disagrees", "No dated decision of Carl's says C2 overrides" in g11 and "sets the word; none exists. An older closing page, which calls the row closed whatever the data, has not been reconciled with that decision" in tex),
     ("the lane's graded word on Cherenkov radiation is told", "CHER1-WIDE-WINDOW-SURVIVES" in rd("closure_2026_12_19", "CHER1_gravitational_cherenkov_window", "CHER1_RESULT.md") and "The lane's graded word said the opposite, that a wide window survives" in tex),
     ("both graviton lanes own up to a planted fault that did not bite", "**did not bite as registered**" in gd and "**did not bite**" in rd("closure_2026_12_20", "GKV1_khronon_graviton_vertex", "GKV1_RESULT.md") and "one of its planted faults did not bite as registered" in tex and "One of its planted faults did not bite either" in tex),
     ("the speed bound for any direction is on the lane's page", "any field-space direction (addendum A1)" in rd("closure_2026_12_19", "CNG2_lorentz_invariant_nogo", "CNG2_RESULT.md")),
     ("the older sayings are gone", not any(w in tex for w in ("no external field moves it", "with no fitted number", "thirteen other routes", "chartered before any number", "K12 shows $\\kappa(c)>1/2$ for every finite", "the coupling structure itself", "Bekenstein--Hawking quarter$", "parameter-free route", "dense set", "not a fitted constant", "trace-fixed", "neither fail stands", "fails by construction"))),
     ("frozen v3s still says FITTED, and so does the project", "Frozen v3s stays FITTED" in tex and "the project as a whole counts it as fitted" in tex and "The project has no complete theory" in tex)]
out = [f"{'pass' if w in tex else 'FAIL'}  {n}: {w}" for n, w in E]; good = sum(w in tex for _, w in E); bad = [n for n, ok in X if not ok]
if MUT: last = f"MUTATE: {len(E) - good} of {len(E)} entries fail (every one must)"; code = int(good != 0)
else: out += [f"{'pass' if ok else 'FAIL'}  extra: {n}" for n, ok in X]; last = f"AUDIT: {good} of {len(E)} entries pass; extra checks failed: {len(bad)} of {len(X)}"; code = int(good != len(E) or bool(bad))
print("\n".join(out + [last])); open(os.path.join(HERE, "FLAGSHIP_v1_24_audit" + ("_MUTATE" if MUT else "") + ".out"), "w").write("\n".join(out + [last]) + "\n"); sys.exit(code)
