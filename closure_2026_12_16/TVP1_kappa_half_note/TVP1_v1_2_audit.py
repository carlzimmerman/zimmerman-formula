#!/usr/bin/env python3
"""TVP1 v1.2 audit: every number the note prints is read again from the file that produced it, or computed again, and the sentence
built from it is looked for in the note.

  python3 -B TVP1_v1_2_audit.py            writes TVP1_v1_2_audit.out
  python3 -B TVP1_v1_2_audit.py --mutate   every source number is shifted first; every entry must then fail
kappa = 1/2 follows only inside the TVP completion and is FITTED in frozen v3s. Footings never pooled. Adopts nothing.
"""
import json, math, os, re, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); MUT = "--mutate" in sys.argv
rd = lambda *p: open(os.path.join(ROOT, *p), encoding="utf-8").read()
js = lambda *p: json.loads(rd(*p))
KA, C17, C18 = ("deepseek_push", "another_kappa_attempt"), "closure_2026_12_17", "closure_2026_12_18"
raw = open(os.path.join(HERE, "TVP1_kappa_half_2026.tex"), encoding="utf-8").read(); tex = " ".join(raw.split())


def one(pat, text):
    m = re.search(pat, text, re.S)
    if not m: sys.exit(f"AUDIT CANNOT READ ITS SOURCE: {pat}")
    return m.groups()


def v(x, n=2):   # in a --mutate run every number moves away from zero, by more where it is printed as a whole number
    x = float(x); d = 0.37 if n else 1.37; return x + (d if x >= 0 else -d) if MUT else x
F = lambda x, n=2: f"{v(x, n):.{n}f}"
I = lambda x: int(x) + (1 if MUT else 0)
W = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten", 11: "eleven", 12: "twelve", 14: "fourteen", 15: "fifteen", 16: "sixteen", 17: "seventeen"}
N = lambda x: W.get(I(x), f"<{I(x)}>")
E = []; add = lambda name, want: E.append((name, want))
pi = math.pi; PT = math.sqrt(2 / (3 * pi))

# ---------------------------------------------------------------- 1. the two footings and the measured value
k7 = rd(*KA, "kappa7_dictionary.out"); num = r"([\d.]+)e(-\d+)"
foot = {n: one(rf"{n} *: H [^;]+; rho [^;]+; a_T {num}; a0 {num}; rel ([\d.]+)e([-+]\d+)", k7) for n in ("canonical", "alt")}
can, alt = foot["canonical"], foot["alt"]; a0c, a0a = float(can[2]) * 10 ** int(can[3]), float(alt[2]) * 10 ** int(alt[3])
add("a0 on the two footings", f"they give $a_0={F(can[2], 4)}\\times10^{{{can[3]}}}$ and ${F(alt[2], 4)}\\times10^{{{alt[3]}}}\\,$m\\,s$^{{-2}}$")
add("table, canonical", f"canonical & ${F(can[0], 6)}\\times10^{{{can[1]}}}$ & ${F(can[2], 6)}\\times10^{{{can[3]}}}$ (rel.\\ ${F(can[4], 1)}\\times10^{{{int(can[5])}}}$)")
add("table, alternative", f"alternative & ${F(alt[0], 6)}\\times10^{{{alt[1]}}}$ & ${F(alt[2], 6)}\\times10^{{{alt[3]}}}$ (rel.\\ 0)")
cfg = js("campaign_fresh_gravity", "CFG493_kappa_combined", "cfg493_kappa_combined_results.json"); com = cfg["combined"]; pct = math.log(10) * com["sigma"] * 100
add("measured a0", f"is ${F(com['a0'] * 1e11)}\\times10^{{-11}}\\,$m\\,s$^{{-2}}$ with an error of {F(pct, 0)} per cent \\cite{{CFG493}}")
add("three routes", f"combined value, from {N(len(cfg['routes']))} routes that hardly depend on star masses")
k19 = js(*KA, "kappa19_results.json"); B = k19["B"]; bc, ba = B["canonical"], B["alt"]
add("measured kappa, abstract", f"The measured $\\kappa$, ${F(bc['kappa'], 3)}\\pm{F(bc['sigma'], 3)}$ or ${F(ba['kappa'], 3)}\\pm{F(ba['sigma'], 3)}$ for the two dark-energy densities")
add("measured kappa, section 1", f"That is $\\kappa={F(bc['kappa'], 3)}\\pm{F(bc['sigma'], 3)}$ on the canonical and ${F(ba['kappa'], 3)}\\pm{F(ba['sigma'], 3)}$ on the alternative footing")
q = next(x for n, x in cfg["variants"].items() if n.startswith("V3 kernel = quadrature"))
add("the other form of the law", f"the same data give ${F(q['kappa_L'], 3)}$ and ${F(q['kappa_c'], 3)}$")
uf = [1.20e-10 / (2 * a) for a in (a0c, a0a)]
add("the usual fit read as kappa", f"reads $\\kappa={F(uf[0])}$ and ${F(uf[1])}$. That is above $1/2$, by ${F((uf[0] - 0.5) / (0.2 * uf[0]), 1)}$ and ${F((uf[1] - 0.5) / (0.2 * uf[1]), 1)}$ of its systematic error")
add("measured alpha", f"is ${F(bc['alpha'])}\\pm{F(bc['alpha_sigma'])}$ on the canonical and ${F(ba['alpha'])}\\pm{F(ba['alpha_sigma'])}$ on the alternative footing")
half, un = "Gaussian TVP (d=3,p=2)", "kappa = pi (Unruh matching)"; pc, pa = bc["pulls"], ba["pulls"]
add("2 pi is ruled out, 1 is allowed", f"by ${F(pc[un], 1)}$ and ${F(pa[un], 1)}$ standard errors in $\\log a_0$, and allows $\\alpha=1$, which lies ${F(pc[half])}$ and ${F(pa[half])}$ standard errors above it")
khs = one(r"\$1/2\$ lies at \$\+([\d.]+)\\sigma\$ and \$\+([\d.]+)\\sigma\$ \(as the PAS note prints them\)", rd("closure_2026_12_03", "KHS1_kappa_half_status_note", "KHS1_kappa_half_status_2026.tex"))
sd = com["sigma"]; val = lambda b: {n: b["kappa"] * 10 ** (x * sd) for n, x in b["pulls"].items() if n != un}; vc, va = val(bc), val(ba); lin = lambda b, d: sum(abs(x - b["kappa"]) <= 2 * b["sigma"] for x in d.values()); near1 = min(vc, key=lambda n: abs(vc[n] - bc["kappa"]))
add("1/2 against the measurement, section 6", f"lies below $1/2$ by ${F(pc[half])}$ and ${F(pa[half])}$ standard errors in $\\log a_0$, or by ${F(khs[0])}$ and ${F(khs[1])}$ with the errors printed for $\\kappa$ itself. Of {N(len(vc))} candidate values, $1/2$ among them, {N(bc['within2'])} (canonical) and {N(ba['within2'])} (alternative) lie within two errors in $\\log a_0$ \\cite{{K19}}, and {N(lin(bc, vc))} and {N(lin(ba, va))} with the errors on $\\kappa$.")
nearer = {n for n in vc if n != half and abs(pc[n]) < abs(pc[half]) and abs(pa[n]) < abs(pa[half])}
add("what lies nearer than 1/2", f"{N(len(nearer)).capitalize()} of the other {N(len(vc) - 1)} lie nearer to the measurement than $1/2$ on both footings: $4/(3\\pi)={F(vc[near1], 4)}$, the thermal value ${F(PT, 4)}$, and the values of Section~5 for $(d,p)=(3,4)$ and $(4,2)$, ${F(vc['p=4 Gaussian (d=3)'], 4)}$ and ${F(vc['d=4 Gaussian'], 4)}$")

# ---------------------------------------------------------------- 2. the numbers of the derivation, computed again
add("thermal value", f"\\sqrt{{\\frac{{2}}{{3\\pi}}}}={F(PT, 6)}\\ldots"); add("thermal value, abstract", f"$cH_\\Lambda/2\\pi={F(PT, 4)}\\,c\\sqrt{{G\\rho_\\Lambda}}$")
add("missing factor", f"$1/(2\\kappa_{{\\rm PT}})=\\sqrt{{3\\pi/8}}={F(1 / (2 * PT), 6)}$"); add("thermal value, section 6", f"is left with $\\kappa_{{\\rm PT}}={F(PT, 4)}$")
kdp = lambda d, p: PT * math.sqrt(math.gamma((d + 2) / p) * math.gamma(d / p)) / math.gamma((d + 1) / p)
grid = sorted((abs(kdp(d, p) - 0.5), d, p) for d in range(1, 7) for p in range(1, 7)); hit, near = grid[0], grid[1]; one_pc = [g for g in grid[2:] if g[0] < 0.005]; d3 = [g for g in grid[1:] if g[1] == 3][0]
add("fixed-mean rival", f"gives $\\kappa_{{\\rm ME}}={F(kdp(3, 1), 6)}$, not $1/2$")
add("grid: the only hit and the nearest", f"only $(d,p)=({I(hit[1])},{I(hit[2])})$ gives $1/2$. Others come close. The nearest is ${F(kdp(near[1], near[2]), 6)}$ for $({I(near[1])},{I(near[2])})$, {F(200 * near[0], 1)} per cent off, and {N(len(one_pc))} more lie within one per cent")
add("grid: the nearest with d = 3", f"With $d=3$ the nearest is ${F(kdp(3, d3[2]), 6)}$ for $p={I(d3[2])}$, {F(200 * d3[0], 1)} per cent off")
add("what tells it from 1/2", f"To tell $1/2$ from the nearest value with $d=3$ in Section~5, ${F(kdp(3, d3[2]), 6)}$, at two standard errors takes $a_0$ to {F(100 * d3[0], 1)} per cent; the error today is {F(pct, 0)} per cent")
st = {"mean": math.sqrt(8 / pi), "rms": math.sqrt(3), "mode": math.sqrt(2), "component": 1.0}; pairs = {(i, j): PT * st[j] / st[i] for i in st for j in st}; rest = {k: x for k, x in pairs.items() if k != ("mean", "rms")}
close = min(rest, key=lambda k: abs(rest[k] - 0.5))
add("sixteen pairs", f"The other {N(len(rest))} lie between ${F(min(rest.values()), 3)}$ and ${F(max(rest.values()), 3)}$. The nearest is ${F(rest[close], 3)}$, with $a_T$ as the most probable value and $a_0$ as the mean")
xr = math.sqrt(3 * pi / 8) / (2 * pi)
add("the field against cH", f"The field's rms, which is $a_0$ in this reading, is ${F(xr)}\\,cH_\\Lambda$, and at such accelerations the excess over $T_{{\\rm dS}}$ grows with the square. By the same rule the thermal scale would then be a second moment too, and $\\kappa$ would be $\\kappa_{{\\rm PT}}={F(PT, 4)}$")
add("the same rule, abstract", f"In de~Sitter space, where TVP-1 puts the field, the same rule would give ${F(PT, 4)}$")
add("Unruh matching", ("and would give $\\kappa=\\pi$ (Lean \\texttt{unruh\\_matching\\_kappa\\_pi})" if abs(v(2 * pi) / 2 - pi) < 1e-12 else "another number"))
jx = one(r"kappa_Jx = 8\*sqrt\(2461\)/\(435\*sqrt\(pi\)\) = (0\.\d+)", rd(*KA, "kappa9_full_jx.out"))[0]; jr = one(r"measured: kappa=(0\.\d+); kappa-1/2", rd(C18, "KR23_rms_jx_close_lean", "kr23_rms_jx_close.out"))[0]
add("not exactly quadratic", f"the same steps give ${F(jx, 4)}$, or ${F(jr, 4)}$ if the temperature is matched to that law's own rms")
add("the models of 1999", f"that is $\\kappa={F(2 * math.sqrt(8 * pi / 3))}$ and ${F(math.sqrt(8 * pi / 3))}$")

# ---------------------------------------------------------------- 3. the attempts to derive the thermal scale; the coherent field
af = {k: r for k, r in js(C18, "AFA1_alpha_from_action", "afa1_results.json")["routes"].items() if not r["definitional"]}; al = [r["alpha"] for r in af.values()]
kin = [a for a in al if isinstance(a, (int, float)) and abs(a - 2 * pi) < 1e-9]; free = [a for a in al if not isinstance(a, (int, float))]; oth = [a for a in al if isinstance(a, (int, float)) and abs(a - 2 * pi) >= 1e-9]
add("routes to alpha", f"followed {N(len(al))} other routes to $\\alpha$. {N(len(kin)).capitalize()} come from the kinematics of an action, and all {N(len(kin))} give $2\\pi$. {N(len(oth)).capitalize()} give other numbers, the nearest to one being ${F(min(oth, key=lambda a: abs(a - 1)), 3)}$. The last is TVP-1's own field, whose open constant allows any $\\alpha$")
k1, k2 = (int(x.replace(",", "")) for x in one(r"Here are ([\d,]+) routes .*? on top of the ([\d,]+) earlier attempts and suggestions on record\. None of them derives it", rd("kappa_1000", "README.md")))
add("the long list of routes", f"has listed over {N((k1 + k2) // 1000)} thousand other routes and suggestions for $\\kappa$, and none of them derives it")
tc = js(C17, "TCV1_tvp3_one_patch", "tcv1_results.json"); L = tc["L_T_Mpc"] / 1e3; sds = [r["sd_log10_kappa"] for r in tc["results"].values() if "sd_log10_kappa" in r]
add("thermal length", f"is {F(L, 1)}\\,Gpc ({F(L * a0c / a0a, 1)} on the alternative footing)")
add("spread of a classical field", f"one and the same $\\kappa$, a random number from a distribution about ${F(sum(sds) / len(sds), 1)}$\\,dex wide, and $1/2$ only by chance")
sb = rd("deepseek_push", "AGENTS_2026_12_17_KRXIV_HARVEST", "SB2_SPARC_replication_2612_25635.md"); row = lambda k: [float(x) for x in one(rf"\| {k} \| [^|]*\| \*\*(0\.\d+)\*\* [^|]*\| \+([\d.]+) \+- ([\d.]+) [^|]*\| (\d+)/(\d+) \|", sb)]; rows = [row(k) for k in ("correlated", "error floor", "independent")]; r0 = rows[0]; sig = [r[1] / r[2] for r in rows]; sp = [r[0] for r in rows]
add("spread of a0 from galaxy to galaxy", f"a spread of ${F(min(sp))}$\\,dex from galaxy to galaxy, and an $a_0$ that rises with surface brightness, by ${F(r0[1], 3)}\\pm{F(r0[2], 3)}$\\,dex per dex")
add("how sure they are", f"With each of {N(len(rows))} ways to model the errors of a rotation curve the spread is there and the rise has the same sign. But their sizes hang on that choice (${F(min(sp))}$ to ${F(max(sp))}$\\,dex, and ${F(min(sig), 1)}$ to ${F(max(sig), 1)}$ standard errors), and {I(r0[4] - r0[3])} of {I(r0[4])} galaxies drop out")

# ---------------------------------------------------------------- 4. the corrections and the wider theory
k4 = one(r"predicted single-draw \(deep-MOND max\): (0\.\d+) dex", rd(*KA, "kappa4_pg_uniformity.out")) + one(r"record grader rms: (0\.\d+) dex", rd(*KA, "kappa4_pg_uniformity.out"))
add("the withdrawn comparison", f"would scatter the radial-acceleration relation by ${F(k4[0], 3)}$\\,dex, where ${F(k4[1], 3)}$\\,dex is seen")
ng = int(one(r"PLANTED IN (\d+) SPARC GALAXIES", rd(*KA, "kappa19_data_side.out"))[0]); n3 = lambda x: f"{v(math.floor(1000 * x + 0.5) / 1000):.3f}"
add("what a planted draw leaves", f"Put by hand into {I(ng)} real galaxies, one draw for each leaves only ${n3(k19['canonical']['w'][1])}$ and ${n3(k19['alt']['w'][1])}$\\,dex on the two footings")
old = one(r"\$(0\.530146)\\pm(0\.037425)\$, made of two values that the record had superseded on 19 October 2026", " ".join(rd(*KA, "paper", "kappa_half_flagship_2026.tex").split()))
add("the replaced value", f"The earlier $\\alpha={F(2 * float(old[0]))}\\pm{F(2 * float(old[1]))}$ was made of two values that the project had replaced in October")
dec = rd("closure_2026_12_21", "MGR1_milky_way_gate_rescore", "CARLS_DECISION_2026-12-26_G12_DENSITY_COUNTS.md")
card = [one(r"canonical: \*\*(\d+) PASS / (\d+) FAILS\*\* \([^)]*\) \*\*/ (\d+) NOT DECIDED", dec), one(r"alt: \*\*(\d+) PASS / (\d+) FAILS\*\* \(the same five\) \*\*/ (\d+) NOT DECIDED", dec)]
add("the gate card", f"on a list of {N(sum(map(int, card[0])))} tests. That theory fails {N(card[0][1])} of them, one of these by a single paper on each footing, and {N(card[0][2])} more are undecided (26 December 2026;")
cnt = [one(rf"{k} COMPLETE: (\d+)/(\d+) checks PASS", rd(*KA, f)) for k, f in (("K5 THERMAL", "kappa5_thermal_derivation.out"), ("K6 CLOSURE", "kappa6_closure.out"), ("K7 DICTIONARY", "kappa7_dictionary.out"))]
add("script checks", f"pass {I(cnt[0][0])}/{I(cnt[0][1])}, {I(cnt[1][0])}/{I(cnt[1][1])} and {I(cnt[2][0])}/{I(cnt[2][1])} checks")

rev = rd(*KA, "claude_review_2026_12_17", "REVIEW.md"); nr = {x: n for n, x in W.items()}[one(r"## Addendum, 2026-12-18.*?All (\w+) scripts K3 to K16 rerun in a scratch mirror", rev)[0]]
add("the review's repeat", f"A review of 18 December 2026 ran the folder's {N(nr)} programs again and got identical outputs")
tested = {"(1,2)", "(1,1)", "(2,1)", "(2,2)"} & set(re.findall(r"\(q_T,q_v\)=(\(\d,\d\)): kappa", k7)) | set(re.findall(r"^ +(mode|component) \(a_T=", k7, re.M))
add("pairs tested before", f"Earlier versions had tested {N(len(tested))} of the {N(len(pairs))} (Lean"); items = tex[tex.index("\\paragraph{Changes from version 1.1"):tex.index("New is the Lean proof for all")].count("\\item ")
add("how many corrections", f"Version 1.2 corrects {N(items)} points of version 1.1"); add("how many corrections, section 6", f"{N(items - 1).capitalize()} things the note said around it did not hold, and one was incomplete")

# ---------------------------------------------------------------- 5. words, names and files
meta = json.load(open(os.path.join(HERE, "TVP1_v1_2.zenodo.json"), encoding="utf-8"))["metadata"]; desc = meta["description"]
body, notes = tex[:tex.index("\\paragraph{Changes from version 1.1")], tex[tex.index("\\paragraph{Changes from version 1.1"):]
bib = re.findall(r"\\bibitem\{([^}]*)\}", tex); cites = {k.strip() for g in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]*)\}", tex) for k in g.split(",")}
LEAN = {"ThermalKappa": "kl_nonneg kl_eq_zero_iff maxent_finset maxent_finset_eq thermal_kappa kappa_half", "AnotherKappa": "gauss_rms_over_mean maxwell_landing", "AnotherKappaFollowup": "laplace_rival_not_half",
        "ClosureKappa": "kappa_mode_ne_half kappa_component_ne_half kappa_swapped_ne_half", "DictionaryKappa": "kappa_PT_ne_half kappa_dictionary_landing degree_selection_only_one_two", "TVPTKappa": "unruh_matching_kappa_pi"}
mine, mout, mmut = (open(os.path.join(HERE, f), encoding="utf-8").read() for f in ("TVP1_moment_pairs.lean", "TVP1_moment_pairs.out", "TVP1_moment_pairs_MUTATE.out"))
named = [n.replace("\\_", "_") for g in re.findall(r"Lean ((?:\\texttt\{[^}]*\}(?:, | for )?)+)", tex) for n in re.findall(r"\\texttt\{([^}]*)\}", g)]; have = {n for x in LEAN.values() for n in x.split()} | {"kappaPair_half_iff"}
paths = [p.replace("\\_", "_").replace("}\\allowbreak\\texttt{", "") for p in re.findall(r"Internal record, \\texttt\{((?:[^}]|\}\\allowbreak\\texttt\{)*)\}", tex)]
arc = os.path.join(ROOT, *KA, "paper", "kappa_half_flagship_archive_2026.zip"); import zipfile
arcn = "\n".join(zipfile.ZipFile(arc).namelist()) if os.path.exists(arc) else ""
lt = rd("fable_independent_2026", "lean_2026", "lean-toolchain").strip(); mf = next(p for p in json.loads(rd("fable_independent_2026", "lean_2026", "lake-manifest.json"))["packages"] if p["name"] == "mathlib")
CR = ("FROZEN_CRITERIA.md", "FROZEN_CRITERIA_THERMAL.md", "FROZEN_CRITERIA_K7.md"); DU = (("FROZEN_CRITERIA_THERMAL.md", "kappa5_thermal_derivation.py"), ("FROZEN_CRITERIA_K6.md", "kappa6_closure.py"), ("FROZEN_CRITERIA_K7.md", "kappa7_dictionary.py"))
born, t = {}, None   # when each file first came into the project (author's time); empty where there is no git. The log runs from new to old
for l in ([] if MUT else subprocess.run(["git", "-C", ROOT, "log", "--diff-filter=A", "--format=@%at", "--name-only", "--"] + ["/".join(KA + (f,)) for f in sorted(set(CR) | {x for d in DU for x in d})], capture_output=True, text=True).stdout.split("\n")):
    if l.startswith("@"): t = int(l[1:])
    elif l.strip(): born[l.strip().split("/")[-1]] = t
ch = [born.get(f) for f in CR]; duo = [(born.get(a), born.get(b)) for a, b in DU]
first = " ".join(rd(*KA, "FROZEN_CRITERIA.md").replace("*", " ").split()); flag = " ".join(rd(*KA, "paper", "kappa_half_flagship_2026.tex").split()); act = rd("qwen_claude_field_theory", "papers_2026", "PAPER70_field_equations_closure_2026.tex"); plain = re.sub(r"\\texttt\{[^}]*\}", "", tex)
held = re.findall(r"error-weighted: a draw leaves (0\.\d+) dex", rd(*KA, "kappa19_data_side_MUTATE.out"))[:2]; rp = os.path.join(HERE, "TVP1_repeat.out"); rep = open(rp, encoding="utf-8").read() if os.path.exists(rp) else ""
km = f"{bc['kappa']:.3f} +- {bc['sigma']:.3f}", f"{ba['kappa']:.3f} +- {ba['sigma']:.3f}"
X = [("the only hit on the grid is exact to rounding", hit[1:] == (3, 2) and hit[0] < 1e-12 and near[0] > 1e-4),
     ("the four others within one per cent have another dimension", len(one_pc) == 4 and all(g[1] != 3 for g in one_pc) and near[1] != 3 and "all with $d\\ne3$" in tex),
     ("only (mean, rms) gives 1/2 among the sixteen pairs, and the nearest is (mode, mean)", len(pairs) == 16 and abs(pairs[("mean", "rms")] - 0.5) < 1e-12 and min(abs(x - 0.5) for x in rest.values()) > 0.01 and close == ("mode", "mean")),
     ("both footings of the card agree, and it adds to seventeen", card[0] == card[1] and sum(map(int, card[0])) == 17),
     ("K19 says that the exclusion falls", k19["joint"] == "THE EXCLUSION FALLS"),
     ("no old statement outside the notes on changes", not any(w in body for w in ("0.105", "0.056", "1.06\\pm", "g_{\\rm obs}", "nearest misses", "every earlier record", "Milgrom's scale", "responds linearly", "before any number", "mean response", "byte-for-byte"))),
     ("Milgrom's papers are cited for what is in them", body.count("Milgrom1999") == 1 and "\\cite[eq.~6]{Milgrom1999}" in body and "credits $2\\pi a_0\\approx cH_0$ to a paper of 1983 and adds $2\\pi a_0\\approx cH_\\Lambda$ \\cite[Section~6]{Milgrom2008}" in body and "\\cite[eq.~34]{Milgrom2009}, \\cite[eqs.~2 and 3]{Milgrom2020}" in body),
     ("well below cH the excess of the de Sitter temperature goes with the square, not in line", abs((math.sqrt(1 + xr * xr) - 1) / (xr * xr / 2) - 1) < 0.01 and (math.sqrt(1 + xr * xr) - 1) / xr < 0.1),
     ("the nearest candidate is 4/(3 pi) on both footings, and the thermal value is nearer than 1/2", abs(vc[near1] - 4 / (3 * pi)) < 1e-9 and min(va, key=lambda n: abs(va[n] - ba["kappa"])) == near1 and any(abs(x - PT) < 1e-9 for x in vc.values()) and bc["kappa"] < PT < 0.5 and ba["kappa"] < PT < 0.5),
     ("the four nearer values are the ones named", nearer == {near1, "rms-time dictionary", "p=4 Gaussian (d=3)", "d=4 Gaussian"} and abs(vc["p=4 Gaussian (d=3)"] - kdp(3, 4)) < 1e-9 and abs(vc["d=4 Gaussian"] - kdp(4, 2)) < 1e-9),
     ("the fit of the star masses hides about half of a draw", all(0.4 < 1 - k19[f]["w"][1] / float(x) < 0.6 for f, x in zip(("canonical", "alt"), held)) and "hides about half of such a draw" in tex),
     ("the repeat of 26 December is on record and went as it must", rep.count("identical to the stored one") == 6 and "DIFFER" not in rep and "FAIL" not in rep and rep.count("on the three standard axioms, no sorry") == 8 and re.search(r"REPEAT: (\d+) of \1 as they must be", rep) is not None),
     ("the files said to be deposited are the ones the publishing program sends", re.search(r'^FILES = (\[.*\])$', open(os.path.join(HERE, "TVP1_publish_v1_2.py"), encoding="utf-8").read(), re.M)[1] == json.dumps(["TVP1_kappa_half_2026.pdf", "TVP1_kappa_half_2026.tex", "TVP1_moment_pairs.lean", "TVP1_repeat.out"]) and "The new Lean file and the record of the repeat of 26 December are deposited with this note." in tex and "the new Lean file and the record of the repeat of 26 December" in desc + json.dumps(json.load(open(os.path.join(HERE, "TVP1_v1_2.zenodo.json"), encoding="utf-8")))),
     ("the fail that hangs on one paper is so marked in the decision", dec.count("FAILS, FRAGILE") >= 1 and "It is one paper" in dec),
     ("the printed errors on kappa are those of the status note", all(abs((0.5 - round(b["kappa"], 3)) / round(b["sigma"], 3) - float(x)) < 0.0051 for b, x in ((bc, khs[0]), (ba, khs[1])))),
     ("the one free route is TVP-1's own field", len(free) == 1 and [k for k, r in af.items() if not isinstance(r["alpha"], (int, float))][0].startswith("C1")),
     ("the first criteria file has the Gaussian, its mean, its rms and the one half", "mean magnitude is the de Sitter thermal acceleration a_T = k_B T_dS c / hbar" in first and "is its root-mean-square magnitude" in first and "exactly, i.e. kappa = 1/2" in first),
     ("it came before the criteria of TVP-1, and those before the degree rule's", None in ch or ch == sorted(set(ch))),
     ("each program came after its criteria", all(None in d or d[0] < d[1] for d in duo)),
     ("Lean and Mathlib are the versions named", lt.endswith("v4.34.0-rc2") and mf["inputRev"] == "v4.34.0-rc2" and "Lean 4.34.0-rc2 and the Mathlib of the same tag" in tex and "import RobustKappa" in rd(*KA, "TVPTKappa.lean")),
     ("the paper named for the action writes it with the switch", "[\\max(\\Pi,0)]^2" in act and "Adopted stiffness" in act and "doi:10.5281/zenodo.24092073" in tex and not any(w in tex for w in ("D\\!\\cdot\\!P", "(D_iP^i)^2"))),
     ("what the note says of the flagship's version 1.23 is so (skipped once a later version is in place)", "version 1.23" not in flag or "24" in one(r"version (1\.\d\d)", flag)[0] or all(w in flag for w in ("An Unruh--DeWitt detector responds linearly to", "\\int\\sqrt{-g}(D_iP^i)^2$", "before any number", "Milgrom's (1999) value", "the nearest fixed-$d=3$ rivals are the $p=4$", "was established before the response-degree rule was written down", "also quadratic in the field"))),
     ("no word that only the project knows", not re.search(r"\b(gate|gates|lane|lanes|planted|owner|Carl's|sigma-hat|K5|K6|K7)\b", plain)),
     ("no citation without its entry, no entry named twice, no entry never cited", not cites - set(bib) and len(bib) == len(set(bib)) and not set(bib) - cites),
     ("every Lean name the note prints is a theorem in the file it comes from", all(re.search(rf"theorem {n}\b", rd(*KA, f + ".lean")) for f, x in LEAN.items() for n in x.split()) and set(named) <= have and have <= {n.replace("\\_", "_") for n in re.findall(r"\\texttt\{([^}]*)\}", tex)}),
     ("the new Lean theorem says what the note says", "kappaPair s i j = 1 / 2 ↔ i = .mean ∧ j = .rms" in mine and not re.search(r"\bsorry\b", mine)),
     ("the new Lean file compiled on the standard axioms, and its sabotaged copy did not", mout.count("depends on axioms: [propext, Classical.choice, Quot.sound]") == 2 and "error" not in mout and "exit 0" in mout and "error" in mmut and "exit 1" in mmut),
     ("every internal record is on disk", len(paths) == 9 and all(os.path.exists(os.path.join(ROOT, p)) for p in paths)),
     ("all of them but the SB2 page are in the flagship's archive", not arcn or [p for p in paths if (p.split("/", 2)[-1] if p.startswith("deepseek_push/another") else p.split("/", 1)[-1] if p.startswith("closure_2026_12_1") else p) not in arcn] == [p for p in paths if "SB2_SPARC" in p]),
     ("the lane's scripts and Lean files are there too", not arcn or all(f"lane/{f}" in arcn for f in [k + ".lean" for k in LEAN] + ["kappa5_thermal_derivation.py", "kappa6_closure.py", "kappa7_dictionary.py"])),
     ("the note says that kappa stays fitted and that no complete theory exists", "and in the project as a whole, $\\kappa$ remains fitted" in tex and "None of the three inputs is derived. The landing came first: the first file of this work assumed a Gaussian with these two moments and already stated the $1/2$." in tex and "the project has no complete theory" in tex and "which this note assumes and does not derive" in tex),
     ("the description says the same", meta["version"] == "1.2" and all(w in desc for w in km) and "none of them derived" in desc and "remains fitted" in desc and "no complete theory" in desc and "fails five of seventeen tests" in desc and "already stated the 1/2" in desc and "0.4607" in desc and f"({items}) " in desc and f"({items + 1}) " not in desc and not any(w in desc for w in ("every earlier record", "excluded by SPARC", "gate card", "is in Milgrom's paper of 2020"))),
     ("version and date are printed once", tex.count("(version 1.2, 26 December 2026)") == 1),
     ("no home path and no repository address", not any(w in raw + desc + mine for w in ("/" + "Users/", "github" + ".com")))]
out = [f"{'pass' if w in tex else 'FAIL'}  {n}: {w}" for n, w in E]; good = sum(w in tex for _, w in E); bad = [n for n, ok in X if not ok]
if MUT: last = f"MUTATE: {len(E) - good} of {len(E)} entries fail (every one must)"; code = int(good != 0)
else: out += [f"{'pass' if ok else 'FAIL'}  extra: {n}" for n, ok in X]; last = f"AUDIT: {good} of {len(E)} entries pass; extra checks failed: {len(bad)} of {len(X)}"; code = int(good != len(E) or bool(bad))
print("\n".join([l for l in out if l.startswith("pass" if MUT else "FAIL")] + [last])); open(os.path.join(HERE, "TVP1_v1_2_audit" + ("_MUTATE" if MUT else "") + ".out"), "w", encoding="utf-8").write("\n".join(out + [last]) + "\n"); sys.exit(code)
