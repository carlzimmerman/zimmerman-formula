#!/usr/bin/env python3
"""JCF1 (FROZEN_CRITERIA.md, commit fce7ed3842): every input measured, every input's error counted: does form B's unchanged cluster rule fit all cluster samples at once?
    python3 -I jcf1.py -> jcf1.out, jcf1.json      (jcf1_rival.py first)     Linear algebra on stored rows; nothing is fitted in the graded number.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, math, os
import numpy as np
from scipy.stats import chi2
HERE = os.path.dirname(os.path.abspath(__file__)); D21 = os.path.dirname(HERE); REPO = os.path.dirname(D21); UP = os.path.join(REPO, "closure_2026_11_19"); J = lambda *p: json.load(open(os.path.join(*p))); OUT = []; RES = {}; LN = math.log(10); XN = 5.2715
def P(s=""): print(s, flush=True); OUT.append(s)
G3 = J(UP, "GLC3_where_the_gas_went", "glc3_results.json"); LC = J(D21, "LSC1_one_lensing_scale", "cache", "LEG_bin_G0.json")["cells"]; SB = J(UP, "SBC1_cluster_stellar_budget", "sbc1_results.json"); RV = {(p, h, f): J(HERE, "cache", f"rival_{p}_{h}_{f}.json") for p in ("hsc", "kids", "efeds", "pointed") for h in (.672, .686) for f in ("rec", "own")}; FK = RV["kids", .672, "rec"]["fstar"]; LG = RV["kids", .672, "rec"]["lgMgas"]
FGRID = ("0.10", "0.15", "0.20", "0.30", "0.45", "0.60"); JOB = {(m, f): J(UP, d, "cache_jobs", f"{t}_{f}.json") for m, d, t in (("M1", "GLC3_where_the_gas_went", "R2M1"), ("base", "SBC1_cluster_stellar_budget", "BASE"), ("P24", "GLC3_where_the_gas_went", "R2P24")) for f in FGRID if os.path.exists(os.path.join(UP, d, "cache_jobs", f"{t}_{f}.json"))}
KK = ["G-IN-Mall", "G-MID-T1", "G-MID-T2", "G-MID-T3", "G-OUT-M1", "G-OUT-M2", "G-OUT-M3"]; NAME = ["KiDS inner, all", "KiDS middle band, cool", "KiDS middle band, mid", "KiDS middle band, hot", "KiDS outer, light", "KiDS outer, middle", "KiDS outer, heavy", "HSC outer", "HSC 0.5-1.4 Mpc", "eFEDS 2e14", "eFEDS 5e13", "XXL", "LoCuSS", "CCCP", "CLASH", "SPT", "X-COP"]; N = 17; ix = {n: i for i, n in enumerate(NAME)}
K_, H_, E_, XX, PT, XC = np.arange(7), np.array([7, 8]), np.array([9, 10]), 11, [12, 13, 14, 15], 16; ER = np.r_[K_, H_, E_]; HS = np.r_[H_, E_, XX]; on = lambda i: np.isin(np.arange(N), i).astype(float); FX = G3["record"]["REC"]["base|primary"]["fx"]
def grid(m, get, f): fs = [q for q in FGRID if (m, q) in JOB]; return float(np.interp(math.log(f), np.log([float(q) for q in fs]), [get(JOB[m, q]) for q in fs]))
def base(kind, foot, h):
    """the record's outskirts, all four cells: SBC1's stored rows (equal to GLC3's 'base|primary' where that exists)"""
    k = f"{foot}|{h}"
    if kind in ("L", "Lanc"): return G3["H"][f"base|primary|{k}"][kind]
    if kind in ("2e+14", "5e+13"): return SB["cag5"][f"E1|{kind}|0.35"]["cells"][f"primary|{h}"]["L"]
    return (SB["cag5"]["SPT"] if kind == "SPT" else SB["cag2"][kind])["cells"][k]["L"]
SRC = [(7, G3["H"], "L", "sL", "L"), (8, G3["H"], "Lanc", "sLanc", "Lanc"), (9, G3["efeds"]["2e+14|0.35"], "L", "sL", "2e+14"), (10, G3["efeds"]["5e+13|0.35"], "L", "sL", "5e+13"), (11, G3["cag2"]["S4"], "L", "sL", "S4"), (12, G3["cag2"]["S1"], "L", "sL", "S1"), (13, G3["cag2"]["S2"], "L", "sL", "S2"), (14, G3["cag2"]["S3"], "L", "sL", "S3"), (15, G3["spt"], "L", "sL", "SPT")]; TAGS = {"M1": "R2M1|primary", "P24": "R2P24|primary"}
def rows(foot, h, m="M1"):
    """data over form B in dex (KiDS linear, so that each row's own score equals the card's), row errors S, effect of the outer gas, response per dex of stars"""
    hk = f"h0{int(round(h * 1000))}"; r, s, q, st = (np.zeros(N) for _ in range(4))
    for i, k in enumerate(KK): pr = lambda mm, ff: grid(mm, lambda j: math.log10(j["cells"][foot][hk][k]["pred"]), ff); f = FK[k]; c = LC[foot][hk][k]; p = c["pred"] * 10 ** (pr(m, f) - pr("base", f)); r[i], s[i], q[i], st[i] = (c["meas"] - p) / p / LN, c["s"] / p / LN, pr("base", f) - pr("M1", f), (pr("base", f * 10 ** -.05) - pr("base", f * 10 ** .05)) / .1
    for i, d, a, b, w in SRC: v = d[f"R2M1|primary|{foot}|{h}"]; r[i] = base(w, foot, h) if m == "base" else d[f"{TAGS[m]}|{foot}|{h}"][a]; s[i], q[i], st[i] = v[b], v[a] - base(w, foot, h), (d[f"R2M1|imf1.5|canonical|{h}"][a] - d[f"R2M1|primary|canonical|{h}"][a]) / math.log10(1.5)
    xm = lambda mm, ff, w="mean": grid(mm, lambda j: j["xcop"][foot][w], ff); r[16], s[16], q[16], st[16] = xm(m, FX), xm(m, FX, "rms") / math.sqrt(len(JOB["M1", "0.10"]["xcop_info"][foot])), xm("M1", FX) - xm("base", FX), (xm("base", FX * 10 ** .05) - xm("base", FX * 10 ** -.05)) / .1
    S = np.diag(s ** 2); S[9, 10] = S[10, 9] = (s[9] ** 2 + s[10] ** 2 - (0.602 * 0.14) ** 2) / 2; return r, S, q, st
def terms(q, st, eta=1.15, tau=(.059, .059), cen=(0., 0.), ge=(-.022, .032), de=(.053, .033), sx=.10, xc=.041, half=1., out=1., resp=None, dep=None, shalf=1.):
    """[(name, response vector, centre, size)]: true row = row + vector x centre. KiDS and HSC predictions already carry gas x 10^0.005 (ESH1 line 69, the card's base), eFEDS does not:
    the frozen centres -0.017 (eRASS1) and -0.017 + 0.048 (eFEDS) become -0.022 on the eRASS1 rows and +0.031 = -0.022 + 0.053 on eFEDS"""
    e = -eta * np.ones(N) if resp is None else resp
    T = [("KiDS shear scale", on(K_), cen[0], shalf * tau[0]), ("HSC shear scale", on(HS), cen[1], shalf * tau[1])] + [(f"{NAME[i]} lensing scale", on(i), 0., half * z) for i, z in zip(PT, (.017, .012, .033, .031))] + [("X-COP hydrostatic", on(XC), 0., half * xc), ("pointed gas scale", e, 0., half * .02), ("eRASS1 gas scale", e * on(ER), ge[0], half * ge[1]), ("eFEDS gas scale", e * on(E_), de[0], half * de[1]), ("stars", st, 0., half * sx), ("gas beyond R500", q, 0., half * out)]
    return T + ([("depletion factor", dep, 0., half * .024)] if dep is not None else [])
def evaluate(r, S, T, keep=None):
    rt = r + sum(v * c for _, v, c, _ in T); C = S + sum(z ** 2 * np.outer(v, v) for _, v, _, z in T); k = np.arange(len(r)) if keep is None else np.asarray(keep); rt, C = rt[k], C[np.ix_(k, k)]; x = float(rt @ np.linalg.solve(C, rt)); return x, len(k), float(chi2.sf(x, len(k))), rt, C
dl = lambda lam: math.log10((1 + XN * lam) / (1 + XN))                                    # shift of the prediction when the cold share is lam x the rule's
def share(rt, C):
    """the one constant share the rows ask for, exact in the share, range where chi-square rises by 1"""
    w = np.linalg.solve(C, np.ones(len(rt))); I = float(w.sum()); m = float(w @ rt) / I; inv = lambda d: (10 ** d * (1 + XN) - 1) / XN; return inv(m), inv(m - 1 / math.sqrt(I)), inv(m + 1 / math.sqrt(I)), I
word = lambda p: "CONSISTENT" if p >= .05 else "TENSION" if p >= .0027 else "INCONSISTENT"; order = ["INCONSISTENT", "TENSION", "CONSISTENT"]; worst = lambda ws: min(ws, key=order.index); CELLS = [(f, h) for f in ("canonical", "alt") for h in (.672, .686)]
P("JCF1: one joint test of form B's unchanged cluster rule; 17 rows, no fitted parameter; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing\n")
# ---------------- checks on the inputs
c1 = {"HSC outer": (.141, .152), "HSC 0.5-1.4 Mpc": (.124, .137), "eFEDS 2e14": (.273, .284), "eFEDS 5e13": (.389, .399), "XXL": (-.033, None), "LoCuSS": (-.026, -.013), "CCCP": (-.028, None), "CLASH": (-.045, None), "SPT": (-.026, None), "X-COP": (-.015, None)}; R0 = {h: rows("canonical", h) for h in (.672, .686)}
ka1 = max(abs(R0[h][0][ix[n]] - v[j]) for n, v in c1.items() for j, h in enumerate((.672, .686)) if v[j] is not None); kz = max(abs((c["meas"] - c["pred"]) / c["s"] - c["Z"]) for f in LC for hk in ("h0672", "h0686") for k, c in LC[f][hk].items() if k in KK); kb = max(abs(base(w, "canonical", .672) - d["base|primary|canonical|0.672"][a]) for i, d, a, b, w in SRC)
P(f"KA1 rows against the values printed in GLC3: max difference {ka1:.4f} dex (printed to 0.0005); KiDS scores from their own numbers: {kz:.1e}; record's outskirts, two stores: {kb:.1e}: {'PASS' if ka1 <= .001 and kz < 1e-6 and kb < 1e-6 else 'FAIL'}")
ft3 = G3["record"]["REC"]["base|primary"]["ft3"]; k2 = []
for h, want in ((.672, 2.27), (.686, 2.02)): hk = f"h0{int(round(h * 1000))}"; c = lambda m, w: grid(m, lambda j: j["cells"]["canonical"][hk]["G-OUT-M3"][w], ft3); k2.append(abs((c("base", "meas") - c("M1", "pred")) / c("base", "s") - want))
P(f"KA2 GLC3's row-20 scores (KiDS-1000) returned with the M1 ratio: off by {max(k2):.3f}: {'PASS' if max(k2) <= .05 else 'FAIL'}")
c7 = {p: J(HERE, "cache", f"rival_{p}_0.7_own.json") for p in ("hsc", "kids", "efeds")}; m1 = J(D21, "MIC1_measured_inputs_clusters", "mic1_hsc.json")["LCDM|S1_G0"]; w5 = J(UP, "CAG5_efeds_spt_lensing_amplitude", "cag5_results.json")["E1"]["words"]
k3 = [max(abs(c7["hsc"]["own"][k][0] - m1[k]["v"]) for k in ("out", "anc")), max(abs(math.log10(c7["kids"]["base"][k] / c7["kids"]["check: LSC1's own functions"][k])) for k in KK), max(abs(c7["efeds"]["check: star share 0.034"][m] - w5[f"{m}|0.35"]["LCDM"]["L"]) for m in ("2e+14", "5e+13"))]
P(f"KA3 the rival code at h 0.7: MIC1's HSC rows off by {k3[0]:.4f}, LSC1's KiDS functions by {k3[1]:.4f}, CAG5's eFEDS rows by {k3[2]:.4f} dex: {'PASS' if max(k3) <= .002 else 'FAIL'}")
# ---------------- the graded number
M = {}
for f, h in CELLS: r, S, q, st = rows(f, h); T = terms(q, st); M[f, h] = (r, S, q, st, T, *evaluate(r, S, T))
a, b = M["canonical", .672], M["canonical", .686]; P("\nrow (canonical, h 0.672 / 0.686)     data over form B, dex      gas put at its measured centre, full error      score")
for i, n in enumerate(NAME): e = [math.sqrt(z[9][i, i]) for z in (a, b)]; P(f"  {n:28s} {a[0][i]:+.3f} / {b[0][i]:+.3f} +- {math.sqrt(a[1][i, i]):.3f}     {a[8][i]:+.3f} / {b[8][i]:+.3f} +- {e[0]:.3f}     {a[8][i] / e[0]:+.2f} / {b[8][i] / e[1]:+.2f}")
W = {}
for c in CELLS: x, n, p = M[c][5:8]; W[c] = word(p); lam, lo, hi, I = share(M[c][8], M[c][9]); RES["|".join(map(str, c))] = dict(chi2=x, n=n, p=p, word=W[c], share=lam, lo=lo, hi=hi); P(f"{c[0]:9s} h {c[1]}: chi-square {x:.2f} for {n}, p {p:.3f}: {W[c]};  the one constant share asked for: {lam:.2f} x the rule's (range {lo:.2f} to {hi:.2f})")
MAIN = worst(W.values()); P("what each sample adds (chi-square lost when it is left out), h 0.686: " + ", ".join(f"{n} {b[5] - evaluate(*b[:2], b[4], np.setdiff1d(np.arange(N), i))[0]:.1f}" for n, i in (("KiDS (7 rows)", K_), ("HSC (2)", H_), ("eFEDS (2)", E_), ("XXL", [XX]), ("LoCuSS", [12]), ("CCCP", [13]), ("CLASH", [14]), ("SPT", [15]), ("X-COP", [16]))))
# ---------------- power, mocks, mutation
pw = {c: share(M[c][8], M[c][9])[3] for c in CELLS}; up, dn = min(dl(1.25) ** 2 * I for I in pw.values()), min(dl(.75) ** 2 * I for I in pw.values()); nc = max(evaluate(M[c][0] - dl(0), M[c][1], M[c][4])[2] for c in CELLS); LOW = not (up >= 9 and dn >= 9 and nc < 1e-6); P(f"\npower: expected chi-square rise for a share 25 % too high {up:.1f}, 25 % too low {dn:.1f} (line 9); no cold share at all: p {nc:.0e} (line 1e-6): {'[LOW POWER]' if LOW else 'power gate met'}")
rng = np.random.default_rng(20261221); C = a[9]; Lc = np.linalg.cholesky(C); g = rng.standard_normal((20000, N)); fp = float(np.mean(chi2.sf(np.einsum("ij,ij->i", g, g), N) < .05)); Z = np.einsum("ij,kj->ki", Lc, g); Ci = np.linalg.inv(C); fp = float(np.mean(chi2.sf(np.einsum("ki,ij,kj->k", Z, Ci, Z), N) < .05)); P(f"KP mock data from C: p < 0.05 in {100 * fp:.2f} % (5.0 +- 0.7): {'PASS' if abs(fp - .05) <= .007 else 'FAIL'}")
mu = {c: evaluate(M[c][0] - .10 * on(PT), M[c][1], M[c][4])[2] for c in CELLS}; P(f"MUTATE pointed rows moved by -0.10 dex: p {max(mu.values()):.1e} at most: {'BITES' if all(word(v) == 'INCONSISTENT' for v in mu.values()) else 'DOES NOT BITE'}")
# ---------------- frozen sweeps (form B)
SW = {}
def sweep(lab, frozen=True, ms=("M1",), keep=None, **kw):
    o = []
    for m in ms:
        for f, h in CELLS: r, S, q, st = rows(f, h, m) if m != "M1" else M[f, h][:4]; o.append(evaluate(r, S, terms(q, st, **kw), keep)[:3])
    w = min(o, key=lambda z: z[2]); SW[lab] = dict(chi2=w[0], n=w[1], p=w[2], p_best=max(z[2] for z in o), word=word(w[2]), frozen=frozen); P(f"  {lab:52s} {w[0]:6.2f} for {w[1]}, p {w[2]:.4f}  {word(w[2])}{'' if frozen else '   (printed only)'}")
P("\nsweeps, form B (worst of the four cells): chi-square, p, word")
sweep("KiDS right (HSC lowered 0.0835 +- 0.029)", cen=(0, -.0835), tau=(.010, .029)); sweep("HSC right (KiDS raised 0.0835 +- 0.029)", cen=(.0835, 0), tau=(.029, .010)); sweep("shear scales 0.030 each", tau=(.03, .03)); sweep("record's gas beyond R500", ms=("base",)); sweep("all input errors halved", half=.5, shalf=.5); sweep("stars 0.20 dex", sx=.20); sweep("eRASS1 gas centre 0", ge=(-.005, .032), de=(.053, .033)); sweep("X-COP error 0.020", xc=.020); sweep("gas response 1.0", eta=1.0); sweep("gas response 1.3", eta=1.3)
SETS = (("KiDS", K_), ("HSC", H_), ("eFEDS", E_), ("XXL", [XX]), ("LoCuSS", [12]), ("CCCP", [13]), ("CLASH", [14]), ("SPT", [15]), ("X-COP", [16]))
for lab, i in SETS: sweep(f"without {lab}", keep=np.setdiff1d(np.arange(N), i))
sweep("no input errors at all", False, half=0., shalf=0.); sweep("no input errors but both shear scales 0.059", False, half=0.); sweep("GLC3's P24 gas beyond R500", False, ms=("P24",))
frag = sorted(k for k, v in SW.items() if v["frozen"] and v["word"] != MAIN); P(f"\nWORD, form B: {MAIN}{' [FRAGILE: ' + '; '.join(frag) + ']' if frag else ''}{' [LOW POWER]' if LOW else ''}"); RES.update(word=MAIN, fragile=frag, low_power=LOW, sweeps=SW, mutate_p=max(mu.values()), kp=fp, power=[up, dn, nc])
P("\neach error term removed in turn (size and centre to zero), form B, worst cell, p: " + "; ".join(f"{lab} {min(evaluate(*M[c][:2], [(n, v, 0. if n in names else cc, 0. if n in names else z) for n, v, cc, z in M[c][4]])[2] for c in CELLS):.3f}" for lab, names in (("KiDS shear scale", ["KiDS shear scale"]), ("HSC shear scale", ["HSC shear scale"]), ("pointed lensing scales", [f"{n} lensing scale" for n in ("LoCuSS", "CCCP", "CLASH", "SPT")]), ("X-COP hydrostatic", ["X-COP hydrostatic"]), ("pointed gas scale", ["pointed gas scale"]), ("eRASS1 gas scale (kept at the catalogue's)", ["eRASS1 gas scale"]), ("eFEDS gas scale", ["eFEDS gas scale"]), ("stars", ["stars"]), ("gas beyond R500", ["gas beyond R500"]))))
P("second route: every shared offset fitted with its error as a prior; the chi-square must come out the same, and the pulls show what the agreement leans on")
for c in CELLS[:2]:
    r, S, q, st, T = M[c][:5]; V = np.array([v * z for _, v, _, z in T]).T; rt = M[c][8]; Si = np.linalg.inv(S); A = V.T @ Si @ V + np.eye(len(T)); y = np.linalg.solve(A, V.T @ Si @ rt); d = rt - V @ y; x2 = float(d @ Si @ d + y @ y); P(f"  h {c[1]}: {x2:.4f} against {M[c][5]:.4f}: {'SAME' if abs(x2 - M[c][5]) < 1e-6 else 'DIFFERENT'}; offsets cost {float(y @ y):.1f}, rows cost {float(d @ Si @ d):.1f}; pulls (in their own sigma): " + ", ".join(f"{n} {v:+.2f}" for (n, *_), v in zip(T, y) if abs(v) >= .15)); RES[f"pulls|{c[1]}"] = {n: float(v) for (n, *_), v in zip(T, y)}
P("after the fact, one direct contrast (survey-lensed rows KiDS, HSC, eFEDS, XXL against the pointed ones), dex: " + "; ".join("h {} {:+.3f} +- {:.3f} ({:+.1f} sigma)".format(c[1], *(lambda z: (z[0], z[1], z[0] / z[1]))((lambda rt, C: (lambda B, Ci: (lambda cov: ((cov @ B.T @ Ci @ rt)[1], math.sqrt(cov[1, 1])))(np.linalg.inv(B.T @ Ci @ B)))(np.array([np.ones(N), on(np.r_[ER, XX])]).T, np.linalg.inv(C)))(M[c][8], M[c][9]))) for c in CELLS[:2]))
P("  sign: a pull of -1 on a gas term means the true gas is one sigma ABOVE the measured centre; +1 on a shear scale means that survey's shear is one sigma too high")
for c in CELLS[:2]: y = RES[f"pulls|{c[1]}"]["eRASS1 gas scale"]; P(f"  h {c[1]}: gas asked of eRASS1: 10^{-.017 - y * .032:+.3f} x the catalogue's, against the measured 10^-0.017 +- 0.032 (GDC1) and the A4 factors +0.094 to +0.148")
P("after the fact, what would decide: p (worst cell) if the eRASS1 gas scale were known to 0.010 dex and centred at " + ", ".join(f"{g:+.3f}: {min(evaluate(*M[c][:2], terms(M[c][2], M[c][3], ge=(g - .005, .010), de=(.053 + .0, .033)))[2] for c in CELLS):.4f}" for g in (-.017, 0., .03, .057, .09, .12)))
KL = {}
for c in CELLS: r, S, q, st, T = M[c][:5]; r, S = r.copy(), S.copy(); A = 1 + LN * r[:7]; S[range(7), range(7)] = (np.sqrt(np.diag(S)[:7]) / A) ** 2; r[:7] = np.log10(A); KL[c] = evaluate(r, S, T)[2]
P(f"KiDS rows entered as logarithms instead: p {min(KL.values()):.3f} (worst cell)")
# ---------------- does the share rise toward light clusters? (one extra parameter, the pattern gas loss would give)
x0 = np.array([13.34] + [13.75 + LG[k] - LG["G-OUT-M3"] for k in KK[1:]] + [13.68, 13.68, 13.30, 12.62, 13.27, 14.23, 14.23, 14.41, 14.02, 14.21]) - 14.2
def pattern(rt, C, v): w = np.linalg.solve(C, v); s = 1 / math.sqrt(v @ w); m = float(w @ rt) * s ** 2; return m, s, (m / s) ** 2
P("\nextra parameter: share x (M_b / 10^14.2)^-b, equal to the rule's at the pointed clusters")
for c in CELLS: be, sg, dx = pattern(M[c][8], M[c][9], -.84 * x0); RES["slope|" + "|".join(map(str, c))] = [be, sg, dx]; P(f"  {c[0]:9s} h {c[1]}: b = {be:+.3f} +- {sg:.3f} ({be / sg:+.1f} sigma); chi-square falls by {dx:.1f}")
# ---------------- standard cosmology, same rules
P("\nStandard cosmology, same baryons, same error terms plus 0.024 dex for the depletion factor; halo M500 = M_b(<R500) / (0.90 x 0.157). Two distance frames and, printed only, baryons counted inside the halo's own R500")
def rival(h, frame, kind="base"):
    a, k, e, p = (RV[n, h, frame] for n in ("hsc", "kids", "efeds", "pointed")); hk = f"h0{int(round(h * 1000))}"; r, s, g, st = (np.zeros(N) for _ in range(4))
    for i, n in enumerate(KK): A = k["base"][n]; r[i], s[i], g[i], st[i] = (k[kind][n] - 1) / LN, k[kind][n] * LC["canonical"][hk][n]["s"] / LC["canonical"][hk][n]["meas"] / LN, math.log10(k["gas+0.05"][n] / A) / .05, math.log10(k["stars+0.10"][n] / A) / .10
    for i, n in ((7, "out"), (8, "anc")): r[i], s[i], g[i], st[i] = a[kind][n][0], a[kind][n][1], (a["gas+0.05"][n][0] - a["base"][n][0]) / .05, (a["stars+0.10"][n][0] - a["base"][n][0]) / .10
    for i, n in ((9, "2e+14"), (10, "5e+13")): r[i], s[i], g[i], st[i] = e["base"][n][0], e["base"][n][1], (e["gas+0.05"][n][0] - e["base"][n][0]) / .05, (e["stars+0.10"][n][0] - e["base"][n][0]) / .10
    for i, n in enumerate(("XXL", "LoCuSS", "CCCP", "CLASH", "SPT", "X-COP"), 11): L, sL, f = p[n]; r[i], s[i], g[i], st[i] = L, sL, -1 / (1 + f), -f / (1 + f)
    S = np.diag(s ** 2); S[9, 10] = S[10, 9] = e["cov"]; return r, S, terms(np.zeros(N), st, resp=g, dep=g + st), g + st
RL = {}
for frame, lab in (("rec", "this framework's distances (as the stored rows)"), ("own", "standard cosmology's own distances")):
    for kind, kl in (("base", ""), ("own", ", own-R500 baryons [printed only; HSC and KiDS rows only]")):
        for h in (.672, .686): r, S, T, u = rival(h, frame, kind); x, n, p, rt, C = evaluate(r, S, T); be, sg, dx = pattern(rt, C, u * x0); RL[frame, kind, h] = (r, S, T, rt, C, x, p); RES[f"lcdm|{frame}|{kind}|{h}"] = dict(chi2=x, p=p, word=word(p), slope=[be, sg]); P(f"  {lab}{kl}, h {h}: chi-square {x:.2f} for {n}, p {p:.3f}: {word(p)}; mass trend b = {be:+.3f} +- {sg:.3f} ({be / sg:+.1f} sigma)")
P("\nrow                               data over standard cosmology, dex: framework's distances / own distances      score      (h 0.672)"); a_, b_ = RL["rec", "base", .672], RL["own", "base", .672]
for i, n in enumerate(NAME): P(f"  {n:28s} {a_[0][i]:+.3f} / {b_[0][i]:+.3f} +- {math.sqrt(a_[1][i, i]):.3f}     {a_[3][i] / math.sqrt(a_[4][i, i]):+.2f} / {b_[3][i] / math.sqrt(b_[4][i, i]):+.2f}")
for frame in ("rec", "own"):
    for h in (.672, .686): r, S, T, rt, C, x, p = RL[frame, "base", h]; V = np.array([v * z for _, v, _, z in T]).T; Si = np.linalg.inv(S); y = np.linalg.solve(V.T @ Si @ V + np.eye(len(T)), V.T @ Si @ rt); P(f"  pulls, {frame} distances, h {h}: offsets cost {float(y @ y):.1f} of {x:.1f}: " + ", ".join(f"{n} {v:+.2f}" for (n, *_), v in zip(T, y) if abs(v) >= .4))
P("\nsame sweeps, standard cosmology (own distances, frozen halo rule, worst h): p"); L2 = {}
for lab, kw, i in [("KiDS right", dict(cen=(0, -.0835), tau=(.010, .029)), None), ("HSC right", dict(cen=(.0835, 0), tau=(.029, .010)), None), ("shear scales 0.030", dict(tau=(.03, .03)), None), ("all input errors halved", dict(half=.5, shalf=.5), None), ("no input errors at all", dict(half=0., shalf=0.), None)] + [(f"without {n}", {}, k) for n, k in SETS]:
    o = []
    for h in (.672, .686): r, S, T, u = rival(h, "own"); g = T[7][1]; st = T[10][1]; o.append(evaluate(r, S, terms(np.zeros(N), st, resp=g, dep=u, **kw), None if i is None else np.setdiff1d(np.arange(N), i))[:3])
    w = min(o, key=lambda z: z[2]); L2[lab] = w[2]
P("  " + "; ".join(f"{k} {v:.3f}" for k, v in L2.items())); RES["lcdm_sweeps"] = L2
json.dump(RES, open(os.path.join(HERE, "jcf1.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "jcf1.out"), "w").write("\n".join(OUT) + "\n")
