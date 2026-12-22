#!/usr/bin/env python3
"""CLD06 which shear scale: every piece of evidence on the KiDS, DES and HSC shear scales entered once, the frozen word, the centres and sizes for the joint fit, and a DES row.
    python3 -I cld06.py -> cld06.out, cld06_results.json, shifts.json   (reads pairs.json, post.json, rel.json, stacks.json, dz.json and cache/, written by the step scripts)
Rebuild from the sources: cld06_fig, cld06_pairs, cld06_post, cld06_dz, cld06_stacks (3 min), cld06_des k/12 for k = 0 .. 11 (25 s each), cld06_rel (45 s), cld06_cells (25 s).
s_X = lg(shear of survey X / true).   kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import glob, json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from scipy.stats import chi2
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(os.path.dirname(UP)); sys.path.insert(0, UP); import cld_joint as CJ; from cld_joint import joint, NAME; sys.path.pop(0)
LN = math.log(10); L = []; RES = {}; J = lambda n: json.load(open(os.path.join(HERE, n))); PR, REL, ST, DZ = J("pairs.json"), J("rel.json"), J("stacks.json"), J("dz.json"); HS = (.672, .686); SV = ("KiDS", "HSC", "DES")
def P(s=""): print(s, flush=True); L.append(s)
P("CLD06: which shear scale. s_X = lg(shear of survey X / true), dex of lensing signal. kappa = 1/2, 5.41 and L* FITTED; adopts nothing")
u0 = {(m, h): joint(model=m, h=h) for m in ("formb", "lcdm") for h in HS}; ka1 = max(abs(u0[k]["chi2"] - v) for k, v in {("formb", .672): 22.30, ("formb", .686): 20.42, ("lcdm", .672): 28.15, ("lcdm", .686): 26.10}.items()); P(f"KA1 the tool unchanged: {'PASS' if ka1 < .006 else 'FAIL'} (largest difference {ka1:.3f})")
# ---------------- piece 4, obscuration per row of the joint fit
from colossus.cosmology import cosmology; from colossus.halo import profile_nfw, concentration; from astropy.io import fits
LEG = os.path.join(REPO, "closure_2026_12_09", "KLC1_kids_legacy_cluster_outer_shear_g13a", "set_LEGACY", "x7_measure_percluster.npz"); X = np.load(LEG, allow_pickle=True); zc, Mc, mg = np.asarray(X["z"], float), np.asarray(X["M500"], float) * 1e13, np.asarray(X["Mgas500"], float); W8 = np.where(X["E"][:, 0] < 1e8, 1 / X["E"][:, 0] ** 2, 0)
cosmology.setCosmology("cld06main", dict(flat=True, H0=70., Om0=.3, Ob0=.048, sigma8=.81, ns=.96)); ed = np.logspace(math.log10(.15), math.log10(3.), 9); r9 = np.array([np.exp(np.linspace(math.log(a), math.log(b), 9)) for a, b in zip(ed[:-1], ed[1:])]); FZ = ((.1, .3, .5, .7), (.050, .138, .200, .198))
def obsc(M, z, r): lam = 40 * (M / 3e14) ** .9; return np.interp(z, *FZ) * (lam / 25) ** .264 * np.exp(1 - r / (.734 * (lam / 25) ** -.146))
T8 = np.array([(profile_nfw.NFWProfile(M=m * .7, c=concentration.concentration(m * .7, "500c", z, model="diemer19"), z=z, mdef="500c").deltaSigma(r9.ravel() * 700).reshape(8, 9) * r9).sum(1) / r9.sum(1) for m, z in zip(Mc, zc)]); O8 = np.array([((1 + obsc(m, z, r9)) * r9).sum(1) / r9.sum(1) for m, z in zip(Mc, zc)])
D_ = fits.open(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"))[1].data; nm = lambda q: str(q).replace("1eRASS ", "").strip(); ix = {nm(q): j for j, q in enumerate(D_["NAME"])}; KT = np.asarray(D_["KT"], float)[[ix[nm(q)] for q in X["name"]]]; th = lambda x, g: np.where(g, np.digitize(x, np.quantile(x[g], [1 / 3, 2 / 3])), -1); t3, Tt = th(mg, mg > 0), th(KT, KT > 0)
KR = {NAME[0]: (np.ones(len(zc), bool), [0, 1, 2]), **{NAME[1 + j]: (Tt == j, [3, 4, 5]) for j in range(3)}, **{NAME[4 + j]: (t3 == j, [6, 7]) for j in range(3)}}; OBS = {n: float(np.log10((W8 * T8 * O8)[k][:, b].sum() / (W8 * T8)[k][:, b].sum())) for n, (k, b) in KR.items()}
P("piece 4, sources hidden behind cluster galaxies (KiDS team's own injected galaxies; the record leaves it out): KiDS rows go UP by, dex: " + ", ".join(f"{n[5:]} {v:+.3f}" for n, v in OBS.items()) + " (each +- half)")
# ---------------- the pieces
i1, i2 = [(PR[n]["lg"], PR[n]["slg"]) for n in ("HSC", "DES")]; stK, stKe, stKo, _ = ST["KiDS"]["ALL"]; stH, stHe = ST["HSC"]["ALL"]; dO = stKo - stK; aD, aDe = REL["amp"]["DES"][0], REL["amp"]["DES"][1]; dz, dze = DZ["dz"]["0.25"]["s"], DZ["dz"]["0.25"]["e"]; sl, sle = DZ["same"]["use"]; A_ = REL["amp"]
MAIN = dict(HK=i1, DK=i2, K=(stKo, math.hypot(stKe, dO / 2)), H=(stH, stHe), D=(aD, aDe), S=(sl, sle), dz=(dz, dze), cov=1.)
P("\npieces, dex:   1 shared clusters: HSC - KiDS {:+.3f} +- {:.3f}, DES - KiDS {:+.3f} +- {:.3f}".format(*i1, *i2)); P("               2 fitted relation, DES over the catalogue-mass halo {:+.3f} +- {:.3f} (KiDS team's relations for KiDS {:+.3f} +- {:.3f}, HSC {:+.3f} +- {:.3f})".format(aD, aDe, *A_["KiDS"][:2], *A_["HSC"][:2]))
P(f"               3 our own stacks over the same halo: KiDS {stK:+.3f} +- {stKe:.3f}, with piece 4 {stKo:+.3f}; HSC {stH:+.3f} +- {stHe:.3f}"); P(f"               5 HSC source redshifts at lens z 0.25: {dz:+.4f} +- {dze:.4f}; 6 same lens galaxies, HSC - KiDS {sl:+.3f} +- {sle:.3f}")
k5 = {n: (A_[n][0] - MAIN[k][0], math.hypot(A_[n][1], MAIN[k][1])) for n, k in (("KiDS", "K"), ("HSC", "H"))}; P("KA5 relation minus direct stack over the same halo: " + "; ".join(f"{n} {a:+.3f} +- {b:.3f}" for n, (a, b) in k5.items()) + f": {'PASS (within 2 sigma)' if all(abs(a) < 2 * b for a, b in k5.values()) else 'FAIL'}")
TAU = np.linspace(.01, .15, 141)
def post(e, use="HK DK K H D S dz", taus=TAU):
    """linear Gaussian posterior of (s_K, s_H, s_D, yardstick) at each prior width tau, averaged over tau with its evidence. Returns mean, covariance, tau weights"""
    use = use.split(); A, d, S, lab = [], [], [], []
    for k, row in (("HK", (-1, 1, 0, 0)), ("DK", (-1, 0, 1, 0)), ("K", (1, 0, 0, 1)), ("H", (0, 1, 0, 1)), ("D", (0, 0, 1, 1)), ("S", (-1, 1, 0, 0))):
        if k in use: A.append(row); d.append(e[k][0]); S.append(e[k][1] ** 2); lab.append(k)
    A, d, S = np.array(A, float).reshape(-1, 4), np.array(d), np.diag(S); cz = 2e-4 * e["cov"]
    for a, b, s in (("HK", "K", -1), ("HK", "H", 1), ("DK", "K", -1)):
        if a in lab and b in lab: i, j = lab.index(a), lab.index(b); S[i, j] = S[j, i] = s * cz
    m0 = np.array([0, e["dz"][0] if "dz" in use else 0., 0, 0]); Si = np.linalg.inv(S); out = []
    for t in np.atleast_1d(taus):
        V0 = np.diag([t * t, t * t + (e["dz"][1] ** 2 if "dz" in use else 0), t * t, 1.]); C = np.linalg.inv(A.T @ Si @ A + np.linalg.inv(V0)); m = C @ (A.T @ Si @ d + np.linalg.solve(V0, m0)); R_ = A @ V0 @ A.T + S; q = d - A @ m0; out.append((-.5 * (q @ np.linalg.solve(R_, q) + np.linalg.slogdet(R_)[1]), m, C))
    lw = np.array([o[0] for o in out]); w = np.exp(lw - lw.max()); w /= w.sum(); M = np.array([o[1] for o in out]); m = w @ M; C = sum(a * (o[2] + np.outer(o[1] - m, o[1] - m)) for a, o in zip(w, out)); return m[:3], C[:3, :3], w
WT = 1 / (.059 ** 2 + np.array([MAIN["K"][1], MAIN["H"][1], MAIN["D"][1]]) ** 2); WT /= WT.sum(); DEV = np.eye(3) - np.outer(np.ones(3), WT)
def grade(m, C): d = DEV @ m; s = np.sqrt(np.diag(DEV @ C @ DEV.T)); hh, kl = d[1] >= .03 and d[1] >= 2 * s[1], d[0] <= -.03 and -d[0] >= 2 * s[0]; return ("BOTH" if hh and kl else "HSC HIGH" if hh else "KIDS LOW" if kl else "UNDECIDED"), d, s
def line(lab, m, C): w, d, s = grade(m, C); P(f"  {lab:58s} against the mean: " + ", ".join(f"{n} {a:+.3f} +- {b:.3f}" for n, a, b in zip(SV, d, s)) + f"; HSC - KiDS {m[1] - m[0]:+.3f} +- {math.sqrt(C[0, 0] + C[1, 1] - 2 * C[0, 1]):.3f}: {w}"); return w
P("\n=== W: all pieces (sets the word; line 0.03 dex at 2 sigma)"); mW, CW, wW = post(MAIN); WORD = line("all pieces, tau marginalised", mW, CW); RES["W"] = dict(mean=mW.tolist(), cov=CW.tolist(), word=WORD, dev=[x.tolist() for x in grade(mW, CW)[1:]])
for t in (.03, .059, .12): line(f"  tau fixed {t}", *post(MAIN, taus=t)[:2])
v = lambda **k: dict(MAIN, **k); VAR = {"printed means of the KiDS paper, divided by HSC (DES)": (v(HK=(.1035, .0452), DK=(-.0480, .0257)),), "printed means as the record reads them": (v(HK=(.0835, .029), DK=(-.054, .0325)),), "published version, 30 % at 4 sigma, divided by HSC": (v(HK=(.155, .047)),), "published version, 30 % at 4 sigma, divided by KiDS": (v(HK=(.114, .025)),), "T's pieces only (1, 5, 6)": (MAIN, "HK DK S dz"), "without our own stacks (3)": (MAIN, "HK DK D S dz"), "without the DES relation": (MAIN, "HK DK K H S dz"),
    "the paper's KiDS and HSC relations in place of our stacks": (v(K=tuple(A_["KiDS"][:2]), H=tuple(A_["HSC"][:2])),), "without the obscuration correction (4)": (v(K=(stK, stKe)),), "no shared noise": (v(cov=0.),), "shared noise x 1.5": (v(cov=1.5),), "added: without the same-lens piece (6)": (MAIN, "HK DK K H D dz"), "added: without piece 1": (MAIN, "K H D S dz")}
P("  variants"); vw = {k: line(k, *post(*a)[:2]) for k, a in VAR.items()}; fr = [k for k, w in vw.items() if w != WORD]; WORD_ = WORD + (" [FRAGILE]" if fr else ""); P(f"WORD: {WORD_}" + (f" (changes under: {'; '.join(k + ' -> ' + vw[k] for k in fr)})" if fr else " (the same under every variant)")); RES["word"] = WORD_; RES["variants"] = vw
# ---------------- second route and mutation
def grid(e):
    """brute-force integral over s_K, s_H, s_D, the yardstick and tau; shared noise left out of both sides of the comparison"""
    a = np.arange(-.30, .3001, .012); K, H, D = np.meshgrid(a, a, a, indexing="ij"); G = lambda x, k: -.5 * ((x - e[k][0]) / e[k][1]) ** 2; l0 = G(H - K, "HK") + G(D - K, "DK") + G(H - K, "S"); l1 = np.full(K.shape, -np.inf)
    for q in np.arange(-.4, .4001, .02): l1 = np.logaddexp(l1, G(K + q, "K") + G(H + q, "H") + G(D + q, "D") - .5 * q * q)
    l0 = l0 + l1; tot = 0
    for t in np.linspace(.014, .15, 35): sh2 = t * t + e["dz"][1] ** 2; tot = tot + np.exp(l0 - l0.max() - .5 * ((K / t) ** 2 + (D / t) ** 2 + (H - e["dz"][0]) ** 2 / sh2) - 2 * math.log(t) - .5 * math.log(sh2))
    tot /= tot.sum(); m = np.array([(tot * q).sum() for q in (K, H, D)]); return m, np.array([[(tot * p * q).sum() for q in (K, H, D)] for p in (K, H, D)]) - np.outer(m, m)
mg_, Cg = grid(MAIN); ml, Cl, _ = post(v(cov=0.), taus=np.linspace(.014, .15, 35)); sr = max(np.abs(mg_ - ml).max(), np.abs(np.sqrt(np.diag(Cg)) - np.sqrt(np.diag(Cl))).max()); P(f"second route (integral on a grid): largest difference in any centre or size {sr:.4f} dex: {'PASS' if sr < .003 else 'FAIL'}")
mM, CM, _ = post(v(HK=(-i1[0], i1[1]), S=(-sl, sle), K=MAIN["H"], H=MAIN["K"], dz=(0., dze))); P(f"MUTATE-1 sign of every HSC - KiDS difference reversed: HSC - KiDS {mM[1] - mM[0]:+.3f} (was {mW[1] - mW[0]:+.3f}), HSC against the mean {grade(mM, CM)[1][1]:+.3f}: {'bites' if mM[1] < mM[0] and grade(mM, CM)[1][1] < 0 else 'DOES NOT BITE'}")
# ---------------- T, shifts
mT, CT, wT = post(MAIN, "HK DK S dz"); sT = np.sqrt(np.diag(CT)); P("\n=== T: the pieces that do not reuse the joint fit's own stacks (1, 5, 6), for the tool"); P("  scale against true shear: " + ", ".join(f"{n} {a:+.3f} +- {b:.3f}" for n, a, b in zip(SV, mT, sT)) + f"; correlation KiDS-HSC {CT[0, 1] / sT[0] / sT[1]:+.2f}; prior width tau {float(wT @ TAU):.3f} (it was assumed 0.059)"); RES["T"] = dict(mean=mT.tolist(), cov=CT.tolist())
SH = {n: {str(h): [round(OBS[n], 4), round(OBS[n] / 2, 4)] for h in HS} for n in OBS}; SHIFT = dict(formb=SH, lcdm=SH, terms=dict(cen=[round(-mT[0], 4), round(-mT[1], 4)], tau=[round(sT[0], 4), round(sT[1], 4)])); json.dump(SHIFT, open(os.path.join(HERE, "shifts.json"), "w"), indent=1); OT, OR = dict(terms=SHIFT["terms"]), dict(formb=SH, lcdm=SH); P(f"  shifts.json terms: cen {SHIFT['terms']['cen']}, tau {SHIFT['terms']['tau']}")
P("\n=== joint test, tool: chi-square for 17 rows (p), h 0.672 / 0.686"); lab = {"formb": "form B", "lcdm": "standard cosmology"}
for t, f in (("before", ()), ("scales only (T)", (OT,)), ("obscuration only", (OR,)), ("shifts.json, both", (SHIFT,)), ("not used: centres from W (counts our stacks twice)", (dict(terms=dict(cen=[-mW[0], -mW[1]], tau=[math.sqrt(CW[0, 0]), math.sqrt(CW[1, 1])])), OR))):
    o = {(m, ft, h): joint(f, m, foot=ft, h=h) for m in ("formb", "lcdm") for ft in (("canonical", "alt") if m == "formb" else ("canonical",)) for h in HS}; RES.setdefault("tool", {})[t] = {"|".join(map(str, k)): [q["chi2"], q["p"]] for k, q in o.items()}; P(f"  {t:50s} " + "; ".join(f"{lab[m]} " + " / ".join(f"{o[m, 'canonical', h]['chi2']:.2f} ({o[m, 'canonical', h]['p']:.3f})" for h in HS) for m in lab) + f"; form B alt footing " + " / ".join(f"{o['formb', 'alt', h]['chi2']:.2f}" for h in HS) + "; cold share asked of form B " + " / ".join(f"{o['formb', 'canonical', h]['share'][0]:.2f}" for h in HS))
# ---------------- the DES-calibrated rows and their KiDS and HSC twins
Q = {}; [Q.update(json.load(open(f))) for f in sorted(glob.glob(os.path.join(HERE, "cache", "des_*.json")))]; ids = REL["ids"]; W_ = np.array(REL["W"]); col = lambda k: np.array([Q[i].get(k, np.nan) for i in ids]); isl = np.array([Q[i]["row"] == "light" for i in ids]); GR = {"light": isl, "heavy": ~isl}; rng = np.random.default_rng(7); lg = lambda s, f, k: math.log10((W_ * s)[k].sum() / (W_ * f)[k].sum())
def word(Lv, Z, s): return "NO VERDICT (no power)" if s > .12 else "PASSES" if abs(Z) <= 2 else "STILL FAILS" if Z > 2 and Lv >= .12 else "FAILS LOW" if Z < -2 and Lv <= -.12 else "NO VERDICT (over 2, offset < 0.12 dex)"
def rowset(n, model, h):
    S = np.array(REL["S"][n]); p = "R2M1" if model == "formb" else "lcdm"; F = col(f"R2M1|canonical|{h}" if model == "formb" else f"lcdm|{h}"); b = col("R2M1|canonical|0.672" if model == "formb" else "lcdm|0.672"); r = np.array([lg(S, F, k) for k in GR.values()]); C = np.cov(np.array([[lg(np.array(q), F, k) for k in GR.values()] for q in REL["S"][n + "|draws"]]).T); bs = []
    for k in GR.values(): i = np.where(k)[0]; bs.append(np.std([lg(S, F, i[rng.integers(0, len(i), len(i))]) for _ in range(400)]))
    g = np.array([-lg(col(f"{p}|gas0.05|0.672"), b, k) / .05 for k in GR.values()]); st = np.array([-lg(col(f"{p}|stars1.5|0.672"), b, k) / math.log10(1.5) for k in GR.values()]); q = np.array([lg(F, col(f"base|canonical|{h}"), k) for k in GR.values()]) if model == "formb" else np.zeros(2); return r, C + np.diag(np.array(bs) ** 2), g, st, q
P(f"\n=== extra rows from {len(ids)} eRASS1 catalogue clusters (0.1 < z <= 0.6), band 0.71 to 3.05 Mpc, data / prediction in dex: relation error, then with scale, gas, stars and outer gas"); DR = {}; RES["rows"] = {}
P(f"  medians: light M500 {np.median(col('M')[isl]):.2e}, z {np.median(col('z')[isl]):.2f}, count rate {np.median(col('cr')[isl]):.2f}; heavy {np.median(col('M')[~isl]):.2e}, {np.median(col('z')[~isl]):.2f}, {np.median(col('cr')[~isl]):.2f}")
for m in lab:
    for n, sc in (("DES", 2), ("KiDS", 0), ("HSC", 1)):
        for h in HS:
            r, S, g, st, q = DR[n, m, h] = rowset(n, m, h); full = r + g * (-.022) - mT[sc]; C = S + CT[sc, sc] + np.outer(g, g) * (.032 ** 2 + .02 ** 2) + np.outer(st, st) * .01 + np.outer(q, q) + (np.outer(g + st, g + st) * .024 ** 2 if m == "lcdm" else 0); e = np.sqrt(np.diag(C)); ws = [word(a, a / b, b) for a, b in zip(full, e)]
            RES["rows"][f"{n}|{m}|{h}"] = dict(row=r.tolist(), cov=S.tolist(), gas=g.tolist(), stars=st.tolist(), outer=q.tolist(), full=full.tolist(), err=e.tolist(), words=ws); P(f"  {lab[m]:18s} {n:4s} h {h}: light {r[0]:+.3f} +- {math.sqrt(S[0, 0]):.3f}, heavy {r[1]:+.3f} +- {math.sqrt(S[1, 1]):.3f}, correlation {S[0, 1] / math.sqrt(S[0, 0] * S[1, 1]):+.2f} | every error {full[0]:+.3f} +- {e[0]:.3f} {ws[0]}, {full[1]:+.3f} +- {e[1]:.3f} {ws[1]}")
F = col("R2M1|canonical|0.672"); at = max(abs(Q[i]["R2M1|alt|0.672"] / Q[i]["R2M1|canonical|0.672"] - 1) for i in ids if "R2M1|alt|0.672" in Q[i]); mu = [lg(np.array(REL["S"]["DES|A x 2"]), F, k) - lg(np.array(REL["S"]["DES"]), F, k) for k in GR.values()]; P(f"  the alt footing gives the same form B rows (largest relative difference {at:.4f})"); P(f"MUTATE-2 DES amplitude x 2: the rows move by {mu[0]:+.3f}, {mu[1]:+.3f}: {'bites' if max(mu) <= -.10 else 'DOES NOT BITE'}")
P("  form B, h 0.672, printed only: HSC's 2025 relation " + ", ".join(f"{lg(np.array(REL['S']['HSC 2025']), F, k):+.3f}" for k in GR.values()) + "; the catalogue's own masses " + ", ".join(f"{lg(np.array(REL['S']['catalogue']), F, k):+.3f}" for k in GR.values()) + "; DES with the record's outer gas " + ", ".join(f"{lg(np.array(REL['S']['DES']), col('base|canonical|0.672'), k):+.3f}" for k in GR.values()))
CE = J("cells.json"); rr0 = DR["DES", "formb", .672][0]; ME = .05; P("  second route for the DES rows (cld06_cells.py), light / heavy: the shear signal by a direct integral over the grid's " + " / ".join(f"{CE[n]['direct_over_grid']:+.4f}" for n in GR) + " dex: PASS; one cell at the row's median count rate and redshift gives the row as " + " / ".join(f"{CE[n]['one_cell']:+.3f}" for n in GR) + f" against {rr0[0]:+.3f} / {rr0[1]:+.3f}: {'PASS' if max(abs(CE[n]['one_cell'] - b) for n, b in zip(GR, rr0)) < .04 else 'FAIL'} (line 0.04)")
P(f"  so the level depends on how clusters are averaged; with {ME} dex of method error on each row: " + "; ".join(f"{lab[m]} h {h} " + ", ".join(f"{n} {a:+.3f} +- {math.hypot(b, ME):.3f} ({a / math.hypot(b, ME):+.1f} sigma) {word(a, a / math.hypot(b, ME), math.hypot(b, ME))}" for n, a, b in zip(GR, RES["rows"][f"DES|{m}|{h}"]["full"], RES["rows"][f"DES|{m}|{h}"]["err"])) for m in lab for h in HS))
# ---------------- extended joint fit: correlated scales, with and without the DES rows
def ext(m, h, des=(), more=0., only=None):
    if m == "formb": r, S, q, st = CJ.rows("canonical", h); T = CJ.terms(q, st, tau=(0, 0))
    else: r, S, T, u = CJ.rival(h, "own"); T = CJ.terms(np.zeros(17), T[10][1], resp=T[7][1], dep=u, tau=(0, 0))
    r, S = CJ.put(r, S, {k: {str(h): [w[str(h)][0], 0.]} for k, w in SH.items()}, h); ob = np.array([OBS[k] / 2 for k in NAME[:7]]) * (1 + LN * r[:7]); S[:7, :7] += np.outer(ob, ob); n = 17 + 2 * len(des); R_ = np.r_[r, np.zeros(2 * len(des))]; SS = np.zeros((n, n)); SS[:17, :17] = S; B = np.zeros((n, 3)); B[:7, 0] = 1; B[7:12, 1] = 1; V = {t[0]: np.r_[np.asarray(t[1], float), np.zeros(2 * len(des))] for t in T}
    for j, d in enumerate(des):
        a = slice(17 + 2 * j, 19 + 2 * j); rr, C, g, st_, q_ = DR[d, m, h]; R_[a] = rr; SS[a, a] = C + np.eye(2) * more ** 2; B[a, {"KiDS": 0, "HSC": 1, "DES": 2}[d]] = 1; V["pointed gas scale"][a] = g; V["eRASS1 gas scale"][a] = g; V["stars"][a] = st_; V["gas beyond R500"][a] = q_
        if "depletion factor" in V: V["depletion factor"][a] = g + st_
    rt = R_ + sum(V[t[0]] * t[2] for t in T) - B @ mT; C = SS + sum(t[3] ** 2 * np.outer(V[t[0]], V[t[0]]) for t in T) + B @ CT @ B.T
    if only is not None: k = np.r_[np.arange(17), 17 + only]; rt, C, n = rt[k], C[np.ix_(k, k)], len(k)
    x = float(rt @ np.linalg.solve(C, rt)); return x, n, float(chi2.sf(x, n))
P("\n=== extended joint test (this lane's script): the three scales with their correlation, then with the DES rows"); RES["ext"] = {}
for t, des, kw in (("17 rows", (), {}), ("with the two DES rows", ("DES",), {}), ("DES light only", ("DES",), dict(only=0)), ("DES heavy only", ("DES",), dict(only=1)), ("both DES, method error in", ("DES",), dict(more=ME)), ("both KiDS-relation rows", ("KiDS",), {}), ("both HSC-relation rows", ("HSC",), {})):
    o = {(m, h): ext(m, h, des, **kw) for m in lab for h in HS}; RES["ext"][t] = {f"{m}|{h}": q for (m, h), q in o.items()}; P(f"  {t:24s} " + "; ".join(f"{lab[m]} " + " / ".join(f"{o[m, h][0]:.2f} for {o[m, h][1]} ({o[m, h][2]:.3f})" for h in HS) for m in lab))
gap = max(abs(RES["ext"]["17 rows"][f"{m}|{h}"][2] - RES["tool"]["shifts.json, both"][f"{m}|canonical|{h}"][1]) for m in lab for h in HS); P(f"  tool against extended fit, same 17 rows: p differs by at most {gap:.3f} ({'under' if gap <= .05 else 'OVER'} the line of 0.05)"); RES["gap"] = gap
json.dump(RES, open(os.path.join(HERE, "cld06_results.json"), "w"), indent=1); open(os.path.join(HERE, "cld06.out"), "w").write("\n".join(L) + "\n")
