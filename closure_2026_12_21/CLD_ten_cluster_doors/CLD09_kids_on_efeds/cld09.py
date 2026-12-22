#!/usr/bin/env python3
"""CLD09 grade: KiDS-Legacy shear about the eFEDS clusters against the HSC-calibrated masses of the same clusters (Chiu et al. 2022), form B from their measured gas (Bahar et al. 2022) and standard cosmology from the same baryons.
Reads cld09_sums.npz (cld09_shear.py, cld09_templates.py) and cld09_checks.json (cld09_checks.py); choices in PLAN.md.   python3 -I cld09.py      about 20 s
kappa = 1/2, 5.41 and L* FITTED; footings never pooled, printed side by side; cold dark energy, never a particle; information only, adopts nothing."""
import sys, time; sys.path.insert(0, __file__.rsplit("/", 1)[0] if "/" in __file__ else "."); from cld09_lib import *; sys.path.pop(0)
from scipy.stats import chi2, norm
T0 = time.time(); Z = {k: (v.astype(float) if v.dtype.kind == "f" else v) for k, v in np.load(os.path.join(HERE, "cld09_sums.npz")).items()}; LOG = []; RES = {}; NB = 3000; LN = math.log(10)
def P(s=""): print(s, flush=True); LOG.append(s)
CD = {c["name"]: c for c in clusters()}; CL = [CD[str(n)] for n in Z["name"]]; g = lambda k: np.array([c[k] for c in CL]); z, lM, star, ext, lim, cov3 = g("z"), g("lM"), g("star"), g("ext"), g("lim"), Z["area"][:, 8]
BASE = ~star & (z >= .05) & (z <= .5) & (cov3 >= .5); LIGHT, HEAVY = BASE & (lM < 14), BASE & (lM >= 14); CAL = json.load(open(os.path.join(LSC, "lsc1_calib.json"))); fz = lambda cat, way: np.interp(z, CAL["zl"], CAL[cat][way])
SH = dict(all=.034, heavy=.034, light=.048); SK = .010; BAND = (4, 5, 6, 7); ALL6 = (0, 1, 2, 3, 4, 5); T = lambda k: Z[k]
def kids(src="L", sl=ALL6, rand="near", leak=True, way="bin", boost=True, own=False, use=None, comp="t", wden=False):
    """per cluster and radial bin: Delta Sigma (randoms and patch leakage off, calibrated, boosted), weight 1 / error^2, boost"""
    s6 = src == "L"; q = (lambda k: Z[f"{src}|{k}"][:, list(sl)].sum(1)) if s6 else (lambda k: Z[f"{src}|{k}"]); r6 = (lambda k: Z[f"{src}|{k}|r"][:, :, list(sl)].sum(2)) if s6 else (lambda k: Z[f"{src}|{k}|r"]); dn = "dcal" if own else "den"; m = (1 + M_BIAS) if own else 1.
    ar, arr = (Z["K|area"], Z["K|area_r"]) if src == "K" else (Z["area"], Z["area_r"])
    if rand == "wide": r6 = lambda k: Z["W|" + k + "|r"]; arr = Z["area_w"]
    D = lambda c, d, n: ds(c, d) * m; V = D(q(comp), q(dn), 0) - (D(q("lk"), q(dn), 0) if leak and comp == "t" else 0.)
    if rand: V = V - np.mean(D(r6(comp), r6(dn), 0) - (D(r6("lk"), r6(dn), 0) if leak and comp == "t" else 0.), 1)
    E = err(q("var"), q("den")); W = q("den") if wden else 1 / E ** 2; use = BASE if use is None else use; use = use[KI] if src == "K" else use
    with np.errstate(invalid="ignore", divide="ignore"): e = np.nan_to_num(r6("den") / arr[:, :, :8]) * (arr[:, :, :8] > .05); n = (arr[:, :, :8] > .05).sum(1); ex = np.where(n > 0, e.sum(1) / np.maximum(n, 1), 0) * ar[:, :8]
    B = (q("den") * (n > 0))[use].sum(0) / ex[use].sum(0); f = 1. if own else (fz("K1000", "bin")[KI] if src == "K" else fz("LEGACY", way) if way else np.ones(len(z)))
    return V * (np.asarray(f)[:, None] if not np.isscalar(f) else f) * (B if boost else 1.), W, B
_nm = [c["name"] for c in CL]; _kk = [i for i, n in enumerate(Z["K|name"]) if str(n) in _nm]; KI = np.array([_nm.index(str(Z["K|name"][i])) for i in _kk])
for _k in [k for k in Z if k.startswith("K|") or k.startswith("K6|")]: Z[_k] = Z[_k][_kk]      # KiDS-1000 on the clusters both catalogues cover
def amp(V, W, F, Tm, k, band=BAND, sums=False, seed=20261221, nb=NB):
    """amplitude of the data on the template Tm through the filter F; returns A, lg A, its bootstrap error in dex, the bootstrap draws"""
    b = list(band); a_, b_ = ((W * V)[k][:, b].sum(1), (W * Tm)[k][:, b].sum(1)) if sums else ((W * V * F)[k][:, b].sum(1), (W * Tm * F)[k][:, b].sum(1)); n = len(a_); w = np.random.default_rng(seed).multinomial(n, np.ones(n) / n, nb).astype(float); A = a_.sum() / b_.sum(); d = (w @ a_) / (w @ b_)
    return A, (math.log10(A) if A > 0 else float("nan")), float(np.std(d) / A / LN), d
def word(r, s): return "KIDS CONFIRMS HSC" if abs(r) <= .10 and (r + .21) / s >= 2 else "KIDS READS LOWER" if r <= -.10 and r / s <= -2 else "KIDS READS HIGHER" if r >= .10 and r / s >= 2 else "NO POWER"
F = T("H|base"); CK = json.load(open(os.path.join(HERE, "cld09_checks.json"))) if os.path.exists(os.path.join(HERE, "cld09_checks.json")) else {}
P(f"CLD09: {BASE.sum()} secure eFEDS clusters, z 0.05 to 0.5, centre covered by KiDS-Legacy and half of 3 Mpc covered; {LIGHT.sum()} below and {HEAVY.sum()} above 1e14 M_sun; {int((lim & BASE).sum())} with a gas limit only")
P("known answer (cld09_shear.py known):"); [P("  " + l.strip()) for l in open(os.path.join(HERE, "cld09_known.out"))]
V, W, B = kids(); Vx, _, _ = kids(comp="x"); P("boost factor per radial bin: " + " ".join(f"{b:.3f}" for b in B))
# ---------------- noise from shifted positions (field-wide points), then the headline
VW = ds(Z["W|t|r"] - Z["W|lk|r"], Z["W|den|r"]) * fz("LEGACY", "bin")[:, None, None] * B; nw = VW.shape[1]; wm = VW.sum(1); SETS = {}
for lab, k in (("all", BASE), ("light", LIGHT), ("heavy", HEAVY)): x = [((W * (VW[:, j] - (wm - VW[:, j]) / (nw - 1)) * F)[k][:, list(BAND)].sum()) / ((W * F * F)[k][:, list(BAND)].sum()) for j in range(nw)]; SETS[lab] = np.array(x)
R = {}
P("\n1. KiDS over HSC: amplitude of the KiDS shear on the HSC-calibrated prediction of the same clusters, 0.67 to 3 Mpc")
for lab, k in (("all", BASE), ("light", LIGHT), ("heavy", HEAVY)):
    A, r, sb, d = amp(V, W, F, F, k); s20 = np.std(SETS[lab][:20], ddof=1) / A / LN; st = s20 if s20 > 1.3 * sb else sb; s = math.sqrt(st ** 2 + SH[lab] ** 2 + SK ** 2); snr = A / np.std(d); wt = (W * F * F)[k][:, list(BAND)].sum(1); R[lab] = dict(A=A, r=r, boot=sb, sets=s20, stat=st, tot=s, word=word(r, s), n=int(k.sum()))
    P(f"  {lab:6s} {k.sum():3d} clusters, weighted lg M500 {np.average(lM[k], weights=wt):.2f}, z {np.average(z[k], weights=wt):.2f}: KiDS / HSC {A:.3f}, r = {r:+.3f} dex; bootstrap {sb:.3f}, shifted sets {s20:.3f} (all {nw}: {np.std(SETS[lab], ddof=1) / A / LN:.3f}); with HSC's {SH[lab]} and KiDS's {SK}: +- {s:.3f}; signal {snr:.1f} sigma; -0.21 excluded at {(r + .21) / s:.1f} sigma: {word(r, s)}")
HEAD = R["all"]["word"]; pr = lambda V_, W_, F_, k: ", ".join("%.2f+-%.2f" % ((lambda o: (o[0], np.std(o[3])))(amp(V_, W_, F_, F_, k, (b,)))) for b in range(8))
V1, W1, _ = kids(wden=True); P("  per radial bin 0.15 to 3 Mpc, KiDS / HSC (weights from the lensing efficiency: the inner bins hold few sources), all:   " + pr(V1, W1, F, BASE)); P("  light: " + pr(V1, W1, F, LIGHT)); P("  heavy: " + pr(V1, W1, F, HEAVY))
for lab, k in (("lg M < 13.9", BASE & (lM < 13.9)), ("13.9 to 14.25", BASE & (lM >= 13.9) & (lM < 14.25)), (">= 14.25", BASE & (lM >= 14.25)), ("z < 0.3", BASE & (z < .3)), ("z >= 0.3", BASE & (z >= .3)), ("z 0.5 to 0.8, own calibration", ~star & (z > .5) & (z <= .8) & (cov3 >= .5))): o = amp(*(kids(own=True, use=k)[:2] if "own" in lab else (V, W)), F, F, k); P(f"  {lab}: {k.sum()} clusters, KiDS / HSC {o[0]:.2f} +- {np.std(o[3]):.2f} (r {o[1]:+.3f} +- {o[2]:.3f})")
# ---------------- the other choices
P("\n2. The other choices (each with its own bootstrap; same total-error rule)"); SW = []
def sw(lab, V_, W_, F_, k=BASE, **kw): _, r, sb, _ = amp(V_, W_, F_, F_, k, **kw); sb = max(sb, R["all"]["stat"] if R["all"]["sets"] > 1.3 * R["all"]["boot"] and not kw.get("band") else sb); s = math.sqrt(sb ** 2 + .034 ** 2 + SK ** 2); SW.append((lab, r, s, word(r, s))); P(f"  {lab:52s} r {r:+.3f} +- {sb:.3f} (total {s:.3f})  {word(r, s)}")
sw("sum over sum (the record's estimator)", V, W, F, sums=True); sw("0.46 to 3 Mpc", V, W, F, band=(3, 4, 5, 6, 7)); sw("0.67 to 1.42 Mpc", V, W, F, band=(4, 5)); sw("1.42 to 3 Mpc", V, W, F, band=(6, 7))
for lab, kw in (("no boost", dict(boost=False)), ("no randoms", dict(rand=None)), ("field-wide randoms", dict(rand="wide")), ("no leakage correction", dict(leak=False)), ("n(z) carried with Z_B", dict(way="carried")), ("mean redshift shift only", dict(way="shift")), ("own calibrated n(z) and shear bias per source bin", dict(own=True)), ("Z_B > z_l + 0.3", dict(sl=(3, 4, 5), own=True)), ("record's distance table, h 0.70", dict(src="L_rec070")), ("weights from the lensing efficiency, not the scatter", dict(wden=True))):
    V_, W_, _ = kids(**kw); sw(lab, V_, W_, F)
for lab, key in (("HSC masses R > 0.2 (their column, eq. 45)", "M02"), ("HSC masses, one random draw each (ensemble column)", "Mens"), ("no miscentring", "nomis"), ("no average over the mass scatter", "noscat")): sw(lab, V, W, T("H|" + key))
sw("neighbours' term added to the HSC prediction", V, W, F + T("S|twoh"))
for lab, k in (("detection likelihood (extent) >= 12", BASE & (ext >= 12)), ("0.8 of the 3 Mpc circle covered", BASE & (cov3 >= .8)), ("doubtful clusters put back (f_cont < 0.3)", (z >= .05) & (z <= .5) & (cov3 >= .5))): V_, W_, _ = kids(use=k); sw(lab, V_, W_, F, k)
KB = BASE[KI]; VK, WK, BK = kids("K"); FK = F[KI]; sw("KiDS-1000 shapes and calibration", VK, WK, FK, KB); bad = [l for l, _, _, w in SW if w != HEAD]; FR_ = " [FRAGILE: " + "; ".join(bad) + "]" if bad else ""
P(f"  boost factor in KiDS-1000: " + " ".join(f"{b:.3f}" for b in BK)); P(f"  WORD: {HEAD}{FR_}")
# ---------------- second route and nulls
P("\n3. Second routes, nulls, mutations"); OK = {}
AL, _, _, dL = amp(V[KI], W[KI], FK, FK, KB); AK, _, _, dK = amp(VK, WK, FK, FK, KB); q = math.log10(AK / AL); sq = float(np.std(np.log10(np.maximum(dK, 1e-3) / np.maximum(dL, 1e-3)))); OK["KiDS-1000 against KiDS-Legacy, same clusters"] = abs(q) <= 2 * sq; P(f"  (a) KiDS-1000 over KiDS-Legacy on {KB.sum()} common clusters: {q:+.3f} +- {sq:.3f} dex (paired)")
if CK: c = CK["route2"]; q = c["r"] - math.log10(amp(V / B, W, F, F, BASE)[0]); OK["unbinned second route within 0.03 dex"] = abs(q) <= .03; P(f"  (b) unbinned fit over single sources, n(z) and shear bias of each source bin used directly, own randoms, no boost: r = {c['r']:+.3f} +- {c['s']:.3f}; minus the same thing by the main route: {q:+.3f}"); P(f"      like for like, neither with random points: {c['r_norand'] - amp(kids(rand=None, boost=False)[0], W, F, F, BASE)[1]:+.3f}, so the gap comes from the two sets of six random points per cluster, not from the estimator"); OK["closure 1.00 +- 0.03"] = abs(CK["closure"] - 1) <= .03; P(f"  closure: the HSC prediction put on noise-free sources comes back as {CK['closure']:.3f} (light {CK['closure_light']:.3f}, heavy {CK['closure_heavy']:.3f})")
Ax, _, _, dx = amp(Vx, W, F, F, BASE); OK["cross shear"] = abs(Ax) <= 2.5 * np.std(dx); P(f"  cross shear on the same template: {Ax:+.3f} +- {np.std(dx):.3f}")
S3 = [amp(*kids(sl=s, own=True, boost=False)[:2], F, F, BASE) for s in ((0, 3), (1, 4), (2, 5))]; a = np.array([o[0] for o in S3]); e = np.array([np.std(o[3]) for o in S3]); m = (a / e ** 2).sum() / (1 / e ** 2).sum(); x = float((((a - m) / e) ** 2).sum()); p = float(chi2.sf(x, 2)); OK["source bins agree"] = p > .01; P("  sources with Z_B to 0.7, 0.7 to 0.9, 0.9 to 1.2: KiDS / HSC " + ", ".join(f"{i:.2f} +- {j:.2f}" for i, j in zip(a, e)) + f"; p {p:.4f}")
sf = math.sqrt(x / 2); s_ = math.hypot(math.hypot(R["all"]["stat"] * sf, .034), SK); RES["scaled"] = [sf, s_, word(R["all"]["r"], s_)]; P(f"    after the number was seen: if KiDS's error is stretched by sqrt(chi-square / 2) = {sf:.1f} because of this, the total is {s_:.3f} and the word would be {word(R['all']['r'], s_)}")
S3 = []
for s in ((0, 3), (1, 4), (2, 5)): q = lambda k: Z["K6|" + k][:, list(s)].sum(1); q6 = lambda k: Z["K6|" + k + "|r"][:, :, list(s)].sum(2); c = np.nan_to_num(Z["L|den"][KI][:, list(s)].sum(1) / Z["L|dcal"][KI][:, list(s)].sum(1)) * (1 + M_BIAS); S3.append(amp((ds(q("t") - q("lk"), q("den")) - np.mean(ds(q6("t") - q6("lk"), q6("den")), 1)) * c, q("den"), FK, FK, KB))
a = np.array([o[0] for o in S3]); e = np.array([np.std(o[3]) for o in S3]); m = (a / e ** 2).sum() / (1 / e ** 2).sum(); P("    the same three bins with KiDS-1000's shapes and redshifts (Legacy's calibration ratio per bin; relative use only): " + ", ".join(f"{i:.2f} +- {j:.2f}" for i, j in zip(a, e)) + f"; p {float(chi2.sf((((a - m) / e) ** 2).sum(), 2)):.2f}")
if os.path.exists(os.path.join(HERE, "cld09_bins.out")): [P("    " + l.strip()) for l in open(os.path.join(HERE, "cld09_bins.out"))]
x = SETS["all"][:20]; OK["shifted positions give no signal"] = abs(x.mean()) <= 3 * x.std(ddof=1) / 20 ** .5; P(f"  shifted positions: mean of 20 sets {x.mean():+.3f} +- {x.std(ddof=1) / 20 ** .5:.3f}, scatter {x.std(ddof=1):.3f} (bootstrap {R['all']['boot'] * LN * R['all']['A']:.3f}); all {nw} sets {SETS['all'].mean():+.3f} +- {SETS['all'].std(ddof=1) / nw ** .5:.3f}")
if CK: c = CK["trials"]; OK["mutation: 0.21 dex less is seen"] = c["lower"] >= .9; OK["unchanged signal is confirmed"] = c["confirm"] >= .9; P(f"  planted on the rotated real sources, {c['n']} trials: 0.21 dex less is called READS LOWER in {100 * c['lower']:.0f} % (mean r {c['mean_low']:+.3f}, scatter {c['sd_low']:.3f}); the unchanged signal CONFIRMS in {100 * c['confirm']:.0f} % (mean r {c['mean']:+.3f})")
P("  checks: " + "; ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in OK.items()))
# ---------------- form B and standard cosmology on the same clusters
P("\n4. The same clusters against form B from their measured gas and against standard cosmology from the same baryons (0.67 to 3 Mpc; lensing over prediction, dex; errors from the bootstrap, clusters and gas scatter in)"); GR = {}
for h in ("672", "686"):
    Vh, Wh, _ = kids("L_rec" + h)
    for lab, key in (("form B canonical", f"B|{h}"), ("form B alt", f"B|{h}alt"), ("standard cosmology", f"S|{h}")) + ((("form B, gas limits taken as gas", "B|672lim"), ("form B, relation's gas for all", "B|672rel")) if h == "672" else ()):
        o = []
        for nm, k in (("all", BASE), ("heavy", HEAVY), ("light", LIGHT)): _, r, s, d = amp(Vh, Wh, F, T(key), k); GR[f"{lab}|{h}|{nm}"] = (r, s); o.append(f"{nm}: KiDS {r:+.3f} +- {s:.3f}, HSC {r - R[nm]['r']:+.3f}")
        P(f"  h 0.{h} {lab:32s} " + "; ".join(o))
Vh, Wh, _ = kids("L_rec672"); P("  h 0.672 form B canonical, clusters with a gas limit left out: " + "; ".join("%s KiDS %+.3f +- %.3f" % ((n,) + amp(Vh, Wh, F, T("B|672"), k & ~lim)[1:3]) for n, k in (("all", BASE), ("heavy", HEAVY), ("light", LIGHT))))
# ---------------- the eFEDS rows
sys.path.insert(0, os.path.dirname(HERE)); import cld_joint as J; sys.path.pop(0)
P("\n5. The eFEDS rows of the joint fit"); ROW = {"eFEDS 2e14": "heavy", "eFEDS 5e13": "light"}; w = {}; SHF = {"formb": {}, "lcdm": {}}; AL_ = {"formb": {}, "lcdm": {}}
for n, m in ROW.items(): sk = math.hypot(R[m]["stat"], SK); w[n] = SH[m] ** 2 / (SH[m] ** 2 + sk ** 2); d = w[n] * R[m]["r"]; SHF["formb"][n] = SHF["lcdm"][n] = {h: [round(d, 4), 0.] for h in ("0.672", "0.686")}; AL_["formb"][n] = AL_["lcdm"][n] = {h: [round(R[m]["r"], 4), round(math.sqrt(max(sk ** 2 - SH[m] ** 2, 0)), 4)] for h in ("0.672", "0.686")}; SC2 = globals().setdefault("SC2", {}); SC2[n] = 1 / (1 / sk ** 2 + 1 / SH[m] ** 2) - SH[m] ** 2; P(f"  {n} ({m} bin): KiDS / HSC {R[m]['r']:+.3f} +- {sk:.3f} (KiDS) +- {SH[m]:.3f} (HSC); weight of KiDS {w[n]:.2f}; combined weighing moves the row by {d:+.3f}, its lensing-scale error {1 / math.sqrt(1 / sk ** 2 + 1 / SH[m] ** 2):.3f}")
json.dump(SHF, open(os.path.join(HERE, "shifts.json"), "w"), indent=1)
def own(files, model, foot, h):
    """the joint fit with the shear-scale terms acting on the eFEDS rows in proportion to each survey's weight, and HSC's own mass-scale error replaced by the combined one (which the shared tool cannot take)"""
    if model == "formb": r, S, q, st = J.rows(foot, h); T_ = J.terms(q, st)
    else: r, S, T_, u = J.rival(h, "own"); T_ = J.terms(np.zeros(J.N), T_[10][1], resp=T_[7][1], dep=u)
    for f in files: r, S = J.put(r, S, f.get(model), h)
    T_ = [list(t) for t in T_]
    for n in ROW: i = J.NAME.index(n); T_[0][1] = np.array(T_[0][1], float); T_[1][1] = np.array(T_[1][1], float); T_[0][1][i] = w[n]; T_[1][1][i] = 1 - w[n]; S[i, i] += SC2[n]
    i, j = (J.NAME.index(n) for n in ROW); c = .034 ** 2 * (1 - np.prod([1 - w[n] for n in ROW])); S[i, j] -= c; S[j, i] -= c      # the part of HSC's scale error the two rows share
    return J.evaluate(r, S, T_)[:3]
JR = {}
for m, cells in (("formb", [("canonical", .672), ("canonical", .686), ("alt", .672), ("alt", .686)]), ("lcdm", [("canonical", .672), ("canonical", .686)])):
    for ft, h in cells:
        o = [J.joint(f, m, foot=ft, h=h) for f in ([], [SHF], [AL_])]; v = own([SHF], m, ft, h); JR[f"{m}|{ft}|{h}"] = [[x["chi2"], x["p"]] for x in o] + [[v[0], v[2]]]; i = [o[0]["names"].index(n) for n in ROW]
        P(f"  {'form B ' + ft if m == 'formb' else 'standard cosmology'}, h {h}: chi-square before {o[0]['chi2']:.2f} (p {o[0]['p']:.3f}); combined weighing {o[1]['chi2']:.2f} (p {o[1]['p']:.3f}); with the smaller error and the scale terms shared out {v[0]:.2f} (p {v[2]:.3f}); KiDS alone, with its larger error {o[2]['chi2']:.2f} (p {o[2]['p']:.3f}). Rows 2e14 / 5e13: HSC " + " / ".join(f"{o[0]['raw'][j]:+.3f}" for j in i) + ", combined " + " / ".join(f"{o[1]['raw'][j]:+.3f}" for j in i) + ", KiDS alone " + " / ".join(f"{o[2]['raw'][j]:+.3f}" for j in i))
P(f"\nALL CHECKS {'PASS' if all(OK.values()) and CK else 'NOT ALL PASS'}; WORD {HEAD}{FR_}   [{time.time() - T0:.0f} s]")
json.dump(dict(word=HEAD, fragile=bad, main=R, sweeps=SW, models={k: list(v) for k, v in GR.items()}, joint=JR, weights=w, checks={k: bool(v) for k, v in OK.items()}), open(os.path.join(HERE, "cld09.json"), "w"), indent=1); open(os.path.join(HERE, "cld09.out"), "w").write("\n".join(LOG) + "\n")
