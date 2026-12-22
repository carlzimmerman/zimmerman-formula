#!/usr/bin/env python3
"""CLD03: why do eFEDS and XXL, two samples of light clusters weighed with the same telescope's shear, disagree at the same baryon mass? PLAN.md (hashed) fixes the choices, DEPARTURES.md the changes.
    python3 -I -B cld03.py -> results.json, shifts.json, shifts_gas.json, run_output.txt     python3 -I -B cld03.py --mutate -> *_MUTATE.* (exit 1 when the checks catch the broken data)
kappa = 1/2, 5.41 and L* FITTED; footings side by side, never pooled; cold dark energy, never a particle; adopts nothing."""
import os, sys; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cld03_core import *
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""; OUTF = open(os.path.join(HERE, "run_output%s.txt" % TAG), "w"); RES = {}; CHK = {}
def P(*a): t = " ".join(str(x) for x in a); print(t); OUTF.write(t + "\n")
def check(n, ok, t): CHK[n] = bool(ok); P(f"  {n}: {'PASS' if ok else 'FAIL'}  {t}")
MK = json.load(open(os.path.join(HERE, "mock.json"))); X0 = load_xxl(); X0["row"] = np.array([SIX[i] for i in X0["id"]]); E0 = load_efeds(); ok = np.isfinite(X0["MT"]); X = {k: v[ok] for k, v in X0.items()}; E = dict(E0)
if MUT: p = np.random.default_rng(7).permutation(len(E["z"])); E["M500"] = E["M500"][p]; E["R500"] = r500_of(E["M500"], E["z"]); P("MUTATION: eFEDS masses permuted among the clusters (seed 7)")
WE = .045; H0 = .672
# ================ known answers
P("== known answers"); o = float(np.median(lg(r500_of(E["M500"], E["z"]) / E["R500"]))) if not MUT else float(np.median(lg(r500_of(E["M500"], E["z"]) / E0["R500"]))); sp = float(np.std(lg(r500_of(E["M500"], E["z"]) / E0["R500"]))); check("KA1", abs(o) <= .005 and sp <= .02, f"eFEDS gas radius is R500 of the lensing mass: offset {o:+.4f} dex, spread {sp:.3f}")
F = FormB(cag5=True); fE0 = mstar(m500_of(X0["rMT"], X0["z"]) * 1., X0["z"]); S4 = F.D2["S4"]; ML = np.array([c["M_lens"] for c in S4]) * 1e14; mt4 = np.array([c["M500MT"] for c in S4]) * 1e14; ROW = {}
for h in HS:
    MB = np.array([F.mass(a, b, z, f, h) for a, b, z, f in zip(X0["Mg"], X0["rMT"], X0["z"], mstar(mt4, X0["z"]) / X0["Mg"])]); tb = 10 ** lgpred(X0["Mg"], mstar(mt4, X0["z"]), X0["rMT"], X0["z"], "formb", h); mb = X0["Mg"] + mstar(mt4, X0["z"]); ROW[h] = dict(XXL=float(lg(ML.sum() / MB.sum())), XXLt=float(lg(ML.sum() / tb.sum())), XXLl=float(lg(ML.sum() / mb.sum() * FG)))
    for M in (2e14, 5e13): mg = F.D5["Mg_rel"](M, .35, *[F.D5["G0"][k] for k in ("Ag", "Bg", "gg", "dg")]); ROW[h][M] = F.D5["e1_cell"](M, .35, float(mstar(M, .35)) / mg, h)["B"]["L"]
st = {.672: (-.0334, .2726, .3889), .686: (-.0217, .2841, .3992)}; dv = max(abs(a - b) for h in HS for a, b in zip((ROW[h]["XXL"], ROW[h][2e14], ROW[h][5e13]), st[h])); check("KA2", dv <= .001, f"stored rows return: XXL {ROW[H0]['XXL']:+.4f} (table {ROW[H0]['XXLt']:+.4f}), eFEDS {ROW[H0][2e14]:+.4f} / {ROW[H0][5e13]:+.4f}; largest change {dv:.4f}")
pg = fit_gas(E); check("KA3", abs(pg[0] - math.log10(1.08e13)) <= 1.5 * .13 / 1.08 / math.log(10), f"gas at 2e14, z 0.35 with limits as limits: {10 ** pg[0]:.3e} (Chiu eq. 70: 1.08 +- 0.13 e13); slope {pg[1]:.2f} (1.19), scatter {math.exp(pg[3]):.3f} dex")
check("KA4", SH["KA4"], f"stack-like fit as planned: M200 {SH['M200_stack']:.1f} against 8.7 +- 0.8 (so M500,MT is primary, as planned)"); check("KA4b", SH["KA4b"], "repaired: class stacks " + ", ".join(f"{SH['stack_' + c][0]:.1f} against {SH['stack_' + c][2]}" for c in ("C1", "C2"))); check("KA5b", MK["KA5b"], "mock without scatter returns 0")
G0 = draws(E, pg); HG = (.6774 / .7) ** 2.5; G = G0 * HG; E["Mg"] = E["Mg"] * HG; E["Lbol"] = E["Lbol"] * (.6774 / .7) ** 2          # Bahar et al. publish for H0 67.74; gas goes as h^-2.5, luminosity as h^-2
# ================ the two samples on one footing
def side_E(model="formb", h=H0, G=G, stat="log", **k): y, b = efeds_side(E, G, model, h, **k); return y, b
def xxl_y(X, model="formb", h=H0, mass=None, starx=1., gasxx=1.): M = X["MT"] if mass is None else mass; q, b = xxl_state(X, M, model, h, starx, gasxx); return lg(M) - q, b
def D_of(yE, bE, yX, bX, X=X, eok=None, K=5, usez=True, full=False):
    """yE, bE: (draws, clusters); mean over draws of the matched difference"""
    bm = np.median(bE, 0); e = np.arange(len(bm)) if eok is None else np.flatnonzero(eok); j, good = neighbours(bX, lg(1 + X["z"]), bm[e], lg(1 + E["z"][e]), K, usez); d = yE[:, e][:, j].mean((0, 2)) - yX; d = np.where(good, d, np.nan); return (float(np.nanmean(d)), int(good.sum()), d) if full else float(np.nanmean(d))
def boot(yE, bE, yX, bX, X=X, n=400, seed=5, K=5):
    r = np.random.default_rng(seed); o = []; nx, ne = len(yX), yE.shape[1]
    for _ in range(n): ix, ie, id_ = r.choice(nx, nx), r.choice(ne, ne), r.choice(len(yE)); bm = bE[id_][ie]; j, g = neighbours(bX[ix], lg(1 + X["z"][ix]), bm, lg(1 + E["z"][ie]), K); o.append(np.mean((yE[id_][ie][j].mean(1) - yX[ix])[g]))
    return np.array(o)
yE, bE = side_E(); yX, bX = xxl_y(X); D1, ng, dvec = D_of(yE, bE, yX, bX, full=True); r = np.random.default_rng(3); t = []
for _ in range(200): i = r.permutation(len(E["z"])); a, b = i[:42], i[42:]; bm = np.median(bE, 0); j, g = neighbours(bm[a], lg(1 + E["z"][a]), bm[b], lg(1 + E["z"][b])); t.append(np.mean((yE[:, b][:, j].mean((0, 2)) - yE[:, a].mean(0))[g]))
check("KA5", abs(np.mean(t)) <= .02, f"42 eFEDS clusters against the rest: D = {np.mean(t):+.4f}, spread {np.std(t):.3f} (200 tries)"); sy = float(np.std(yE.mean(0) - np.polyval(np.polyfit(bE.mean(0), yE.mean(0), 1), bE.mean(0)))); RES["scatter_yE"] = sy
if MUT:
    base = json.load(open(os.path.join(HERE, "results.json"))); check("M1", sy - base["scatter_yE"] < .10, f"scatter of y {sy:.3f} against {base['scatter_yE']:.3f} with the true pairs"); E["M500"], E["R500"] = E0["M500"], E0["R500"]; y2, b2 = side_E(G=draws(E0, fit_gas(E0)) * HG, gasx=10 ** -.2); dm = D_of(y2, b2, yX, bX); check("M2", abs(dm - base["joint"]["D_raw"]) < .10, f"eFEDS gas x 10^-0.20: D {dm:+.3f} against {base['joint']['D_raw']:+.3f}")
    P("checks failed by the broken data:", [k for k, v in CHK.items() if not v]); json.dump(CHK, open(os.path.join(HERE, "results_MUTATE.json"), "w"), indent=1); sys.exit(1 if not (CHK["M1"] or CHK["M2"]) else 0)
P(f"\n== samples: {len(E['z'])} eFEDS clusters ({int(E['lim'].sum())} gas limits), {len(X['z'])} of the 42 XXL clusters with M500,MT; matched {ng}; XXL baryons median {np.median(bX):.2f}, z {np.median(X['z']):.2f}; spread of y: eFEDS {sy:.3f} at fixed baryons, XXL {np.std(yX):.3f}")
# ================ causes, one at a time from the stored row's own recipe
P("\n== base: stored row's recipe on both sides (ratio of sums, posterior centres, Eckert's radius and stars)")
RE = X["rMT"]; RH = r500_of(X["MT"], X["z"]); ME = m500_of(RE, X["z"]) if False else mt4[ok]; f200 = lambda M, c, R: M * nfw_frac(R / (3 * M / (800 * math.pi * rhoc(X["z"]))) ** (1 / 3), c)
def base(xm="mean", stat="sum", ap="E", stars="E", usez=True, model="formb", h=H0, G=G):
    R = RE if ap == "E" else RH; fst = mstar(ME if stars == "E" else X["MT"], X["z"]) / (X["Mg"] * (1 if stars == "E" else gshape(RH / RE))); mg = X["Mg"] * gshape(R / RE); ms = fst * mg; pr = 10 ** lgpred(mg, ms, R, X["z"], model, h); b = lg(mg + ms)
    if xm == "mean": m = f200(X["M200"], X["c200"], R)
    elif xm == "med": m = f200(X["M200med"], X["c200med"], R)
    elif xm == "debias": m = f200(X["M200"], X["c200"], R) * munshear(X["M500"], X["z"]) / X["M500"]
    elif xm == "MT": m = X["MT"] * nfw_frac(R / RH, c500(X["MT"], X["z"]))
    elif xm == "stack": mu = fit_level(X, lambda u: mass_from_enc(10 ** u * pr, R, X["z"])); m = 10 ** mu * pr
    y, be = efeds_side(E, G, model, h); bm = np.median(be, 0); j, g = neighbours(b, lg(1 + X["z"]), bm, lg(1 + E["z"]), 5, usez)
    if stat == "sum": pe = E["M500"] / 10 ** y; a = lg(E["M500"][j[g]].sum() / pe[:, j[g]].mean(0).sum()); x = lg(m.sum() / pr.sum()); xg = lg(m[g].sum() / pr[g].sum())
    else: a = y[:, j[g]].mean(); x = lg(m / pr).mean(); xg = lg(m / pr)[g].mean()
    return float(a - xg), float(a), float(xg), float(x), int(g.sum())
B0 = base(G=G0); P(f"  base D = {B0[0]:+.3f} (eFEDS {B0[1]:+.3f}, XXL {B0[2]:+.3f} on {B0[4]} matched; XXL on all 40 {B0[3]:+.3f}, on 42 {ROW[H0]['XXLt']:+.3f}); the two stored rows differ by {ROW[H0][2e14] - ROW[H0]['XXL']:+.3f} (their units differ)")
T = {}; 
def line(n, v, note=""): T[n] = [v[0], v[0] - B0[0]]; P(f"  {n:62s} D {v[0]:+.3f}  change {v[0] - B0[0]:+.3f}   eFEDS {v[1]:+.3f} XXL {v[2]:+.3f} n {v[4]} {note}")
line("a1 posterior median for posterior centre", base("med", G=G0)); line("a2 shear bias of the simulations taken out", base("debias", G=G0)); line("a3 M500,MT (population-calibrated, bias out)", base("MT", G=G0)); line("a4 stack-like fit (linear in the shear, bias out)", base("stack", G=G0)); line("a5 mean of logs for ratio of sums, with M500,MT", base("MT", "log", G=G0))
line("b  r500 of the HSC mass for Eckert's radius", base(ap="H", G=G0)); line("e  matched in baryons only", base(usez=False, G=G0)); line("f  stars at the HSC mass for stars at Eckert's", base(stars="H", G=G0)); line("c0 Bahar's gas brought from H0 67.74 to 70", base()); P(f"  mock P: the stored statistic returns {MK['P']['ratio_of_sums']:+.3f} dex (+- {MK['P']['spread']:.3f} for one realisation) when M500,MT is the truth")
# (a6) relation at fixed true mass against clusters at fixed gas
def local(y, b, lb, z=.35):
    """y of the clusters at lg baryons lb and redshift z: plane fitted with a normal weight of 0.25 dex in baryons and 0.08 in lg(1+z)"""
    bm, ym = b.mean(0), y.mean(0); w = np.exp(-.5 * (((bm - lb) / .25) ** 2 + ((lg(1 + E["z"]) - lg(1 + z)) / .08) ** 2)); A = np.c_[np.ones(len(bm)), bm - lb, lg(1 + E["z"]) - lg(1 + z)]; W_ = A.T * w; return float(np.linalg.solve(W_ @ A, W_ @ ym)[0]), float(math.sqrt(np.linalg.inv(W_ @ A)[0, 0]) * np.sqrt((w * (ym - A @ np.linalg.solve(W_ @ A, W_ @ ym)) ** 2).sum() / w.sum()))
chiu = lambda M, z=.35: 1.08e13 * math.exp((1.190 + .40 * math.log((1 + z) / 1.35)) * math.log(M / 2e14) + .32 * math.log((1 + z) / 1.35))
def akino(M, z=.35): e = math.sqrt(float(E2(z))); return 1e12 * math.exp(1.95 + 1.29 * math.log(M * e / 1e14)) / e
def yrel(gas, M, model, h): ms = float(mstar(M, .35)); return math.log10(M) - float(lgpred(gas(M), ms, float(r500_of(M, .35)), .35, model, h)), math.log10(gas(M) + ms)
# ================ (c) gas at fixed luminosity and temperature
P("\n== (c) gas at the same luminosity, radius and temperature"); q = lambda m, L, R: lg(m) - .5 * lg(L * R ** 3); tE = np.isfinite(E["T"]) & np.isfinite(E["eT"]) & (E["eT"] < .5 * E["T"]) & ~E["lim"] & ~E["Lbol_lim"]; lo, hi = X0["T"].min() * .8, X0["T"].max() * 1.2; tE &= (E["T"] > lo) & (E["T"] < hi)
def cfit(ie, ix, var="T"):
    v = np.r_[lg(E["T"][ie]), lg(X0["T"][ix])] if var == "T" else np.r_[lg(E["Mg"][ie]), lg(X0["Mg"][ix])]; z = np.r_[lg(1 + E["z"][ie]), lg(1 + X0["z"][ix])]; y = np.r_[q(E["Mg"][ie], E["Lbol"][ie], E["R500"][ie]), q(X0["Mg"][ix], X0["Lbol"][ix], X0["rMT"][ix])]; A = np.c_[np.ones(len(v)), v - .45, z - .13, np.r_[np.ones(len(ie)), np.zeros(len(ix))]]; w = np.ones(len(y))
    for _ in range(12): p = np.linalg.lstsq(A * w[:, None], y * w, rcond=None)[0]; s = 1.4826 * np.median(abs(y - A @ p)); w = 1 / np.sqrt(np.maximum(1, abs(y - A @ p) / (1.5 * s)))
    return p[3]
iE, iX = np.flatnonzero(tE & (E["Lbol"] > 0)), np.flatnonzero(np.isfinite(X0["Lbol"]) & (X0["Lbol"] > 0) & np.isfinite(X0["T"])); r = np.random.default_rng(9); C = {}
for var in ("T", "Mg"): c0 = cfit(iE, iX, var); cb = np.std([cfit(r.choice(iE, len(iE)), r.choice(iX, len(iX)), var) for _ in range(300)]); C[var] = [float(c0), float(cb)]; P(f"  lg gas - 0.5 lg(L R^3), eFEDS minus XXL at fixed {'temperature' if var == 'T' else 'gas mass'}: {c0:+.3f} +- {cb:.3f} dex ({len(iE)} and {len(iX)} clusters)")
P("  same clusters through eRASS1 (GPC1, with lane CLD07's H0 correction): eFEDS -0.083 +- 0.033, XXL +0.011 +- 0.088, so eFEDS minus XXL -0.094 +- 0.094 (information)"); cg, ecg = C["T"][0], math.hypot(C["T"][1], .008); RES["c"] = C
# ================ joint
P("\n== joint: one mass scale, one radius, one star rule, mean of logs, matched in baryons and redshift"); LEAN = MK["S"]["papers' estimators, gas scatter 0.20"][0]; J = {}
def errors(model="formb", h=H0): return dict()
SHm = {}
for model in ("formb", "lcdm"):
    for h in HS:
        ye, be = side_E(model, h); yx, bx = xxl_y(X, model, h); d = D_of(ye, be, yx, bx); b = boot(ye, be, yx, bx); mu, mb = fit_level(X, lambda u: solve_mass(X, u, model, h), boot=200); Ms = solve_mass(X, mu, model, h); bs = xxl_state(X, Ms, model, h)[1]; ds = D_of(ye, be, np.full(len(bs), mu), bs); yc, bc = side_E(model, h, gasx=10 ** -cg); dc = D_of(yc, bc, yx, bx) - d; yc2, bc2 = side_E(model, h, gasx=10 ** (-cg + .02)); sl = (D_of(yc2, bc2, yx, bx) - d - dc) / .02
        half = abs(d - ds) / 2; s = math.sqrt(b.std() ** 2 + 2 * WE ** 2 + (sl * ecg) ** 2 + (LEAN / 2) ** 2 + half ** 2); D = d + dc - LEAN; J[f"{model}|{h}"] = dict(D_raw=d, stat=float(b.std()), gas=float(dc), mock=-LEAN, D=D, s=s, D_stack=float(ds), mu_stack=float(mu), e_mu=float(np.nanstd(mb)), yX=float(yx.mean()), yE=float(np.nanmean(ye.mean(0))), half=half, D_nogas=d - LEAN, slope_gas=float(sl))
        P(f"  {'form B' if model == 'formb' else 'standard cosmology'} h {h}: D raw {d:+.3f} +- {b.std():.3f} (sampling); gas {dc:+.3f}, selection {-LEAN:+.3f} -> D = {D:+.3f} +- {s:.3f} ({D / s:+.1f}); XXL itself {yx.mean():+.3f} (stack-like {mu:+.3f} +- {np.nanstd(mb):.3f}, D with it {ds:+.3f}, half difference {half:.3f})")
def word(D, s): return "NO POWER" if s > .10 else "RECONCILED" if abs(D) <= .10 and abs(D) <= 2 * s else "REAL CONFLICT" if abs(D) >= .15 and abs(D) >= 3 * s else "PARTLY"
y0, b0 = side_E(G=G0); d0 = D_of(y0, b0, yX, bX); j0 = J[f"formb|{H0}"]; ch = [("stored rows, each in its own unit", ROW[H0][2e14] - ROW[H0]["XXL"]), ("clusters on both sides, matched, stored recipe", B0[0]), ("+ XXL mass M500,MT and mean of logs (a)", T["a5 mean of logs for ratio of sums, with M500,MT"][0]), ("+ radius and stars from the HSC mass (b, f)", d0), ("+ eFEDS gas brought to H0 70", j0["D_raw"]), ("+ light-to-gas conversion on one scale (c)", j0["D_raw"] + j0["gas"]), ("+ selection mock (d)", j0["D"])]; RES["chain"] = ch; P("  chain:"); [P(f"    {n:50s} {v:+.3f}") for n, v in ch]
W_ = {k: word(v["D"], v["s"]) for k, v in J.items()}; RES["joint"] = J[f"formb|{H0}"]; RES["J"] = J; RES["words"] = W_; P("  WORD:", W_)
# ================ second route
P("\n== second route: the two published relations at fixed true mass, z 0.35, same predictor"); R2 = {}
for model in ("formb", "lcdm"):
    for h in HS:
        v = [yrel(chiu, M, model, h)[0] - yrel(akino, M, model, h)[0] for M in (2e14, 5e13)]; s = math.sqrt((.8 * .035) ** 2 + (.8 * .052) ** 2 + 2 * WE ** 2); R2[f"{model}|{h}"] = [float(np.mean(v)), s] + v; P(f"  {model} h {h}: D = {v[0]:+.3f} at 2e14, {v[1]:+.3f} at 5e13; mean {np.mean(v):+.3f} +- {s:.3f}: {word(np.mean(v), s)}   (XMM gas in XXL / eROSITA gas in eFEDS at fixed mass: {lg(akino(2e14) / chiu(2e14)):+.3f}, {lg(akino(5e13) / chiu(5e13)):+.3f})")
RES["route2"] = R2; J0 = J[f"formb|{H0}"]; s0 = J0["s"]
# ================ sweeps
P("\n== sweeps (form B, h 0.672; full error of the headline)"); SW = {}
def sw(n, d, extra=None): v = d + J0["gas"] - LEAN if extra is None else extra; SW[n] = [float(v), word(v, s0)]; P(f"  {n:46s} D {v:+.3f}  {SW[n][1]}")
sw("headline", J0["D_raw"]); sw("3 neighbours", D_of(yE, bE, yX, bX, K=3)); sw("10 neighbours", D_of(yE, bE, yX, bX, K=10)); sw("gas limits dropped", D_of(yE, bE, yX, bX, eok=~E["lim"]))
for ns in (1., 3.): y_, b_ = side_E(G=draws(E, fit_gas(E, ns), nsig=ns)); sw(f"gas limits at {ns:.0f} sigma", D_of(y_, b_, yX, bX))
for k, n in (("M500core", "Chiu's mass with the core kept"), ("M500draw", "Chiu's random-draw mass")): y_, b_ = efeds_side(E, G, "formb", H0, mass=k); sw(n, D_of(y_, b_, yX, bX))
for n in ("0.074", "0.39"): sw(f"selection mock with gas scatter {n}", 0, J0["D_raw"] + J0["gas"] - MK["S"][f"papers' estimators, {n}"][0])
sel = X["z"] < .5; Xs = {k: v[sel] for k, v in X.items()}; sw("z below 0.5", D_of(yE, bE, yX[sel], bX[sel], X=Xs)); sel = X["Cl"] == 1; Xs = {k: v[sel] for k, v in X.items()}; sw("XXL class 1 only", D_of(yE, bE, yX[sel], bX[sel], X=Xs)); y_, b_ = side_E(starx=1.5); yx_, bx_ = xxl_y(X, starx=1.5); sw("stars x 1.5", D_of(y_, b_, yx_, bx_)); sw("stack-like fit for the XXL mass", J0["D_stack"]); sw("gas correction left out", 0, J0["D_nogas"]); RES["sweeps"] = SW
ws = {v[1] for v in SW.values()} | {word(v[0], v[1]) for k, v in R2.items() if k.startswith("formb")}; RES["fragile"] = len(ws) > 1; P("  words met:", sorted(ws), "-> FRAGILE" if len(ws) > 1 else "-> stable")
y2, b2 = side_E(gasx=10 ** -.2); check("M2 (mutation, in-line)", D_of(y2, b2, yX, bX) - J0["D_raw"] >= .10, f"eFEDS gas x 10^-0.20 moves D by {D_of(y2, b2, yX, bX) - J0['D_raw']:+.3f}")
# ================ shifts for the shared tool
P("\n== shifts for the shared tool (each row in its own unit)"); SF = {"formb": {}, "lcdm": {}}; SG = {"formb": {}, "lcdm": {}}
for model in ("formb", "lcdm"):
    for n in ("XXL", "eFEDS 2e14", "eFEDS 5e13"): SF[model][n] = {}; SG[model][n] = {}
    for h in HS:
        k = f"{model}|{h}"; ye, be = side_E(model, h, G=G0); yx = xxl_y(X, model, h)[0]; old = ROW[h]["XXL"] if model == "formb" else ROW[h]["XXLl"]; new = float(yx.mean()); e = math.sqrt(max(0, yx.var() / len(yx) + WE ** 2 + J[k]["half"] ** 2 - .046 ** 2)); SF[model]["XXL"][str(h)] = [new - old, e]; SG[model]["XXL"][str(h)] = [new - old, e]
        for M, n in ((2e14, "eFEDS 2e14"), (5e13, "eFEDS 5e13")):
            yr, lb = yrel(chiu, M, model, h); yl, el = local(ye, be, lb); D5 = F.D5; bw = D5["bWL"](M, .35, D5["W45"]["A"], D5["W45"]["B"], D5["W45"]["g"]); f = lambda d: math.log10(D5["nfw_band"](bw * M * 10 ** d, .35, D5["BE1"], "diemer15")); rs = (f(.1) - f(-.1)) / .2; d = rs * (yl - yr - math.log10(bw)); yg, bg = side_E(model, h, G=G, gasx=10 ** -cg); dg = rs * (local(yg, bg, lb)[0] - yl)
            SF[model][n][str(h)] = [d, rs * el]; SG[model][n][str(h)] = [d + dg, rs * math.hypot(el, .8 * ecg)]
            if h == H0: P(f"  {model} {n}: clusters at that baryon mass {yl:+.3f} +- {el:.3f}, relation {yr:+.3f}, shear bias {bw:.3f}, response {rs:.2f} -> shift {d:+.3f}; gas on XXL's scale (H0 frame and conversion; NOT in shifts.json) would add {dg:+.3f}")
        if h == H0: P(f"  {model} XXL: {old:+.3f} -> {new:+.3f}: shift {new - old:+.3f}, extra error {e:.3f}")
for n, s_ in (("shifts.json", SF), ("shifts_gas.json", SG)): json.dump({m: {k: {h: [round(float(q_), 4) for q_ in v] for h, v in r_.items()} for k, r_ in s_[m].items()} for m in s_}, open(os.path.join(HERE, n), "w"), indent=1)
RES["table"] = T; RES["base"] = B0; RES["checks"] = CHK; json.dump(RES, open(os.path.join(HERE, "results.json"), "w"), indent=1); P("\nchecks:", CHK)
