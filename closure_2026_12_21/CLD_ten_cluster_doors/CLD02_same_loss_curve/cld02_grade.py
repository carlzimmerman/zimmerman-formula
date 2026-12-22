#!/usr/bin/env python3
"""CLD02 step 3 (PLAN.md): put the loss curves on the 17 rows of both models and run the shared joint tool.
    python3 -I cld02_grade.py  -> cld02_grade.out, cld02.json, shifts.json (primary curve), variants.json        (cld02_curve.py and cld02_grid.py first)
Rule 5 as written and standard cosmology give a cluster of given retained baryons the same total mass, M500 = M_b(<R500) / (d(M500) x 0.157); d comes from pointed hydrostatic masses, no lensing.
kappa = 1/2, 5.41 and L* FITTED; footings printed side by side, never pooled; adopts nothing."""
import importlib.util, json, math, os, sys
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from scipy.interpolate import PchipInterpolator
HERE = os.path.dirname(os.path.abspath(__file__)); UP1 = os.path.dirname(HERE); D21 = os.path.dirname(UP1); REPO = os.path.dirname(D21); LN = math.log(10); FB, FG = .157, .9 * .157; OUT = []; RES = {}; HS = (.672, .686)
def P(s=""): print(s, flush=True); OUT.append(s)
def mod(path, name): sp = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
J = mod(os.path.join(UP1, "cld_joint.py"), "cld_joint_ro"); ST = mod(os.path.join(REPO, "closure_2026_11_19", "SBC1_cluster_stellar_budget", "sbc1_stars.py"), "sbc1_ro"); NAME = J.NAME; CV = json.load(open(os.path.join(HERE, "cld02_curve.json")))["adopted"]
C = {(m, p, h): dict(np.load(os.path.join(HERE, "cache", f"{m}_{p}_{h}.npz"))) for m in ("lcdm", "formb") for p in ("hsc", "kids", "efeds", "pointed") for h in HS}
# ---------------- the record's gas shape and the critical density (JCF1's `own`)
_x = np.logspace(-1.2, .9, 400); _r = np.logspace(-3, 1, 9000); _sm = 1 / (1 + (1 / .15) ** 2); _d = _r ** 2 * np.where(_r > 1, _sm * _r ** -2.7774425603108597, 1 / (1 + (_r / .15) ** 2)); _M = np.r_[0, np.cumsum(.5 * (_d[1:] + _d[:-1]) * np.diff(_r))]; _S = np.interp(_x, _r, _M) / np.interp(1., _r, _M); S = lambda x: np.interp(np.log(x), np.log(_x), _S)
rho5 = lambda z, h: 500 * 2.77536627e11 * h * h * (.3 * (1 + z) ** 3 + .7); stars = np.vectorize(lambda M, z: ST.mstar_a22(M, z, .07, 1.))
# ---------------- curves: baryon fraction (gas, stars) at M500 in the frame of the model
class Curve:
    def __init__(s, kind="data", bias=0., lev=0., slo=0., flip=False, own=True, cap=False, only_gas=False): s.k, s.b, s.lev, s.slo, s.flip, s.own, s.cap, s.og = kind, bias, lev, slo, flip, own, cap, only_gas
    def f(s, lgM, z, model, h, q1):
        """q1: the calibrators' distance factor (own frame: 0.7 / h; this framework: at z 0.1; X-COP: 1)"""
        M = 10 ** lgM; st = q1 ** 1.5 * stars(M / q1, z) / (M / q1); h = .7 if q1 == 1 else h
        if s.k == "fixed": return np.full(len(M), FG)
        if s.k == "magneticum": return FB * .821 * (M * h / 5e14) ** -.051
        if s.k == "popesso": return q1 ** 1.5 * 2.23e-7 * (M / q1) ** .39 + st
        A = CV["h70"] if model == "lcdm" or q1 == 1 else CV[f"rec|{h}"]; a, b = A["a"] + s.lev, A["b"] + s.slo; a -= .5 * s.slo                       # slope varied about lg M500 14.5
        if model == "lcdm" and q1 != 1: a += (2.5 - A["b"]) * math.log10(q1)
        if s.flip: a, b = a + (2 * b - 2) * math.log10(4), 2 - b                      # MUTATE: the trend with mass reversed about 4e14
        if s.b: a += b * math.log10(1 - s.b) - 1.19 / 3 * math.log10(1 - s.b)         # true mass = hydrostatic / (1 - bias), gas read inside the larger radius
        g = 10 ** (a + b * (lgM - 14)) / M; f = g if s.og else g + st; return np.minimum(f, FG) if s.cap and model == "lcdm" else f
def solve(c, d, model, h, q1):
    """lg M500 of every cluster: gas moved to the halo's own R500, stars fixed; bisection"""
    ms = 0 if c.og else d["mg"] * d["f"]; lo, hi = np.full(len(d["z"]), 11.), np.full(len(d["z"]), 17.); r3 = 3 / (4 * math.pi * rho5(d["z"], np.where(q1 == 1, .7, h))); q1v = q1
    for _ in range(50):
        m = .5 * (lo + hi); x = (10 ** m * r3) ** (1 / 3) / d["R5"] if c.own else np.ones(len(m)); up = np.log10((d["mg"] * S(x) + ms)) - np.log10(np.concatenate([c.f(m[i:i + 1], d["z"][i:i + 1], model, h, float(q1v[i])) for i in range(len(m))]) if len(set(np.atleast_1d(q1v))) > 1 else c.f(m, d["z"], model, h, float(q1v[0]))) - m > 0; lo, hi = np.where(up, m, lo), np.where(up, hi, m)
    return .5 * (lo + hi)
_PC = {}
def at(key, d, lgM):
    """prediction arrays at lg M500, monotone cubic in the logarithms (reduced shear turns negative at a few radii below 0.3 Mpc, outside every band: set to 1)"""
    if key not in _PC: _PC[key] = [(lambda w: PchipInterpolator(d["L"][i][w], np.log(np.where(d["T"][i][w] > 0, d["T"][i][w], 1.)), axis=0, extrapolate=True))(np.isfinite(d["L"][i])) for i in range(len(d["L"]))]
    v = np.array([p(x) for p, x in zip(_PC[key], lgM)]); return np.where(np.isfinite(d["T"][:, 3]), np.exp(v), np.nan)
def hsc(d, T):
    L = {"out": [], "anc": []}
    for j in range(3):
        w = d["bin"] == j; R, y, s = d[f"R{j}"], d[f"d{j}"], d[f"s{j}"]; p = (d["W"][w, None] * T[w][:, :len(R)]).sum(0) / d["W"][w].sum()
        for k, (lo, hi) in (("out", (1.9, 3.05)), ("anc", (.5, 1.4))): m = (R >= lo) & (R <= hi); g = 1 / s[m] ** 2; dm = (g * y[m]).sum() / g.sum(); L[k].append((math.log10(dm / ((g * p[m]).sum() / g.sum())), 1 / math.sqrt(g.sum()) / dm / LN))
    return [float((lambda v, s: (v / s ** 2).sum() / (1 / s ** 2).sum())(*map(np.array, zip(*L[k])))) for k in ("out", "anc")]
def krows(d): return [(np.ones(len(d["z"]), bool), [0, 1, 2])] + [(d["Tt"] == j, [3, 4, 5]) for j in range(3)] + [(d["t3"] == j, [6, 7]) for j in range(3)]
def kids(d, T): return [float(np.log10(d["nv"][w][:, b].sum() / (d["WB"] * T)[w][:, b].sum())) for w, b in krows(d)]
def ptd(d, T, base=None):
    o = []
    for r in (11, 12, 13, 14, 15): w = d["row"] == r; o.append(float(np.log10(d["ML"][w].sum() / T[w, 0].sum())))
    w = d["row"] == 16; return o + [float(np.mean(np.log10(d["xd"][w] / T[w])))]
def levels(model, h, c, dM=None):
    """17 levels of lg(data / prediction) for a curve (None: the stored rule), and the solved masses"""
    o = []; m_ = {}
    for p in ("kids", "hsc", "efeds", "pointed"):
        d = C[model, p, h]; q1 = np.full(len(d["z"]), .7 / h if model == "lcdm" else QC[h])
        if p == "pointed": q1 = np.where(d["row"] == 16, 1., q1)
        if c is None: lg = d["L"][:, 3]; T = d["T"][:, 3].copy()
        else:
            cc = c; lg = solve(c, d, model, h, q1)
            if p == "pointed" and c.b: c0 = Curve(); c0.__dict__.update(c.__dict__); c0.b = 0; lg = np.where(d["row"] == 16, solve(c0, d, model, h, q1), lg)
            if c.cap and model == "formb": lg = np.maximum(lg, d["L"][:, 3])
            if dM is not None: lg = lg + dM[p]
            T = at((model, p, h), d, lg)
        if model == "lcdm" and p == "pointed":
            if c is None: w = np.isin(d["row"], (11, 12, 13)); T[w, 0] = (10 ** lg / d["q"])[w]        # stored rule: baryons inside the lensing aperture / (0.90 x 0.157)
            w = d["row"] == 14; m = "own90"                                                              # CLASH: same-code difference
            if c is None: T[w] = at((model, p, h), d, solve(Curve("fixed"), d, model, h, q1))[w]
        m_[p] = lg; o += dict(kids=kids, hsc=hsc, efeds=lambda d, T: [float(v) for v in d["dat"] - np.log10(T[:, 0])], pointed=ptd)[p](d, T)
    return np.array(o), m_
QC = {h: float(np.interp(.1, *(lambda i, d: (d["z"][i], d["q"][i]))(np.argsort(C["formb", "kids", h]["z"]), C["formb", "kids", h]))) for h in HS}
BASE = {(m, h): levels(m, h, None)[0] for m in ("lcdm", "formb") for h in HS}; shift = lambda m, h, c, dM=None: levels(m, h, c, dM)[0] - BASE[m, h]
if __name__ == "__main__":
    P("CLD02: one published loss curve for both models on JCF1's 17 rows; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing\n")
    # ---------------- known answers
    RV = lambda p, h: json.load(open(os.path.join(D21, "JCF1_joint_cluster_fit", "cache", f"rival_{p}_{h}_own.json"))); KK = ["G-IN-Mall", "G-MID-T1", "G-MID-T2", "G-MID-T3", "G-OUT-M1", "G-OUT-M2", "G-OUT-M3"]; e1 = e2 = 0
    for h in HS:
        a = BASE["lcdm", h]; k, hs_, ef, pt = (RV(p, h) for p in ("kids", "hsc", "efeds", "pointed")); st = [math.log10(k["base"][x]) for x in KK] + [hs_["base"][x][0] for x in ("out", "anc")] + [ef["base"][x][0] for x in ("2e+14", "5e+13")] + [pt[x][0] for x in ("XXL", "LoCuSS", "CCCP")] + [None, pt["SPT"][0], pt["X-COP"][0]]; dd = [abs(x - y) for x, y in zip(a, st) if y is not None]; e1 = max(e1, max(dd)); o = levels("lcdm", h, Curve("fixed"))[0]; so = [math.log10(k["own"][x]) for x in KK] + [hs_["own"][x][0] for x in ("out", "anc")]; e2 = max(e2, max(abs(x - y) for x, y in zip(o[:9], so)))
    SB = json.load(open(os.path.join(REPO, "closure_2026_11_19", "SBC1_cluster_stellar_budget", "sbc1_results.json"))); M1 = json.load(open(os.path.join(D21, "MIC1_measured_inputs_clusters", "mic1_hsc.json"))); fbk = [abs(BASE["formb", h][7 + i] - M1[f"S1_G0|canonical|{h}"][x]["v"]) for h in HS for i, x in enumerate(("out", "anc"))] + [abs(BASE["formb", h][i] - SB["cag2"][s]["cells"][f"canonical|{h}"]["L"]) for h in HS for i, s in ((11, "S4"), (12, "S1"), (13, "S2"), (14, "S3"))] + [abs(BASE["formb", h][9 + i] - SB["cag5"][f"E1|{x}|0.35"]["cells"][f"primary|{h}"]["L"]) for h in HS for i, x in enumerate(("2e+14", "5e+13"))] + [abs(BASE["formb", h][15] - SB["cag5"]["SPT"]["cells"][f"canonical|{h}"]["L"]) for h in HS]
    P(f"KNOWN ANSWER 1: d fixed at 0.90 returns JCF1's stored rival rows (16 rows, both h) to {e1:.4f} dex, its own-R500 rows (HSC, KiDS) to {e2:.4f}: {'PASS' if max(e1, e2) <= .001 else 'FAIL'}"); P(f"KNOWN ANSWER 2: form B at lambda 1 returns the stored HSC, eFEDS and pointed rows (18 numbers) to {max(fbk):.4f} dex: {'PASS' if max(fbk) <= .001 else 'FAIL'}")
    cf = os.path.join(D21, "CFF1_any_baryon_function", "cache"); q2, q0 = json.load(open(os.path.join(cf, "R1_2C.json"))), json.load(open(os.path.join(cf, "L_base.json"))); nd = [12.2 + .2 * i for i in range(13)]; ka = []
    for h in HS:
        d = C["formb", "kids", h]; lam = np.interp(np.where(np.isfinite(d["xb"]), d["xb"], nd[0]), nd, q2["job"]["lam"]); T = np.array([(lambda w: np.exp(PchipInterpolator(np.log(d["grid"][w]), np.log(t[w]), axis=0)(math.log(l))))(np.isfinite(t[:, 0])) for t, l in zip(d["T"], lam)]); w = [a - b for a, b in zip(kids(d, d["T"][:, 3]), kids(d, T))]; hk = f"h0{int(round(h * 1000))}"; ka += [abs(x - math.log10(q2["cells"]["canonical"][hk][k]["pred"] / q0["cells"]["canonical"][hk][k]["pred"])) for x, k in zip(w, KK)]
        d = C["formb", "pointed", h]; w = d["row"] == 16; lam = np.interp(d["xb"][w], nd, q2["job"]["lam"]); T = np.array([(lambda w: np.exp(PchipInterpolator(np.log(d["grid"][w]), np.log(t[w]), axis=0)(math.log(l))))(np.isfinite(t[:, 0])) for t, l in zip(d["T"][w], lam)]); ka.append(abs(float(np.mean(np.log10(d["T"][w, 3] / T))) - (q2["xcop"]["canonical"]["mean"] - q0["xcop"]["canonical"]["mean"])))
    P(f"KNOWN ANSWER 3: CFF1's stored layout-2 function (job R1_2C, real grader) returns the same KiDS and X-COP responses to {max(ka):.4f} dex (limit 0.02): {'PASS' if max(ka) <= .02 else 'FAIL'}\n")
    # ---------------- scatter: extra independent error of the survey rows
    rng = np.random.default_rng(20261221); sM = CV["h70"]["s"] / CV["h70"]["b"]; EX = {}
    for m in ("lcdm", "formb"): z = [levels(m, .672, Curve(), {p: rng.normal(0, sM, len(C[m, p, .672]["z"])) if p in ("kids", "hsc") else 0. for p in ("kids", "hsc", "efeds", "pointed")})[0] for _ in range(60)]; EX[m] = np.where(np.arange(17) < 9, np.std(z, 0), 0.)
    # ---------------- curves on the rows
    VAR = {"primary (hydrostatic, bias 0)": Curve(), "hydrostatic bias 20 %": Curve(bias=.2), "cap (d <= 0.90; lambda >= 1)": Curve(cap=True), "level +0.021 (more gas)": Curve(lev=.0209), "level -0.021 (less gas)": Curve(lev=-.0209), "second curve: Magneticum": Curve("magneticum"), "slope +0.025": Curve(slo=.0252), "slope -0.025": Curve(slo=-.0252), "gas alone, no stars": Curve(only_gas=True), "optical stacks (Popesso+24)": Curve("popesso"), "bias 20 % and cap": Curve(bias=.2, cap=True), "MUTATE: trend reversed": Curve(flip=True), "fixed 10 % loss, own R500": Curve("fixed")}
    FROZ = list(VAR)[1:6]; SH = {k: {m: {h: shift(m, h, c) for h in HS} for m in ("formb", "lcdm")} for k, c in VAR.items()}; pack = lambda k: {m: {n: {str(h): [round(float(SH[k][m][h][i]), 5), round(float(EX[m][i]), 5)] for h in HS} for i, n in enumerate(NAME)} for m in ("formb", "lcdm")}
    F = {k: pack(k) for k in VAR}; json.dump(dict(F["primary (hydrostatic, bias 0)"], note="CLD02 primary curve: pointed hydrostatic gas fractions + SBC1 stars, no hydrostatic bias; d = shift of log10(data / prediction) from JCF1's stored rows; own distances for lcdm"), open(os.path.join(HERE, "shifts.json"), "w"), indent=1); json.dump(F, open(os.path.join(HERE, "variants.json"), "w"), indent=1)
    lab = {"formb": "form B, rule 5 as written", "lcdm": "standard cosmology"}; B0 = {(m, h, dr): J.joint([{"drop": list(dr)}] if dr else [], m, h=h) for m in lab for h in HS for dr in ((), ("XXL",), ("eFEDS 2e14", "eFEDS 5e13"))}
    P0 = "primary (hydrostatic, bias 0)"; P("rows with the primary curve (h 0.672 / 0.686): stored value, shift, new value, extra error e; median lg M500 solved")
    for m in lab:
        P(f"  {lab[m]}"); o = {h: J.joint([F[P0]], m, h=h) for h in HS}; mm = {h: levels(m, h, Curve())[1] for h in HS}; d = C[m, "kids", .672]; p_ = C[m, "pointed", .672]; md = [np.median(mm[.672]["kids"][w]) for w, _ in krows(d)] + [np.median(mm[.672]["hsc"])] * 2 + list(mm[.672]["efeds"]) + [np.median(mm[.672]["pointed"][p_["row"] == r]) for r in (11, 12, 13, 14, 15, 16)]
        for i, n in enumerate(NAME): P(f"    {n:26s} {B0[m, .672, ()]['raw'][i]:+.3f} / {B0[m, .686, ()]['raw'][i]:+.3f}   {SH[P0][m][.672][i]:+.3f} / {SH[P0][m][.686][i]:+.3f}   {o[.672]['raw'][i]:+.3f} / {o[.686]['raw'][i]:+.3f} +- {o[.672]['own'][i]:.3f}   e {EX[m][i]:.3f}   with every error {o[.672]['full'][i] / o[.672]['err'][i]:+.1f} / {o[.686]['full'][i] / o[.686]['err'][i]:+.1f}   lg M500 {md[i]:.2f}")
    def lw(a, b): return "HELPS" if all(x <= -4 for x in (a, b)) else "HURTS" if all(x >= 4 for x in (a, b)) else "NO CHANGE"
    def line(k, m, dr=()):
        r = [J.joint([F[k]] + ([{"drop": list(dr)}] if dr else []), m, h=h) for h in HS]; b = [B0[m, h, dr] for h in HS]; w = lw(r[0]["chi2"] - b[0]["chi2"], r[1]["chi2"] - b[1]["chi2"]); jw = J.word(min(r[0]["p"], r[1]["p"])); RES[f"{m}|{k}|{'no ' + dr[0].split()[0] if dr else 'all'}"] = dict(chi2=[x["chi2"] for x in r], p=[x["p"] for x in r], word=jw, loss=w, slope=[x["slope"] for x in r], base=[x["chi2"] for x in b], base_p=[x["p"] for x in b], share=[x["share"] for x in r]); return f"{r[0]['chi2']:6.2f} / {r[1]['chi2']:6.2f}  p {r[0]['p']:.3f} / {r[1]['p']:.3f}  {jw:12s} LOSS CURVE {w:9s} mass trend {r[0]['slope'][0]:+.2f} / {r[1]['slope'][0]:+.2f} +- {r[0]['slope'][1]:.2f}", w, jw
    for m in lab:
        P(f"\n{lab[m]}: chi-square for 17 (h 0.672 / 0.686)"); b = [B0[m, h, ()] for h in HS]; P(f"  {'as stored (JCF1)':32s} {b[0]['chi2']:6.2f} / {b[1]['chi2']:6.2f}  p {b[0]['p']:.3f} / {b[1]['p']:.3f}  {J.word(min(b[0]['p'], b[1]['p'])):12s} {'':20s} mass trend {b[0]['slope'][0]:+.2f} / {b[1]['slope'][0]:+.2f} +- {b[0]['slope'][1]:.2f}"); W = {}
        for k in VAR: t, w, jw = line(k, m); W[k] = w; P(f"  {k:32s} {t}{'' if k in FROZ + [P0] else '   (printed)'}")
        fr = [k for k in FROZ if W[k] != W[P0]]; RES[f"word|{m}"] = [RES[f"{m}|{P0}|all"]["word"], W[P0], fr]; P(f"  WORDS, {lab[m]}: {RES[f'{m}|{P0}|all']['word']}; LOSS CURVE {W[P0]}{' [FRAGILE: ' + '; '.join(fr) + ']' if fr else ''}")
        for dr in (("XXL",), ("eFEDS 2e14", "eFEDS 5e13")):
            b = [B0[m, h, dr] for h in HS]; P(f"  without {dr[0].split()[0]}: stored {b[0]['chi2']:.2f} / {b[1]['chi2']:.2f} (p {b[0]['p']:.3f} / {b[1]['p']:.3f})")
            for k in (P0, "hydrostatic bias 20 %", "cap (d <= 0.90; lambda >= 1)", "second curve: Magneticum"): P(f"    {k:30s} {line(k, m, dr)[0]}")
    alt = [J.joint([F[P0]], "formb", foot="alt", h=h) for h in HS]; P(f"\nform B, alt footing, primary: {alt[0]['chi2']:.2f} / {alt[1]['chi2']:.2f}, p {alt[0]['p']:.3f} / {alt[1]['p']:.3f}, {J.word(min(alt[0]['p'], alt[1]['p']))}"); RES["alt"] = [[x["chi2"], x["p"]] for x in alt]
    u = {m: [float(SH["MUTATE: trend reversed"][m][h][10]) for h in HS] + [float(SH[P0][m][h][10]) for h in HS] for m in lab}; sl = {m: [RES[f"{m}|{k}|all"]["slope"][0][0] - B0[m, .672, ()]["slope"][0] for k in (P0, "MUTATE: trend reversed")] for m in lab}; ok = all(v[0] * v[2] < 0 and v[1] * v[3] < 0 for v in u.values()) and all(v[0] * v[1] < 0 for v in sl.values())
    P("MUTATE (trend reversed about 4e14): eFEDS 5e13 shift " + "; ".join(f"{lab[m]} {v[2]:+.3f} -> {v[0]:+.3f}" for m, v in u.items()) + "; change of the mass trend " + "; ".join(f"{v[0]:+.3f} -> {v[1]:+.3f}" for v in sl.values()) + f": {'BITES' if ok else 'DOES NOT BITE'}"); RES["mutate"] = [u, sl, ok]
    json.dump(RES, open(os.path.join(HERE, "cld02.json"), "w"), indent=1, default=float); open(os.path.join(HERE, "cld02_grade.out"), "w").write("\n".join(OUT) + "\n")
