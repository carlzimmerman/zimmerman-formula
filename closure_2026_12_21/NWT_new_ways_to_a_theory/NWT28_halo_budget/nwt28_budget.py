#!/usr/bin/env python3
"""NWT28 step 1: how heavy a cold lump goes with a galaxy of baryonic mass M_b (CANDIDATES.md).
    nice -n 10 python3 -B nwt28_budget.py  -> nwt28_budget.json / .out
Standard growth of a cold component, because reading B demands it. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, io, json, math, contextlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True; sys.argv = sys.argv[:1]
import numpy as np
from scipy.optimize import brentq, least_squares
from scipy.interpolate import PchipInterpolator
import warnings; warnings.filterwarnings('ignore', message='.*encountered in matmul')   # spurious flags of the Accelerate library
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT = []; BAD = []; RES = dict(lane="NWT28", part="budget")
def P(s=""): print(s, flush=True); OUT.append(str(s))
def control(n, ok, m):
    P(f"  {'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
# ---- the record's halo-model code, read-only, for its spectrum and as a control
SRC = os.path.join(REPO, "campaign_fresh_gravity", "CFG556_halo_model_matter_power", "cfg556_halo_model.py"); s = open(SRC).read()
C = {"__file__": SRC, "__name__": "cfg556_lib"}; exec(compile(s[:s.index("# ------------------------------------------------------------------ NFW, r_ta")], SRC, "exec"), C)
h, NS, OMC, KG = C["h"], C["NS"], C["Om"], C["_KG"]; W8 = C["_W8"]; OBH2 = C["om_b"]
mn = lambda x: np.log1p(x) - x / (1 + x)
def T_eh(k, Om):                                                                       # CFG556's T_eh with Omega_m free (omega_b fixed), k in 1/Mpc
    OB = OBH2 / h ** 2; o, fb = Om * h * h, OB / Om; ss = 44.5 * math.log(9.83 / o) / math.sqrt(1 + 10 * OBH2 ** 0.75); ag = 1 - 0.328 * math.log(431 * o) * fb + 0.38 * math.log(22.3 * o) * fb ** 2
    q = k * (2.7255 / 2.7) ** 2 / (Om * h * (ag + (1 - ag) / (1 + (0.43 * k * ss) ** 4)) * h); L0 = np.log(2 * math.e + 1.8 * q); return L0 / (L0 + (14.2 + 731 / (1 + 62.5 * q)) * q * q)
def T_bbks(k, Om): q = k / (Om * h * h); return np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -0.25
def growth(z, Om):
    E = lambda a: np.sqrt(Om / a ** 3 + 1 - Om); g = lambda a_: E(a_) * np.trapz(1 / (np.linspace(1e-4, a_, 4000) * E(np.linspace(1e-4, a_, 4000))) ** 3, np.linspace(1e-4, a_, 4000)); return g(1 / (1 + z)) / g(1.0)
LM = np.linspace(8.0, 16.2, 411); MM = 10 ** LM; DL = (LM[1] - LM[0]) * math.log(10)      # M_200 mean, Msun/h
def lumps(Om=OMC, s8=0.811, T=T_eh, form="tinker", fsub=0.5, z=0.0, boost=None):
    """(lg M_200c in Msun, dn/dlg M_200c per Mpc^3): hosts plus fsub of all accreted sub-lumps at infall mass"""
    pk = KG ** NS * T(KG * h, Om) ** 2; pk = pk * s8 ** 2 / (np.trapz(pk * W8(KG * 8) ** 2 * KG ** 2, KG) / (2 * math.pi ** 2)) * growth(z, Om) ** 2
    if boost is not None: pk = pk * boost(KG * h) ** 2
    rm = Om * 2.77536627e11; R = (3 * MM / (4 * math.pi * rm)) ** (1 / 3)
    sig = np.array([math.sqrt(np.trapz(pk * W8(np.maximum(r * KG, 1e-6)) ** 2 * KG ** 2, KG) / (2 * math.pi ** 2)) for r in R]); dl = -np.gradient(np.log(sig), LM * math.log(10)); nu = 1.686 / sig
    if form == "tinker":
        al = 10 ** (-(0.75 / math.log10(200 / 75)) ** 1.2); A, a, b = 0.186 * (1 + z) ** -0.14, 1.47 * (1 + z) ** -0.06, 2.57 * (1 + z) ** -al; f = A * ((sig / b) ** -a + 1) * np.exp(-1.19 / sig ** 2)
    elif form == "ST": f = 0.3222 * np.sqrt(2 * 0.707 / math.pi) * nu * (1 + (0.707 * nu ** 2) ** -0.3) * np.exp(-0.707 * nu ** 2 / 2)
    else: f = math.sqrt(2 / math.pi) * nu * np.exp(-nu ** 2 / 2)
    n = f * rm / MM * dl; host = n.copy()                                                    # per ln M, (Mpc/h)^-3
    if fsub: x = MM[:, None] / (0.8 * MM[None, :]); n = n + fsub * np.sum(np.where(x < 1.25, 0.21 * x ** -0.8 * np.exp(-6.283 * np.minimum(x, 2) ** 3), 0) * host[None, :] * DL, axis=1)
    c = 10.14 * (MM / 2e12) ** -0.081 * (1 + z) ** -1.01; omz = Om * (1 + z) ** 3 / (Om * (1 + z) ** 3 + 1 - Om)
    xc = np.array([brentq(lambda x: mn(ci * x) / mn(ci) / x ** 3 - 1 / omz, 0.05, 1.0, xtol=1e-12) for ci in c]); lc = np.log10(MM * mn(c * xc) / mn(c) / h)
    return lc, n * math.log(10) * h ** 3 / np.gradient(lc, LM), host, sig
B = np.arange(6.0, 13.6001, 0.02); DB = 0.02
SMF = {"Baldry12": (10.66, 3.96e-3, -0.35, 0.79e-3, -1.47), "Wright17 (memory, PROVISIONAL)": (10.78, 2.93e-3, -0.62, 0.63e-3, -1.50), "Driver22 (memory, PROVISIONAL)": (10.745, 10 ** -2.437, -0.466, 10 ** -3.201, -1.530)}
def bmf(smf="Baldry12", shift=0.0, num=1.0):
    """baryonic mass function per dex per Mpc^3 on B"""
    ls, p1, a1, p2, a2 = SMF[smf]; l7 = np.arange(5.0, 13.5, 0.005); x = 10 ** (l7 - ls); ph = math.log(10) * np.exp(-x) * (p1 * x ** (a1 + 1) + p2 * x ** (a2 + 1)) * (h / 0.7) ** 3
    lms = l7 + 2 * math.log10(0.7 / h); lb = lms + np.log10(1 + 10 ** (6.63 - 0.69 * lms)) + shift
    return np.interp(B, lb, num * ph / np.gradient(lb, l7), left=0, right=0)
NODE = np.array([9.0, 10.0, 10.75, 11.25, 11.75, 12.25, 12.75, 13.5, 15.0]); BF = (B > 8.8) & (B < 11.65); LF_ = np.arange(9.0, 16.0, 0.01)
def match(L, phi, sc):
    """rank matching with scatter sc (dex) in lg M_b at fixed lump mass: a smooth rising relation f (9 nodes, monotone cubic) whose scattered counts fit the galaxies' (DEPARTURES D1).
    Returns mean lg M_200 at fixed lg M_b (on B), the relation, the largest miss in counts for lg M_b 8.8 to 11.65, and the lump counts above LF_"""
    nf = np.exp(np.interp(LF_, L[0], np.log(np.maximum(L[1], 1e-300)))); Nh = np.cumsum(nf[::-1])[::-1] * 0.01; Nq = np.cumsum(phi[::-1])[::-1] * DB
    f0 = np.interp(np.log(np.interp(NODE, LF_, Nh)), np.log(np.maximum(Nq[::-1], 1e-290)), B[::-1]); lp = np.log(np.maximum(phi, 1e-300)); bb = B[BF][::4]
    fun = lambda p: PchipInterpolator(NODE, np.concatenate([[p[0]], p[0] + np.cumsum(np.exp(p[1:]))]))(LF_)
    def res(p): f = fun(p); m = np.exp(-0.5 * ((bb[:, None] - f[None, :]) / sc) ** 2) @ nf * 0.01 / (sc * math.sqrt(2 * math.pi)); s_ = np.exp(p[1:]) / np.diff(NODE); return np.concatenate([(np.log(np.maximum(m, 1e-300)) - lp[BF][::4]) / 0.03, 0.05 * np.diff(s_)])
    q = least_squares(res, np.concatenate([[f0[0]], np.log(np.maximum(np.diff(f0), 0.05))]), bounds=([-50] + [-9.0] * (len(NODE) - 1), [50] + [3.0] * (len(NODE) - 1)), max_nfev=200); f = fun(q.x); err = float(np.max(np.abs(np.exp(0.03 * res(q.x)[:len(bb)]) - 1)))
    W = nf[None, :] * np.exp(-0.5 * ((B[:, None] - f[None, :]) / sc) ** 2); return (W @ LF_) / np.maximum(W.sum(1), 1e-300), (LF_, f), err, Nh
at = lambda y, l: float(np.interp(l, B, y)); SHOW = (9.5, 10.0, 10.5, 10.75, 11.0, 11.3, 11.5)
def row(nm, y): P(f"  {nm:58s} " + " ".join(f"{10 ** (at(y, l) - l):7.1f}" for l in SHOW)); return [10 ** (at(y, l) - l) for l in SHOW]

P("NWT28 budget. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED"); P("\n== 0. Controls")
L0 = lumps(); control("CFG556's lump counts", np.max(np.abs(np.interp(C["LM"][:320], LM, np.log(L0[2])) - np.log(C["NDLNM"][:320]))) < 5e-3, f"largest difference {np.max(np.abs(np.interp(C['LM'][:320], LM, np.log(L0[2])) - np.log(C['NDLNM'][:320]))):.1e} in ln n")
control("sigma8", abs(np.interp(math.log10(4 * math.pi / 3 * 512 * OMC * 2.77536627e11), LM, L0[3]) - 0.811) < 2e-3, f"{np.interp(math.log10(4 * math.pi / 3 * 512 * OMC * 2.77536627e11), LM, L0[3]):.4f} against 0.811")
P0 = bmf(); y0, rel0, e0, Nh0 = match(L0, P0, 0.2); control("scattered relation returns the galaxy counts", e0 < 0.10, f"largest miss {100 * e0:.1f} per cent for lg M_b 8.8 to 11.65")
mo = lambda M: M * 2 * 0.0351 / ((M / 10 ** 11.59) ** -1.376 + (M / 10 ** 11.59) ** 0.608)
mb_mo = np.array([math.log10(m * (1 + 10 ** (6.63 - 0.69 * math.log10(m)))) for m in mo(10 ** rel0[0])])
d = [float(np.interp(l, B, y0)) - float(np.interp(l, mb_mo, rel0[0])) for l in (10.0, 10.5, 10.75)]; P(f"  information: against the record's own relation (Moster et al. 2013) at lg M_b 10, 10.5, 10.75: " + ", ".join(f"{v:+.2f}" for v in d) + " dex")

P("\n== 1. The law on baryons and the lump counts (NWT26's growth code)")
S26 = os.path.join(HERE, "..", "NWT26_shrinking_reach", "nwt26.py"); t = open(S26).read(); N26 = {"__file__": S26, "__name__": "nwt26_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(t[:t.index('P("\\n== 0. Controls")')], S26, "exec"), N26)
KK = np.geomspace(0.02, 30, 14); LAWCH = {}; il = lambda L: np.interp((11.0, 11.5, 12.0, 12.5, 13.0, 13.5), L[0], np.log(np.cumsum((L[1] * np.gradient(L[0]))[::-1])[::-1]))
for f, xs in (("canonical", (2.93e4, 1.05e4)), ("alt", (2.65e4, 9.5e3))):
    for n, xi in zip((2, 10), xs):
        g = np.array([float(N26["grow"](N26["A0"][f], k, xi, n)["z0"][0]) for k in KK]); L1 = lumps(boost=lambda k: np.interp(np.log(k), np.log(KK), g)); d = np.exp(il(L1) - il(L0)) - 1; LAWCH[f"{f}|n{n}"] = dict(growth=dict(zip(map(lambda v: f"{v:.2f}", KK), g)), dN=d.tolist())
        P(f"  [{f}] n = {n}: clumping of all matter today x " + " ".join(f"{v:.2f}" for v in g[::3]) + f" at k {', '.join(f'{v:.2g}' for v in KK[::3])}; lumps above 10^11 ... 13.5 (steps 0.5): " + " ".join(f"{100 * v:+.0f}" for v in d) + " per cent")
dlaw = max(0.0, max(-min(v["dN"][:5]) for v in LAWCH.values())); sl = max(0.05, dlaw / 2); RES["law_on_counts"] = LAWCH; P(f"  largest fall of the count up to 10^13: {100 * dlaw:.0f} per cent; 1 sigma used {100 * sl:.0f} per cent")

P("\n== 2. M_200 / M_b"); P(f"  {'lg M_b':58s} " + " ".join(f"{l:7.2f}" for l in SHOW)); T = {}
T["a"] = row("(a) counting, 0.2 dex scatter (mean of the logarithm)", y0)
def duffy(M): return 5.71 * (M / (2e12 / 0.7)) ** -0.084
def b_of(l):
    f = lambda lM: lM + math.log10(mn(duffy(10 ** lM) * xta(lM)) / mn(duffy(10 ** lM))) - l - math.log10(60.5)
    return brentq(f, l + 0.5, l + 1.79)
def xta(lM): c = duffy(10 ** lM); return brentq(lambda x: mn(c * x) / mn(c) / x ** 3 - 11.81 * OMC / 200, 1, 50)
yb = np.array([b_of(l) for l in B]); T["b"] = row("(b) PD1's 60.5 M_b inside turnaround, as M_200", yb); yc = B + math.log10(6.41); T["c"] = row("(c) 6.41 M_b", yc)
P("  variants of (a):"); VAR = {}
def var(nm, L=None, phi=None, sc=0.2): y, _, e, _ = match(L0 if L is None else L, P0 if phi is None else phi, sc); VAR[nm] = row(f"  {nm}" + ("" if e < 0.05 else f" (closure {e:.2f})"), y); return y
Lz = lumps(z=0.3); var("Sheth-Tormen lumps", lumps(form="ST")); var("Press-Schechter lumps", lumps(form="PS")); var("NWT26's spectrum (BBKS)", lumps(T=T_bbks)); yn = var("no sub-lumps", lumps(fsub=0)); var("all sub-lumps", lumps(fsub=1.0)); yz = var("lumps of z 0.3", Lz)
for k in list(SMF)[1:]: var(k, phi=bmf(k))
ys = {sc: var(f"scatter {sc}", sc=sc) for sc in (0.1, 0.3, 0.4)}

P("\n== 3. Errors: change of lg M_200 at fixed M_b for a 2 sigma step in the lowering direction"); E = {}; mul = lambda L, q: (L[0], L[1] * q) + tuple(L[2:])
m_ = lambda L=L0, phi=P0, sc=0.2: match(L, phi, sc)[0]
E["lump counts -20 %"] = m_(mul(L0, 0.8)) - y0
cos = {(a, b): lumps(Om=OMC + a, s8=0.811 + b) for a in (-0.02, 0.02) for b in (-0.03, 0.03)}; E["spectrum"] = np.min([m_(v) for v in cos.values()], axis=0) - y0
E["galaxy counts +20 %"] = m_(phi=1.2 * P0) - y0; E["galaxies 0.2 dex heavier"] = m_(phi=bmf(shift=0.2)) - y0; E["scatter 0.3"] = np.minimum(ys[0.3] - y0, 0); E[f"law: lump counts -{200 * sl:.0f} %"] = m_(mul(L0, 1 - 2 * sl)) - y0
E["no sub-lumps"] = np.minimum(yn - y0, 0); E["epoch"] = np.minimum(yz - y0, 0); E["not average galaxies"] = np.full(len(B), -0.30)
for k, v in E.items(): P(f"  {k:58s} " + " ".join(f"{at(v, l):+7.2f}" for l in SHOW))
rss = np.sqrt(np.sum([np.minimum(v, 0) ** 2 for v in E.values()], axis=0)); P(f"  {'root sum of squares':58s} " + " ".join(f"{-at(rss, l):+7.2f}" for l in SHOW))
allm = []
for (a, b) in cos:
    for z in (0.0, 0.3):
        L = lumps(Om=OMC + a, s8=0.811 + b, fsub=0, z=z)
        allm.append(m_(mul(L, 0.8 * (1 - 2 * sl)), bmf(shift=0.2, num=1.2), 0.3)); allm.append(m_(mul(L, 0.8 * (1 - 2 * sl)), bmf(shift=0.2, num=1.2), 0.2))
yl = np.min(allm, axis=0) - 0.30; T["low_unclipped"] = row("LOWEST: everything at 2 sigma together", yl); yl = np.maximum(yl, yc); T["low"] = row("LOWEST, not below the fair share", yl); T["rss"] = row("(a) lowered by the root sum of squares (2 sigma)", y0 - rss)
T["up_rss_1s"] = [10 ** (at(y0, l) - l + at(rss, l) / 2) for l in SHOW]; T["down_rss_1s"] = [10 ** (at(y0, l) - l - at(rss, l) / 2) for l in SHOW]

P("\n== 4. Without any ranking: cold lumps heavier than 6.41 M_b per galaxy heavier than M_b"); Ng = np.cumsum(P0[::-1])[::-1] * DB; EMP = {}
for l in SHOW: r = float(np.exp(np.interp(l + math.log10(6.41), rel0[0], np.log(Nh0)))) / at(Ng, l); EMP[l] = r; P(f"  lg M_b {l}: {r:.1f} lumps per galaxy, so if galaxies sat in 6.41 M_b at least {100 * (1 - 1 / r):.0f} per cent of such lumps hold no such galaxy")
RES.update(show=SHOW, table=T, variants=VAR, errors={k: [at(v, l) for l in SHOW] for k, v in E.items()}, empty=EMP)
def hold(y): r = y - B; r = np.where(B < 9.0, np.interp(9.0, B, r), np.where(B > 12.0, np.interp(12.0, B, r), r)); return (B + r).tolist()
RES["lgMb"] = B.tolist(); RES["lgM200"] = dict(a=hold(y0), low=hold(yl), b=hold(yb), c=yc.tolist(), rss=hold(y0 - rss)); RES["controls_ok"] = not BAD
P(f"\ncontrols: {'ALL PASS' if not BAD else BAD}"); json.dump(RES, open(os.path.join(HERE, "nwt28_budget.json"), "w"), default=float); open(os.path.join(HERE, "nwt28_budget.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
