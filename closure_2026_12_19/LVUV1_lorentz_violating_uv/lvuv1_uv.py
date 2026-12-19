#!/usr/bin/env python3
"""LVUV1: does the CONE1 healthy subluminal khronon window survive the UV-completion bounds for Lorentz-violating theories?

Charter FROZEN_CRITERIA.md; addendum CHARTER_ADDENDUM_A1.md (Part P NOT EVALUABLE; R2 inputs). Reuses C5's machinery
(covariant_push_2026_10_22/C5_health/c5_health.py, executed unedited up to its H4 block, outputs redirected), as CONE1 did.
Parts: H1 map onto Blas-Pujolas-Sibiryakov variables; H2 z = 3 power counting; H3 UV-extended dispersion; H4 health of the
extension; R Lambda_HL window. Information only; frozen v3s kappa = 1/2 FITTED; footings computed separately, never pooled.

  OMP_NUM_THREADS=1 nice -n 10 python3 -B lvuv1_uv.py [--mutate M1|M2|M3]
"""
import json, os, sys, time, resource
import multiprocessing as mpr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
C5 = os.path.join(ROOT, "covariant_push_2026_10_22", "C5_health", "c5_health.py")
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
TAG = f"_MUTATE_{MUT}" if MUT else ""
OUTF = os.path.join(HERE, f"lvuv1_uv{TAG}.out")
JSONF = os.path.join(HERE, f"lvuv1_results{TAG}.json")

src = open(C5).read()
src = src[:src.index("# ------------------------------------------------------------------ H4")]
src = src.replace('OUT = os.path.join(HERE, f"c5_health{TAG}.out")', 'OUT = os.devnull')
src = src.replace('JSON = os.path.join(HERE, f"c5_health_results{TAG}.json")', 'JSON = os.devnull')
g = {"__name__": "c5lib", "__file__": C5}
os.environ.pop("C5_MUTATE", None)
_saved = sys.stdout; sys.stdout = open(os.devnull, "w")
exec(compile(src, C5, "exec"), g)
sys.stdout = _saved
mp, sp = g["mp"], g["sp"]
summarize, bg, PC, c_SI, quad_matrix = g["summarize"], g["bg"], g["PC"], g["c_SI"], g["quad_matrix"]
Mloc, w, k, NAMES, PN, FM = g["Mloc"], g["w"], g["k"], g["NAMES"], g["PN"], g["FM"]
t_, z_, eps = g["t"], g["z"], g["eps"]
mp.mp.dps = 700                                   # deep UV: entries and roots span > 200 orders
FOOT = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
LPC = 24
HBARC = mp.mpf("1.97327e-7")                      # eV m
LSTAR_M = LPC * mp.mpf(PC)
EV_TO_L = LSTAR_M / HBARC                         # Lambda[eV] -> Lambda * L*
MPL_RED_EV = mp.mpf("2.435e27")                   # reduced Planck mass (G = 1/(8 pi M^2)), eV

lines, checks, res = [], [], {"mutate": MUT}
def log(s):
    print(s, flush=True); lines.append(s)
def check(cid, ok, val, thr):
    checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
    log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")

T0 = time.time()
BETA, ETAF = mp.mpf("1e-3"), mp.mpf("1.25")
if MUT == "M1": ETAF = -ETAF
log(f"LVUV1  mutate={MUT}  candidate beta={mp.nstr(BETA, 3)} eta/gamma_L={mp.nstr(ETAF, 4)} gamma_F=gamma_L mu_K=0 L*={LPC} pc")

# =========================================================================== H1: map onto BPS variables (symbolic)
Kc, beta, Kij2, th2, R3, a2, lam, xiB, alB, M2 = sp.symbols("K beta KK theta2 R a2 lambda xi_BPS alpha_BPS M_P2", real=True)
L_ours = (R3 + Kij2 - (1 + beta) * th2) / (4 * Kc)                     # khronon sector of A33-covariant (mu_K = 0)
L_bps = M2 / 2 * (Kij2 - lam * th2 + xiB * R3 + alB * a2)             # BPS healthy-Horava IR action per N sqrt h
MAP = {M2: 1 / (2 * Kc), lam: 1 + beta, xiB: 1, alB: 0}
h1_resid = sp.simplify(L_ours - L_bps.subs(MAP))
res["H1"] = {"map": {str(a): str(b) for a, b in MAP.items()}, "residual": str(h1_resid),
             "note": "P sector carried as an extra vector field (record C4: P cannot be integrated into a local lapse operator)"}
H1_ok = h1_resid == 0
log(f"  H1 map: M_P^2 = 1/(2K), lambda = 1 + beta, xi = 1 (tensor speed 1), alpha = 0; residual {h1_resid}")

# =========================================================================== H2: z = 3 power counting
# scaling dimensions in momentum units, [x] = -1, [t] = -3; measure dt d^3x has dimension -6; marginal = 6.
D = {"dt": 3, "dx": 1}
dims = {"h": 0, "N": 0}
dims["N_i"] = D["dt"] - D["dx"]                    # K_ij = (dot h - D N)/N  =>  [N_i] + 1 = 3
dims["P"] = (6 - 2 * D["dt"]) // 2                 # (eta/2) E_i E^i, E ~ dot P  =>  2[P] + 6 = 6
ops = {   # operator: (dimension, sector, quadratic-kinetic?)
    "K_ij K^ij, theta^2": (2 * D["dt"], "khronon/metric", True),
    "R (3-curvature)": (2 * D["dx"], "khronon/metric", False),
    "D_k R_ij D^k R^ij (UV)": (2 * 3 * D["dx"], "khronon/metric", "dim6"),
    "a_i Delta^2 a^i (UV)": (2 * 3 * D["dx"], "lapse", "dim6"),
    "P^i D_i ln N (clock)": (dims["P"] + D["dx"], "P", False),
    "W(u), u = K|P| (incl. |P|^3)": (0 * dims["P"], "P", False),
    "(eta/2) E_i E^i": (2 * (dims["P"] + D["dt"]), "P", True),
    "(D.P)^2, F_ij F^ij": (2 * (dims["P"] + D["dx"]), "P", False),
    "(Delta D.P)^2, (Delta F_ij)^2 (UV)": (2 * (dims["P"] + 3 * D["dx"]), "P", "dim6"),
}
if MUT == "M2":
    ops.pop("(Delta D.P)^2, (Delta F_ij)^2 (UV)")
irrelevant = [o for o, (d_, _, _) in ops.items() if d_ > 6]
sectors_need = {"khronon/metric", "lapse", "P"}
has_dim6 = {sec for o, (d_, sec, kin) in ops.items() if kin == "dim6" and d_ == 6}
missing = sorted(sectors_need - has_dim6)
H2_ok = not irrelevant and not missing
res["H2"] = {"field_dims": dims, "operator_dims": {o: v[0] for o, v in ops.items()}, "irrelevant": irrelevant,
             "sectors_without_marginal_spatial_kinetic_term": missing,
             "W_note": "u = K|P| has dimension 0, so W(u) is relevant for any function, |P|^3 included; power counting "
                       "does not see the non-analyticity of |P|^3 at P = 0 (perturbation theory around P = 0 is non-analytic)"}
log(f"  H2 dims {dims}; irrelevant {irrelevant}; sectors lacking a dimension-6 spatial kinetic term {missing}")

# =========================================================================== H3/H4: UV-extended quadratic matrix
F = {nm: sp.Function(nm)(t_, z_) for nm in NAMES}
Lam, gL_s, gF_s = sp.symbols("Lambda gamma_L gamma_F", positive=True)
Xs = (sp.Symbol("x"), sp.Symbol("y"), z_)
s = sp.Matrix([[2 * F["zeta"] + F["hp"], F["hx"], 0], [F["hx"], 2 * F["zeta"] - F["hp"], 0], [0, 0, 2 * F["zeta"]]])
trs = s.trace()
def d(e, i): return sp.diff(e, Xs[i])
Ric = sp.Matrix(3, 3, lambda i, j: (sum(d(d(s[kk, j], kk), i) + d(d(s[kk, i], kk), j) for kk in range(3))
                                    - sum(d(d(s[i, j], kk), kk) for kk in range(3)) - d(d(trs, i), j)) / 2)
p = [F["px"], F["py"], F["pz"]]
lap = lambda e: sum(d(d(e, i), i) for i in range(3))
divp = sum(d(p[i], i) for i in range(3))
Fij = [[d(p[j], i) - d(p[i], j) for j in range(3)] for i in range(3)]
L_UV = (-sum(d(Ric[i, j], kk) ** 2 for i in range(3) for j in range(3) for kk in range(3)) / 4
        + sum(lap(d(F["n"], i)) ** 2 for i in range(3)) / 4)
if MUT != "M2":
    L_UV += -gL_s / 2 * lap(divp) ** 2 - gF_s / 4 * sum(lap(Fij[i][j]) ** 2 for i in range(3) for j in range(3))
L_UV = sp.expand(L_UV / Lam ** 4)
dM = quad_matrix(L_UV, [F[nm] for nm in NAMES], (t_, z_), {})
assert all(sp.diff(e, w) == 0 for e in dM), "UV terms must be purely spatial"
dM_f = sp.lambdify([k, Lam, gL_s, gF_s], dM, "mpmath")
res["H3_uv_operators"] = ["-(1/4L^4) (d_k R_ij)^2", "+(1/4L^4) (Delta d_i n)^2"] + \
                         ([] if MUT == "M2" else ["-(gamma_L/2L^4)(Delta div p)^2", "-(gamma_F/4L^4)(Delta F_ij)^2"])

def mats_uv(par, kval, lamv):
    a = [mp.mpf(par[nm]) if nm != "k" else mp.mpf(kval) for nm in PN]
    Ms = [mp.matrix(f(*a).tolist()) for f in FM]
    if lamv is not None:
        Ms[0] = Ms[0] + mp.matrix(dM_f(mp.mpf(kval), mp.mpf(lamv), par["gamma_L"], par["gamma_F"]).tolist())
    return Ms

def modes_uv(par, kval, lamv):
    """C5's modes() with the UV block added, the root-circle radius set to the expected root scale, and the Krein
    form evaluated after a diagonal congruence D M D (D > 0 real; v = D v' leaves the sign of r v^dag M' v unchanged)
    so that null vectors stay resolved when entries span > 100 orders."""
    Ms = mats_uv(par, kval, lamv)
    kv = mp.mpf(kval)
    R = kv * (1 + (kv / lamv) ** 2) if lamv is not None else kv
    cs = g["detpoly"](Ms, R)
    mx = max(abs(cc) * R ** i for i, cc in enumerate(cs))
    cs = [cc if abs(cc) * R ** i > mp.mpf(10) ** -600 * mx else 0 for i, cc in enumerate(cs)]
    nz = 0
    while cs and cs[0] == 0: cs, nz = cs[1:], nz + 1
    while cs and cs[-1] == 0: cs = cs[:-1]
    roots = []
    if len(cs) > 1:
        for ms_, ep_ in ((2000, 1200), (40000, 3000), (200000, 6000)):   # repeated roots (u0 = 0) converge slowly
            try:
                roots = mp.polyroots(cs[::-1], maxsteps=ms_, extraprec=ep_); break
            except mp.libmp.libhyper.NoConvergence:
                roots = None
        if roots is None:
            return {"zero_roots": nz, "deg": len(cs) - 1, "roots": [], "Ms": Ms, "failed": True}
    out = []
    for r in roots:
        if mp.re(r) < -mp.mpf(10) ** -60 * abs(r) or (abs(mp.re(r)) <= mp.mpf(10) ** -60 * abs(r) and mp.im(r) < 0):
            continue
        A = Ms[0] + r * Ms[1] + r * r * Ms[2]
        dMw = Ms[1] + 2 * r * Ms[2]
        sc = [1 / mp.sqrt(max(max(abs(A[i, j]) for j in range(10)), mp.mpf(10) ** -600)) for i in range(10)]
        A = mp.matrix([[sc[i] * A[i, j] * sc[j] for j in range(10)] for i in range(10)])
        dMw = mp.matrix([[sc[i] * dMw[i, j] * sc[j] for j in range(10)] for i in range(10)])
        U, Sv, V = mp.svd_c(A)
        Vh = V.transpose_conj()
        nulls = [i for i in range(10) if Sv[i] < mp.mpf(10) ** -200 * Sv[0]]
        kre = [mp.re(r * (Vh[:, i].transpose_conj() * dMw * Vh[:, i])[0]) for i in nulls]
        out.append({"w": r, "w2": r * r, "krein": kre, "nullity": len(nulls)})
    return {"zero_roots": nz, "deg": len(cs) - 1, "roots": out, "Ms": Ms}

def a0L(foot): return mp.mpf(FOOT[foot]) * LPC * PC / c_SI ** 2

# Lambda_HL range (addendum A1)
LAM_LO_EV = HBARC / mp.mpf("38.6e-6")
def lam_hi_ev(dc): return mp.pi * MPL_RED_EV * mp.sqrt(dc)
LAM_HI_EV = lam_hi_ev(mp.mpf("1e-23"))
LAMS = {"lo (lab, 5.11e-3 eV)": LAM_LO_EV * EV_TO_L, "mid (1 MeV)": mp.mpf("1e6") * EV_TO_L, "hi (R2 edge)": LAM_HI_EV * EV_TO_L}
VS = [mp.mpf(0), mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.9"), mp.mpf("0.999")]
THS = [mp.mpf(0), mp.pi / 4, mp.pi / 2]
KLOW = [mp.mpf("2.4e-9")] + [mp.mpf(10) ** e for e in (-5, -1, 3, 6, 12)]
KREL = [mp.mpf("1e-3"), mp.mpf("1e-1"), mp.mpf(1), mp.mpf(10), mp.mpf(100)]
if MUT:
    VS = [VS[0], VS[2], VS[4]]; THS = [THS[0], THS[2]]

def point(task):
    foot, vi, ti, lname = task
    lamv = LAMS[lname]
    v, th = VS[vi], THS[ti]
    y = v / (1 - v)
    par = bg(a0L(foot), y=y, beta_v=BETA, etaf=ETAF, gFf=1, mu=0, theta=th)
    out = {"foot": foot, "vi": vi, "ti": ti, "lam": lname, "k": []}
    for kk in KLOW + [q * lamv for q in KREL]:
        mo = modes_uv(par, kk, lamv)
        if mo.get("failed"):
            out["k"].append({"kL": mp.nstr(kk, 4), "k_over_Lam": mp.nstr(kk / lamv, 3), "n_modes": 0, "zero_roots": 0,
                             "n_unstable": 0, "n_ghost": 0, "max_w2_over_k2": None, "root_solve_failed": True}); continue
        sm = summarize(mo, kk)
        out["k"].append({"kL": mp.nstr(kk, 4), "k_over_Lam": mp.nstr(kk / lamv, 3), "n_modes": sm["n_modes"],
                         "zero_roots": sm["zero_roots"], "n_unstable": sm["n_unstable"], "n_ghost": sm["n_ghost"],
                         "max_w2_over_k2": mp.nstr(max(sm["w2_over_k2"]), 8) if sm["w2_over_k2"] else None})
    # H3a: front speeds at k << Lambda, as CONE1 (k = 1e5, 1e6 L*^-1)
    k1, k2 = mp.mpf(10) ** 5, mp.mpf(10) ** 6
    r1 = sorted(summarize(modes_uv(par, k1, lamv), k1)["w2_over_k2"])
    r2 = sorted(summarize(modes_uv(par, k2, lamv), k2)["w2_over_k2"])
    out["heavy_w2_over_k2_at_1e6"] = mp.nstr(r2[5], 6) if len(r2) > 5 else None
    r1, r2 = r1[:5], r2[:5]
    fv = [(b * k2 ** 2 - a * k1 ** 2) / (k2 ** 2 - k1 ** 2) for a, b in zip(r1, r2)] if len(r1) == len(r2) else None
    gl, et, gf = par["gamma_L"], par["eta"], par["gamma_F"]
    exp_ = sorted([gl * (1 + 4 * et * par["P0"] ** 2) / et, gf / et, gf / et, mp.mpf(1), mp.mpf(1)])
    out["front_dev"] = mp.nstr(max(abs(a / b - 1) for a, b in zip(fv, exp_)), 5) if fv and len(fv) == 5 else "mode count differs"
    return out

tasks = [(f, vi, ti, ln) for f in FOOT for vi in range(len(VS)) for ti in range(len(THS)) for ln in LAMS]
log(f"  grid: {len(tasks)} (footing, u, theta, Lambda) points x {len(KLOW) + len(KREL)} k (+2 for front speeds); dps {mp.mp.dps}")
with mpr.get_context("fork").Pool(6) as pool:
    grid = []
    for i, dd in enumerate(pool.imap_unordered(point, tasks, chunksize=2)):
        grid.append(dd)
        if (i + 1) % 30 == 0: log(f"    {i + 1}/{len(tasks)}  {time.time() - T0:.0f} s")
grid.sort(key=lambda dd: (dd["foot"], dd["lam"], dd["vi"], dd["ti"]))

healthy_by_lam = {}
for ln in LAMS:
    pts = [dd for dd in grid if dd["lam"] == ln]
    bad = [(dd["foot"], dd["vi"], dd["ti"], kd["kL"]) for dd in pts for kd in dd["k"]
           if kd["n_ghost"] or kd["n_unstable"] or kd["zero_roots"] or kd["n_modes"] < 5]
    healthy_by_lam[ln] = {"bad": len(bad), "examples": bad[:4], "n_modes": sorted({kd["n_modes"] for dd in pts for kd in dd["k"]})}
res["H4_by_Lambda"] = healthy_by_lam
devs = [mp.mpf(dd["front_dev"]) for dd in grid if dd["front_dev"] != "mode count differs"]
nd = sum(1 for dd in grid if dd["front_dev"] == "mode count differs")
h3a_dev = max(devs) if devs else mp.mpf("inf")
uvspeed = {ln: max(mp.mpf(kd["max_w2_over_k2"]) for dd in grid if dd["lam"] == ln for kd in dd["k"]
                   if kd["k_over_Lam"] == "100.0" and kd["max_w2_over_k2"]) for ln in LAMS}
res["H3c_max_w2_over_k2_at_k=100Lambda"] = {ln: mp.nstr(v_, 6) for ln, v_ in uvspeed.items()}
log(f"  H4 by Lambda: { {ln: v_['bad'] for ln, v_ in healthy_by_lam.items()} } bad (point,k); modes "
    f"{ {ln: v_['n_modes'] for ln, v_ in healthy_by_lam.items()} }")
log(f"  H3a max front-speed deviation at k << Lambda: {mp.nstr(h3a_dev, 4)} ({nd} points with a different mode count)")
log(f"  H3c max omega^2/k^2 at k = 100 Lambda: {res['H3c_max_w2_over_k2_at_k=100Lambda']}")

# H3b: static block change at galactic and Solar System radii (lowest Lambda = largest effect)
M0 = Mloc.applyfunc(lambda e: sp.expand(e).coeff(w, 0))
M0_f = sp.lambdify([g["SYM"][nm] for nm in PN], M0, "mpmath")
h3b = {}
lam_lo = LAMS["lo (lab, 5.11e-3 eV)"]
for foot in FOOT:
    par = bg(a0L(foot), y=1, beta_v=BETA, etaf=ETAF, gFf=1, mu=0, theta=mp.mpf("0.3"))
    for rname, r_m in (("1 AU", mp.mpf("1.495978707e11")), ("1 kpc", 1000 * mp.mpf(PC)), ("24 pc", 24 * mp.mpf(PC))):
        kk = LSTAR_M / r_m
        A0 = mp.matrix(M0_f(*[mp.mpf(par[nm]) if nm != "k" else kk for nm in PN]).tolist())
        B0 = mp.matrix(dM_f(kk, lam_lo, par["gamma_L"], par["gamma_F"]).tolist())
        rel = max((abs(B0[i, j]) / abs(A0[i, j]) for i in range(10) for j in range(10) if abs(A0[i, j]) > 0 and B0[i, j] != 0),
                  default=mp.mpf(0))
        orphan = [(NAMES[i], NAMES[j]) for i in range(10) for j in range(10) if B0[i, j] != 0 and A0[i, j] == 0]
        h3b[f"{foot} {rname}"] = {"max_rel_change": mp.nstr(rel, 4), "bound_(r Lambda)^-2": mp.nstr((kk / lam_lo) ** 2, 4),
                                  "entries_new_in_static_block": orphan, "ok": bool(rel < (kk / lam_lo) ** 2)}
res["H3b"] = h3b
H3b_ok = all(v_["ok"] for v_ in h3b.values())
log(f"  H3b static change (Lambda = lab lower end): " + "; ".join(f"{k_}: {v_['max_rel_change']} vs {v_['bound_(r Lambda)^-2']}"
                                                                  for k_, v_ in h3b.items()))

# =========================================================================== H4x: exact Minkowski scalar block (cross-check)
def to_mpc(z):                                       # Hermitian block: off-diagonal entries are complex (i k couplings)
    zn = sp.N(z, 400)
    return mp.mpc(mp.mpf(str(sp.re(zn))), mp.mpf(str(sp.im(zn))))
def exact_scalar(sgn, kv, LamE):
    SY = g["SYM"]
    base = {SY["P0"]: 0, SY["g"]: 0, SY["mu_K"]: 0, SY["xi"]: 1, SY["W1"]: sp.Rational(1, 2), SY["W2"]: 0, SY["theta"]: 0,
            SY["beta"]: sp.Rational(1, 1000), SY["eta"]: (-1 if MUT == "M1" else 1) * sp.Rational(5, 8),
            SY["gamma_L"]: sp.Rational(1, 2), SY["gamma_F"]: sp.Rational(1, 2)}
    idx = [NAMES.index(n_) for n_ in ("n", "Nz", "zeta", "pz")]
    dMn = dM.subs({gL_s: sp.Rational(1, 2), gF_s: sp.Rational(1, 2)})
    Mb = sp.Matrix(4, 4, lambda a, b: (Mloc[idx[a], idx[b]] + dMn[idx[a], idx[b]] * (sgn if idx[a] == idx[b] == 0 else 1)).subs(base))
    Mk = Mb.subs({k: kv, Lam: LamE}).applyfunc(sp.expand)
    Wv = sp.Symbol("W")
    pW = sp.Poly(sp.expand(Mk.det(method="berkowitz")).subs(w, sp.sqrt(Wv)), Wv)
    out = []
    for W0 in sp.roots(pW, Wv):
        W0n = sp.N(W0, 400)
        if not (sp.im(W0n) == 0 and W0n > 0):
            out.append({"w2_over_k2": str(sp.N(W0n / kv ** 2, 6)), "status": "UNSTABLE (w^2 < 0 or complex)"}); continue
        r = sp.sqrt(W0n)
        A = mp.matrix([[to_mpc(Mk[i, j].subs(w, r)) for j in range(4)] for i in range(4)])
        dA = mp.matrix([[to_mpc(sp.diff(Mk[i, j], w).subs(w, r)) for j in range(4)] for i in range(4)])
        sc = [1 / mp.sqrt(max(abs(A[i, j]) for j in range(4))) for i in range(4)]
        A = mp.matrix([[sc[i] * A[i, j] * sc[j] for j in range(4)] for i in range(4)])
        dA = mp.matrix([[sc[i] * dA[i, j] * sc[j] for j in range(4)] for i in range(4)])
        U, Sv, V = mp.svd_c(A); v = V.transpose_conj()[:, 3]
        kre = mp.re(mp.mpf(str(r)) * (v.transpose_conj() * dA * v)[0])
        out.append({"w2_over_k2": str(sp.N(W0n / kv ** 2, 6)), "krein_sign": int(mp.sign(kre)), "null_ratio": mp.nstr(Sv[3] / Sv[0], 3)})
    return out
ex = {}
LamE = sp.Integer(10) ** 30
for sgn in ((1, -1) if MUT != "M2" else (0,)):
    for kv in (sp.Rational(1, 10 ** 5), sp.Integer(10) ** 3, sp.Integer(10) ** 12, sp.Integer(10) ** 27, LamE, 100 * LamE):
        ex[f"sgn{sgn:+d} kL=10^{int(sp.log(kv, 10))}"] = exact_scalar(sgn, kv, LamE)
res["H4x_exact_minkowski_scalar_block"] = ex
exact_bps_ok = all(("krein_sign" in q and q["krein_sign"] > 0) for kk_, v_ in ex.items() if kk_.startswith("sgn+1") for q in v_)
exact_flip_unstable = any(q.get("status", "").startswith("UNSTABLE") for kk_, v_ in ex.items() if kk_.startswith("sgn-1") for q in v_)
log(f"  H4x exact Minkowski scalar block (Lambda L* = 1e30): BPS-sign lapse operator all Krein > 0: {exact_bps_ok}; "
    f"flipped sign has an unstable root: {exact_flip_unstable}")

# =========================================================================== R: Lambda_HL window
def dc_of(lam_ev):
    if MUT == "M3":                                   # direct, unsuppressed dimension-4 LV coupling to matter
        return 1 / (16 * mp.pi ** 2)
    return lam_ev ** 2 / (mp.pi ** 2 * MPL_RED_EV ** 2)   # Pospelov-Shang eq. (5)
def window(dcmax):
    lo, hi = LAM_LO_EV, (lam_hi_ev(dcmax) if MUT != "M3" else (LAM_LO_EV if dc_of(LAM_LO_EV) < dcmax else LAM_LO_EV / 10))
    return lo, hi
h4_ok_lams = [ln for ln, v_ in healthy_by_lam.items() if v_["bad"] == 0]
h4_ev = [LAMS[ln] / EV_TO_L for ln in h4_ok_lams]
lo, hi = window(mp.mpf("1e-23"))
inter = [x for x in h4_ev if lo <= x * (1 + mp.mpf("1e-12")) and x <= hi * (1 + mp.mpf("1e-12"))] if hi > lo else []
lo20, hi20 = window(mp.mpf("1e-20"))
res["R"] = {"R1": "frozen theory: matter couples to the metric only; khronon/P reach matter only through M_pl-suppressed "
                  "graviton exchange, so the Pospelov-Shang suppression applies" if MUT != "M3" else
                  "MUTATION M3: direct dimension-4 LV coupling of P to matter, dc ~ 1/(16 pi^2)",
            "Lambda_lo_eV": mp.nstr(lo, 5), "Lambda_hi_eV_at_1e-23": mp.nstr(hi, 5), "Lambda_hi_eV_at_1e-20 (info)": mp.nstr(hi20, 5),
            "decades_open_1e-23": mp.nstr(mp.log10(hi / lo), 4) if hi > lo else "empty",
            "H4_healthy_Lambdas_eV": [mp.nstr(x, 4) for x in h4_ev], "intersection_eV": [mp.nstr(x, 4) for x in inter],
            "sqrt(beta) M_pl (info)": mp.nstr(mp.sqrt(BETA) * MPL_RED_EV, 4),
            "dc_at_Lambda_hi": mp.nstr(dc_of(hi), 4)}
R_ok = hi > lo and len(inter) > 0
log(f"  R: Lambda_HL in [{mp.nstr(lo, 4)} eV, {mp.nstr(hi, 4)} eV] at |dc| < 1e-23 ({res['R']['decades_open_1e-23']} decades); "
    f"at 1e-20: up to {mp.nstr(hi20, 4)} eV; H4-healthy tested values inside: {len(inter)}")

# =========================================================================== P and S (fixed by addendum / literature)
res["P"] = "NOT EVALUABLE (addendum A1): GM need a linear free dispersion and a finite UV c_max <= c_pi; CJS need a Lorentz-invariant CFT UV"
res["S"] = "NOT EVALUABLE: no derivation of khronometric / Horava IR gravity from a 3+1 string compactification found; " \
           "Janiszewski-Karch (PRL 110 081601) obtain Horava gravity as the holographic DUAL of non-relativistic field theories"

# =========================================================================== checks and word
check("H1", H1_ok, f"residual {h1_resid}", "exact map onto BPS variables (residual 0)")
check("H2", H2_ok, f"irrelevant {irrelevant}; sectors without a dimension-6 spatial kinetic term {missing}",
      "no irrelevant operator AND every sector has a marginal (dimension-6) spatial kinetic term")
check("H3a", h3a_dev < mp.mpf("1e-6") and nd == 0, f"max rel dev {mp.nstr(h3a_dev, 4)}; mode-count mismatches {nd}",
      "CONE1 front speeds reproduced at k << Lambda to rel 1e-6")
check("H3b", H3b_ok, "; ".join(f"{k_} {v_['max_rel_change']}" for k_, v_ in h3b.items()), "static change < (r Lambda)^-2")
check("H4", len(h4_ok_lams) > 0 and (MUT == "M2" or exact_bps_ok), f"healthy (no ghost, no gradient instability, no omega=0 root, >= 5 modes) at "
      f"{h4_ok_lams}", "healthy for some Lambda_HL, k up to 100 Lambda, on the grid")
check("R2", R_ok, f"window [{mp.nstr(lo, 4)}, {mp.nstr(hi, 4)}] eV; healthy tested values inside {len(inter)}",
      "non-empty intersection with the H4 range")
gd = {c["id"]: c["pass"] for c in checks}
if not gd["H1"]: word = "NOT EVALUABLE"
elif gd["H4"] and gd["R2"] and gd["H2"]: word = "LVUV1-NO-OBSTRUCTION-FOUND"
else: word = "LVUV1-OBSTRUCTED"
npass = sum(gd.values())
res.update(checks=checks, n_pass=npass, word=word, runtime_s=time.time() - T0, grid=grid,
           max_rss_GB=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9)
log(f"LVUV1 checks {npass}/{len(checks)}   WORD: {word}   (Part P NOT EVALUABLE; Part S NOT EVALUABLE)")
BITE = {"M1": "H4", "M2": "H2", "M3": "R2"}
if MUT:
    bit = not gd[BITE[MUT]]
    log(f"mutation {MUT}: registered bite {BITE[MUT]} {'FAILS as registered' if bit else 'DID NOT FAIL'}")
    res["mutation_bites"] = bit
open(OUTF, "w").write("\n".join(lines) + "\n")
json.dump(res, open(JSONF, "w"), indent=1, default=str)
sys.exit(0 if (npass == len(checks) and not MUT) else 1)
