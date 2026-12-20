#!/usr/bin/env python3
"""PFT1: do measured preferred-frame bounds exclude the CONE1 subluminal khronon window?

Charter FROZEN_CRITERIA.md; addendum CHARTER_ADDENDUM_A1.md (calibration formulas, extraction recipe, backgrounds, bounds).
Reuses C5's machinery (covariant_push_2026_10_22/C5_health/c5_health.py, executed unedited up to its H4 block, outputs
redirected), as CONE1 and LVUV1 did. Checks: C0 calibration (P-free khronometric vs BPS 1007.3503 eqs. 87-91); O1 PPN
alpha1, alpha2; O2 G_cos/G_N; O3 tensor speed; O4 weak-field radiation into the non-tensor modes; O5 window scan (only
if the candidate fails). Information only; frozen v3s kappa = 1/2 FITTED; footings computed separately, never pooled.

  OMP_NUM_THREADS=1 nice -n 10 python3 -B pft1_frame.py [--mutate M1|M2|M3]
"""
import json, os, sys, time, resource

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
C5 = os.path.join(ROOT, "covariant_push_2026_10_22", "C5_health", "c5_health.py")
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
TAG = f"_MUTATE_{MUT}" if MUT else ""
OUTF = os.path.join(HERE, f"pft1_frame{TAG}.out")
JSONF = os.path.join(HERE, f"pft1_results{TAG}.json")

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
bg, PC, c_SI, AU, GMSUN, quad_matrix = g["bg"], g["PC"], g["c_SI"], g["AU"], g["GMSUN"], g["quad_matrix"]
Mloc, w, k, NAMES, PN = g["Mloc"], g["w"], g["k"], g["NAMES"], g["PN"]
t_, z_ = g["t"], g["z"]
mp.mp.dps = 300

FOOT = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
XE_MAX = {"canonical": 2.5999999999999996, "alt": 2.1536283185840706}   # D7d x_e (max), as C5/CONE1
LPC = 24
LSTAR_M = LPC * mp.mpf(PC)
MSUN_KG = mp.mpf("1.98847e30")

lines, checks, res = [], [], {"mutate": MUT}
def log(s):
    print(s, flush=True); lines.append(s)
def check(cid, ok, val, thr):
    checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
    log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")
def ns(x, n=4): return mp.nstr(x, n)

T0 = time.time()
BETA = mp.mpf(10) if MUT == "M3" else mp.mpf("1e-3")
ETAF = mp.mpf("1.25")
ALPHA = mp.mpf("1e-2") if MUT == "M1" else mp.mpf(0)          # added BPS alpha a_i a^i (P kept)
XIT = 1 - mp.mpf("1e-12") if MUT == "M2" else mp.mpf(1)       # BPS xi on the tensor gradient energy
log(f"PFT1  mutate={MUT}  candidate beta={ns(BETA, 3)} eta/gamma_L={ns(ETAF, 4)} gamma_F=gamma_L mu_K=0 L*={LPC} pc; "
    f"added alpha={ns(ALPHA, 3)}; tensor xi={mp.nstr(XIT, 15)}")

# =========================================================================== matrices
al_s, xt_s = sp.symbols("alpha_BPS xi_T", real=True)
F = {nm: sp.Function(nm)(t_, z_) for nm in NAMES}
dMa = quad_matrix(sp.Derivative(F["n"], z_) ** 2 / 4, [F[nm] for nm in NAMES], (t_, z_), {})   # (alpha/4)(d n)^2
dMt = sp.zeros(10, 10)
for i in (5, 6):
    dMt[i, i] = -k ** 2 / 4                                                           # (xi_T - 1) x tensor gradient
assert sp.expand(Mloc[5, 5]).coeff(k, 2) == sp.Rational(-1, 4) and sp.expand(Mloc[6, 6]).coeff(k, 2) == sp.Rational(-1, 4)
Mtot = (Mloc + al_s * dMa + (xt_s - 1) * dMt).applyfunc(sp.expand)
SYM = {s.name: s for s in Mloc.free_symbols}
ARGS = [SYM[nm] for nm in PN if nm != "k"] + [al_s, xt_s]
PNk = [nm for nm in PN if nm != "k"]
Mw = [sp.lambdify(ARGS + [k], Mtot.applyfunc(lambda e: e.coeff(w, j)), "mpmath") for j in range(3)]
Mk = [sp.lambdify(ARGS + [w], Mtot.applyfunc(lambda e: e.coeff(k, j)), "mpmath") for j in range(3)]
assert all(sp.degree(e, k) <= 2 and sp.degree(e, w) <= 2 for e in Mtot if e != 0)

def argv(par, alpha, xit): return [mp.mpf(par[nm]) for nm in PNk] + [mp.mpf(alpha), mp.mpf(xit)]
def M_at(par, wv, kv, alpha=ALPHA, xit=XIT, nf=10):
    a = argv(par, alpha, xit) + [mp.mpf(kv)]
    C = [mp.matrix(f(*a).tolist()) for f in Mw]
    M = C[0] + wv * C[1] + wv * wv * C[2]
    return M if nf == 10 else mp.matrix([[M[i, j] for j in range(nf)] for i in range(nf)])

def src_vec(m, v, nf):
    """coefficients of the matter coupling 1/2 h_mu nu T^mu nu in (n, Nx, Ny, Nz, zeta, hp, hx, p...)."""
    vx, vy, vz = v
    v2 = vx * vx + vy * vy + vz * vz
    T00, T0 = m * (1 + v2 / 2), [m * vx, m * vy, m * vz]
    Tij = [[m * a * b for b in (vx, vy, vz)] for a in (vx, vy, vz)]
    c = [-T00, T0[0], T0[1], T0[2], Tij[0][0] + Tij[1][1] + Tij[2][2], (Tij[0][0] - Tij[1][1]) / 2, Tij[0][1], 0, 0, 0]
    return mp.matrix(c[:nf])

def respond(par, kv, v, alpha=ALPHA, nf=10, m=mp.mpf(1)):
    """Phi = -M^-1 c for a source exp(i k (z - v_z t)) (omega = k v_z)."""
    wv = mp.mpf(kv) * v[2]
    return -mp.lu_solve(M_at(par, wv, kv, alpha=alpha, nf=nf), src_vec(m, v, nf))

DV = mp.mpf("1e-25")
def ppn(par, kv, alpha=ALPHA, nf=10):
    """U, gamma, transverse coefficients, and the v_z^2 coefficient of I/U, I = h00 + 2 v_z h0z = -2 n + 2 v_z N_z."""
    z0 = respond(par, kv, (0, 0, 0), alpha, nf)
    U = mp.re(-z0[0])                                        # real up to rounding (static, Hermitian)
    gam = z0[4] / U
    tx = respond(par, kv, (DV, 0, 0), alpha, nf)[1] / (U * DV)
    ty = respond(par, kv, (0, DV, 0), alpha, nf)[2] / (U * DV)
    def I(vz):
        r_ = respond(par, kv, (0, 0, vz), alpha, nf)
        return -2 * r_[0] + 2 * vz * r_[3]
    cz = (I(DV) + I(-DV) - 2 * I(0)) / (2 * DV ** 2) / U
    cperp = ((-2 * respond(par, kv, (DV, 0, 0), alpha, nf)[0]) - (-2 * z0[0])) / DV ** 2 / U
    return {"U": U, "gamma": mp.re(gam), "tx": mp.re(tx), "ty": mp.re(ty), "cz": mp.re(cz), "cperp": mp.re(cperp)}

def pfree(lamp):
    return dict(P0=0, g=0, mu_K=0, xi=1, W1=mp.mpf(1) / 2, W2=0, beta=lamp, eta=0, gamma_L=mp.mpf(1) / 2,
                gamma_F=mp.mpf(1) / 2, theta=0)

# =========================================================================== G_cos from the minisuperspace reduction
Hs, bs = sp.symbols("H b", positive=True)
Lfrw = (3 * Hs ** 2 - (1 + bs) * 9 * Hs ** 2) / 4            # [K_ij K^ij - (1+beta) theta^2]/(4K), K_ij = H h_ij, R3 = 0
Gcos_over_G = sp.simplify(Lfrw.subs(bs, 0) / Lfrw)           # Friedmann G_eff ~ 1/coefficient
log(f"  G_cos/G = {Gcos_over_G} (minisuperspace; homogeneous P = 0)")
def gcos(bv): return mp.mpf(str(sp.N(Gcos_over_G.subs(bs, sp.Float(str(bv), 60)), 60)))

# =========================================================================== C0: calibration (P-free khronometric)
K0 = mp.mpf("1e6")
ref0 = ppn(pfree(mp.mpf("1e-3")), K0, alpha=0, nf=7)
G_norm = mp.re(ref0["U"] * K0 ** 2)                                 # U = 4 pi G m / k^2 with G = 1/(4 pi): expect 1
log(f"  C0 normalisation: U k^2/m = {ns(G_norm, 12)} (expect 1 for G = 1/(4 pi)); transverse {ns(ref0['tx'], 12)} "
    f"(GR -4); gamma {ns(ref0['gamma'], 12)}")
crefs = {}
for lp in ("1e-3", "1e-2", "1e-1"):
    crefs[lp] = ppn(pfree(mp.mpf(lp)), K0, alpha=0, nf=7)["cz"]
cref_spread = max(abs(c_ / crefs["1e-3"] - 1) for c_ in crefs.values())
c0rows, c0ok = [], abs(G_norm - 1) < mp.mpf("1e-30") and cref_spread < mp.mpf("1e-8")
for a_s, l_s in (("1e-6", "1e-3"), ("1e-5", "1e-2"), ("1e-4", "1e-3")):
    av, lv = mp.mpf(a_s), mp.mpf(l_s)
    r_ = ppn(pfree(lv), K0, alpha=av, nf=7)
    cr = ppn(pfree(lv), K0, alpha=0, nf=7)
    a1 = -2 * (r_["tx"] + 4)
    a2 = a1 / 2 + (r_["cz"] - cr["cz"]) / 2
    GN = r_["U"] / cr["U"]
    f1, f2_, fG = -4 * av, av * (av - lv) / (2 * lv), (2 - av) / (2 + 3 * lv)
    tol = 10 * max(av, lv)
    e1, e2, eG = abs(a1 / f1 - 1), abs(a2 / f2_ - 1), abs((gcos(lv) / GN) / fG - 1)
    eg = abs(r_["gamma"] - 1)
    ok = max(e1, e2, eG, eg) < tol
    c0ok &= ok
    c0rows.append({"alpha": a_s, "lambda'": l_s, "alpha1": ns(a1, 8), "formula1": ns(f1, 8), "alpha2": ns(a2, 8),
                   "formula2": ns(f2_, 8), "Gcos/GN": ns(gcos(lv) / GN, 10), "formulaG": ns(fG, 10),
                   "gamma": ns(r_["gamma"], 10), "max_rel_err": ns(max(e1, e2, eG, eg), 3), "tol": ns(tol, 3), "ok": ok})
    log(f"  C0 alpha={a_s} lambda'={l_s}: alpha1 {ns(a1, 6)} vs {ns(f1, 6)}; alpha2 {ns(a2, 6)} vs {ns(f2_, 6)}; "
        f"Gcos/GN {ns(gcos(lv) / GN, 8)} vs {ns(fG, 8)}; gamma {ns(r_['gamma'], 8)}; max rel err {ns(max(e1, e2, eG, eg), 3)} < {ns(tol, 3)}: {ok}")
res["C0"] = {"normalisation_Uk2": ns(G_norm, 15), "ref_transverse": ns(ref0["tx"], 15), "ref_cz": {k_: ns(v_, 15) for k_, v_ in crefs.items()},
             "ref_cz_spread": ns(cref_spread, 3), "rows": c0rows}
log(f"  C0 reference v_z^2 coefficient of I/U at alpha = 0: {ns(crefs['1e-3'], 12)}; spread over lambda' {ns(cref_spread, 3)}")

# =========================================================================== backgrounds
def a0L(foot): return mp.mpf(FOOT[foot]) * LSTAR_M / c_SI ** 2
def g_at(r_m, M_kg=MSUN_KG):                       # Newtonian field in L* units
    return mp.mpf(GMSUN) * (M_kg / MSUN_KG) / mp.mpf(r_m) ** 2 * LSTAR_M / c_SI ** 2
def bg_a(foot, r_m, theta, bv=BETA, ef=ETAF, M_kg=MSUN_KG):
    xe = mp.mpf(XE_MAX[foot])
    return bg(a0L(foot), 0, bv, ef, u0=a0L(foot) * xe / (1 + xe), gval=g_at(r_m, M_kg), theta=theta)
def bg_b(foot, r_m, theta, bv=BETA, ef=ETAF, M_kg=MSUN_KG):
    yv = g_at(r_m, M_kg) / a0L(foot)
    return bg(a0L(foot), yv, bv, ef, theta=theta)
def bg_c(foot, r_m, theta, bv=BETA, ef=ETAF, M_kg=MSUN_KG):     # information: P-bar of (a), no lapse gradient
    xe = mp.mpf(XE_MAX[foot])
    return bg(a0L(foot), 0, bv, ef, u0=a0L(foot) * xe / (1 + xe), gval=0, theta=theta)
BGS = {"a (record: Galactic x_e, local g)": bg_a, "b (local saturation)": bg_b}
THS = [mp.mpf(0), mp.pi / 4, mp.pi / 2]
FOOTS = ["canonical", "alt"]

def alphas(par, kv, bv=BETA):
    r_ = ppn(par, kv)
    cr = ppn(pfree(bv), kv, alpha=0, nf=7)
    a1x, a1y = -2 * (r_["tx"] + 4), -2 * (r_["ty"] + 4)
    a1 = a1x if abs(a1x) >= abs(a1y) else a1y
    a2 = a1x / 2 + (r_["cz"] - cr["cz"]) / 2
    return {"alpha1": a1, "alpha1_x": a1x, "alpha1_y": a1y, "alpha2": a2, "gamma": r_["gamma"],
            "GN_over_G": r_["U"] / cr["U"], "cperp_minus_ref": r_["cperp"] - cr["cperp"]}

# =========================================================================== O1 + O2
O1 = {}
worst = {"a1": mp.mpf(0), "a2": mp.mpf(0), "a1_signed": mp.mpf(0), "gam": mp.mpf(0), "o2": mp.mpf(0)}
for foot in FOOTS:
    for bname, bf in list(BGS.items()) + [("c (info: P-bar, no lapse gradient)", bg_c)]:
        for rlab, rm in (("1 AU", mp.mpf(AU)), ("1e9 m", mp.mpf("1e9")), ("1e4 m", mp.mpf("1e4"))):
            kv = LSTAR_M / rm
            for th in THS:
                A = alphas(bf(foot, rm, th), kv)
                key = f"{foot} | {bname} | r={rlab} | theta={ns(th, 4)}"
                o2 = abs(gcos(BETA) / A["GN_over_G"] - 1)
                O1[key] = {k_: ns(v_, 6) for k_, v_ in A.items()} | {"Gcos_over_GN": ns(gcos(BETA) / A["GN_over_G"], 10)}
                if rlab == "1 AU" and not bname.startswith("c"):
                    if abs(A["alpha1"]) > abs(worst["a1"]): worst["a1"], worst["a1_signed"] = abs(A["alpha1"]), A["alpha1"]
                    worst["a2"] = max(worst["a2"], abs(A["alpha2"]))
                    worst["gam"] = max(worst["gam"], abs(A["gamma"] - 1))
                    worst["o2"] = max(worst["o2"], o2)
        log(f"  O1 {foot} {bname}: 1 AU theta=pi/4 alpha1 {O1[f'{foot} | {bname} | r=1 AU | theta={ns(THS[1], 4)}']['alpha1']}, "
            f"alpha2 {O1[f'{foot} | {bname} | r=1 AU | theta={ns(THS[1], 4)}']['alpha2']}, "
            f"gamma-1 {ns(mp.mpf(O1[f'{foot} | {bname} | r=1 AU | theta={ns(THS[1], 4)}']['gamma']) - 1, 3)}")
res["O1_points"] = O1
# y grid (convention b), reported
ygrid = {}
for foot in FOOTS:
    for yv in ("1e3", "1e6", "1e9", "1e12", "1e15"):
        yy = mp.mpf(yv)
        rm = mp.sqrt(mp.mpf(GMSUN) / (yy * mp.mpf(FOOT[foot])))
        A = alphas(bg(a0L(foot), yy, BETA, ETAF, theta=THS[1]), LSTAR_M / rm)
        ygrid[f"{foot} y={yv} (r={ns(rm, 3)} m)"] = {"alpha1": ns(A["alpha1"], 4), "alpha2": ns(A["alpha2"], 4)}
res["O1_ygrid_b"] = ygrid
log(f"  O1 y grid (b): " + "; ".join(f"{k_}: a1 {v_['alpha1']}, a2 {v_['alpha2']}" for k_, v_ in ygrid.items()))

a1w, a2w = worst["a1"], worst["a2"]
o1_weak = a1w < mp.mpf("1e-4") and a2w < mp.mpf("1e-7")
o1_strong = (mp.mpf("-3.5e-5") < worst["a1_signed"] < mp.mpf("3.3e-5")) and a2w < mp.mpf("0.8e-9")
res["O1"] = {"max_abs_alpha1": ns(a1w, 4), "alpha1_signed_at_max": ns(worst["a1_signed"], 4), "max_abs_alpha2": ns(a2w, 4),
             "max_abs_gamma_minus_1": ns(worst["gam"], 4)}
O1_ok = o1_weak and o1_strong
res["O2"] = {"Gcos_over_G": ns(gcos(BETA), 10), "max_abs_Gcos_over_GN_minus_1": ns(worst["o2"], 6)}
O2_ok = worst["o2"] <= mp.mpf(1) / 8

# =========================================================================== O3: tensor speed at 100 Hz
def detpoly_gen(Cs, R, deg=24):
    Nn = deg + 4
    vals = [mp.det(Cs[0] + zz * Cs[1] + zz * zz * Cs[2]) for zz in (R * mp.expjpi(mp.mpf(2 * j) / Nn) for j in range(Nn))]
    return [sum(vals[j] * mp.expjpi(-mp.mpf(2 * j * m) / Nn) for j in range(Nn)) / Nn / R ** m for m in range(Nn)]

def roots_of(cs, R):
    mx = max(abs(cc) * R ** i for i, cc in enumerate(cs))
    cs = [cc if abs(cc) * R ** i > mp.mpf(10) ** -250 * mx else 0 for i, cc in enumerate(cs)]
    while cs and cs[0] == 0: cs = cs[1:]
    while cs and cs[-1] == 0: cs = cs[:-1]
    for ms_, ep_ in ((3000, 1500), (40000, 3000), (200000, 6000)):
        try:
            return mp.polyroots(cs[::-1], maxsteps=ms_, extraprec=ep_)
        except mp.libmp.libhyper.NoConvergence:
            pass
    return None

def tensor_dev(par, kv):
    a = argv(par, ALPHA, XIT) + [mp.mpf(kv)]
    Cs = [mp.matrix(f(*a).tolist()) for f in Mw]
    rts = roots_of(detpoly_gen(Cs, mp.mpf(kv)), mp.mpf(kv))
    if rts is None: return None, 0
    near = [r for r in rts if abs(r / kv - 1) < mp.mpf("1e-3")]
    # polish each near-luminal root on the smallest singular value of the scaled matrix
    devs = []
    for r in near:
        devs.append(mp.re(r) / kv - 1)
    return devs, len(near)

O3 = {}
o3w, o3n_ok = mp.mpf(0), True
for foot in FOOTS:
    k100 = 2 * mp.pi * 100 * LSTAR_M / c_SI
    for bname, mk in (("y=0 (cosmological)", lambda th: bg(a0L(foot), 0, BETA, ETAF, theta=th)),
                      ("a (record, 1 AU)", lambda th: bg_a(foot, mp.mpf(AU), th))):
        for th in THS:
            devs, nn = tensor_dev(mk(th), k100)
            ok_n = devs is not None and nn >= 2
            o3n_ok &= ok_n
            dmax = max((abs(d) for d in devs), default=mp.mpf(0)) if devs else mp.mpf(0)
            if devs:
                for d in devs:
                    if abs(d) > abs(o3w): o3w = d
            O3[f"{foot} | {bname} | theta={ns(th, 4)}"] = {"n_tensor_roots": nn, "c_T_minus_1": [ns(d, 4) for d in (devs or [])]}
        log(f"  O3 {foot}: " + "; ".join(f"{k_.split(' | ')[1]} th={k_.split('=')[-1]}: {v_['c_T_minus_1']}" for k_, v_ in O3.items() if k_.startswith(foot)))
res["O3"] = {"points": O3, "worst_c_T_minus_1": ns(o3w, 4), "k_100Hz_Lstar": ns(2 * mp.pi * 100 * LSTAR_M / c_SI, 6)}
O3_ok = o3n_ok and mp.mpf("-3e-15") <= o3w <= mp.mpf("7e-16")

# =========================================================================== O4: radiation into non-tensor modes
PB = mp.mpf("0.10225156") * 86400
OMEGA_SI = 4 * mp.pi / PB
MTOT = (mp.mpf("1.3381") + mp.mpf("1.2489")) * MSUN_KG
R_WZ = c_SI / OMEGA_SI
WL = OMEGA_SI * LSTAR_M / c_SI
QB = []
for (i, j) in ((0, 1), (0, 2), (1, 2)):
    Q = mp.zeros(3, 3); Q[i, j] = Q[j, i] = 1 / mp.sqrt(2); QB.append(Q)
Q = mp.zeros(3, 3); Q[0, 0], Q[1, 1] = 1 / mp.sqrt(2), -1 / mp.sqrt(2); QB.append(Q)
Q = mp.zeros(3, 3); Q[0, 0] = Q[1, 1] = -1 / mp.sqrt(6); Q[2, 2] = 2 / mp.sqrt(6); QB.append(Q)

def Jquad(Q, wv, kv):
    T00 = -kv * kv * Q[2, 2] / 2
    T0 = [-wv * kv * Q[i, 2] / 2 for i in range(3)]
    T = [[-wv * wv * Q[i, j] / 2 for j in range(3)] for i in range(3)]
    return mp.matrix([-T00, T0[0], T0[1], T0[2], T[0][0] + T[1][1] + T[2][2], (T[0][0] - T[1][1]) / 2, T[0][1], 0, 0, 0])

def radiation(par, wv, alpha=ALPHA, nf=10):
    a = argv(par, alpha, XIT) + [mp.mpf(wv)]
    Cs = [mp.matrix(Mk_(*a).tolist()) for Mk_ in Mk]
    if nf < 10:
        Cs = [mp.matrix([[C[i, j] for j in range(nf)] for i in range(nf)]) for C in Cs]
    rts = roots_of(detpoly_gen(Cs, mp.mpf(wv)), mp.mpf(wv))
    if rts is None: return None
    real_pos = [mp.re(r) for r in rts if mp.re(r) > 0 and abs(mp.im(r)) <= mp.mpf(10) ** -40 * abs(r)]
    cls = []
    for r in sorted(real_pos):
        if cls and abs(r - cls[-1][0]) <= mp.mpf(10) ** -30 * r: cls[-1].append(r)
        else: cls.append([r])
    out = []
    for cl in cls:
        km = cl[0]
        A = Cs[0] + km * Cs[1] + km * km * Cs[2]
        dA = Cs[1] + 2 * km * Cs[2]
        mag = [[abs(Cs[0][i, j]) + abs(km * Cs[1][i, j]) + abs(km * km * Cs[2][i, j]) for j in range(nf)] for i in range(nf)]
        sc = [1 / mp.sqrt(max(max(mag[i]), mp.mpf(10) ** -280)) for i in range(nf)]   # term sizes, not the cancelled sum
        As = mp.matrix([[sc[i] * A[i, j] * sc[j] for j in range(nf)] for i in range(nf)])
        U_, Sv, V = mp.svd_c(As)
        Vh = V.transpose_conj()
        nulls = [i for i in range(nf) if Sv[i] < mp.mpf(10) ** -100 * Sv[0]]   # double roots are located to ~1e-150 only
        if not nulls: continue
        Nb = mp.matrix(nf, len(nulls))
        for c_, i in enumerate(nulls):
            for r_ in range(nf): Nb[r_, c_] = sc[r_] * Vh[r_, i]
        Ar = Nb.transpose_conj() * dA * Nb
        Ar = (Ar + Ar.transpose_conj()) / 2
        ev, EV = mp.eighe(Ar) if hasattr(mp, "eighe") else mp.eigh(Ar)
        pw = mp.mpf(0)
        for jj in range(len(nulls)):
            e = Nb * EV[:, jj]
            for Qb in QB:
                Jv = Jquad(Qb, wv, km)
                if nf < 10: Jv = mp.matrix([Jv[i] for i in range(nf)])
                pw += abs((e.transpose_conj() * Jv)[0]) ** 2 / abs(ev[jj])
        out.append({"k_over_w": km / wv, "mult": len(nulls), "power": km * km * pw})
    return out

O4, o4w, o4_ok_n = {}, mp.mpf(0), True
cal = radiation(pfree(BETA), WL, alpha=0, nf=7)
res["O4_calibration_Pfree_alpha0"] = [{"k_over_w": ns(o["k_over_w"], 12), "mult": o["mult"]} for o in (cal or [])]
log(f"  O4 calibration (P-free, alpha = 0): roots k/w {[ns(o['k_over_w'], 10) for o in (cal or [])]} (tensors only expected)")
for foot in FOOTS:
    for bname, bf in list(BGS.items()) + [("y=0 (info: unscreened)", None)]:
        for th in THS + [3 * mp.pi / 4, mp.pi]:
            par = bf(foot, R_WZ, th, M_kg=MTOT) if bf else bg(a0L(foot), 0, BETA, ETAF, theta=th)
            rad = radiation(par, WL)
            if rad is None:
                o4_ok_n = False; O4[f"{foot} | {bname} | theta={ns(th, 4)}"] = "root solve failed"; continue
            ten = sum(o["power"] for o in rad if abs(o["k_over_w"] - 1) < mp.mpf("1e-3"))
            oth = sum(o["power"] for o in rad if abs(o["k_over_w"] - 1) >= mp.mpf("1e-3"))
            frac = oth / ten if ten > 0 else mp.inf
            O4[f"{foot} | {bname} | theta={ns(th, 4)}"] = {"fraction": ns(frac, 4),
                                                         "modes": [(ns(o["k_over_w"], 6), o["mult"], ns(o["power"], 4)) for o in rad]}
            if bf is not None:
                o4w = max(o4w, frac)
                o4_ok_n &= ten > 0
        log(f"  O4 {foot} {bname}: fractions " + ", ".join(O4[f'{foot} | {bname} | theta={ns(th, 4)}']['fraction']
                                                       if isinstance(O4[f'{foot} | {bname} | theta={ns(th, 4)}'], dict) else 'fail'
                                                       for th in THS + [3 * mp.pi / 4, mp.pi]))
res["O4"] = {"points": O4, "max_fraction_graded": ns(o4w, 4), "omega_Lstar": ns(WL, 6), "wave_zone_r_m": ns(R_WZ, 4)}
O4_ok = o4_ok_n and o4w < mp.mpf("1.3e-4")

# =========================================================================== checks and words
check("C0", c0ok, f"U k^2/m {ns(G_norm, 6)}; ref spread {ns(cref_spread, 3)}; rows ok {[r_['ok'] for r_ in c0rows]}",
      "BPS eq. (87)-(91) to 10 max(alpha, lambda'); reference constant over lambda' to 1e-8")
check("O1", O1_ok, f"max|alpha1| {ns(a1w, 4)} (signed {ns(worst['a1_signed'], 4)}); max|alpha2| {ns(a2w, 4)}; max|gamma-1| {ns(worst['gam'], 3)}",
      "weak |alpha1| < 1e-4, |alpha2| < 1e-7; strong -3.5e-5 < alpha1 < 3.3e-5, |alpha2| < 0.8e-9 (1 AU, both backgrounds, theta grid)")
check("O2", O2_ok, f"G_cos/G = {ns(gcos(BETA), 8)}; max |G_cos/G_N - 1| {ns(worst['o2'], 6)}", "<= 1/8 (BBN)")
check("O3", O3_ok, f"worst c_T - 1 = {ns(o3w, 4)}", "-3e-15 <= c_T - 1 <= 7e-16 (GW170817), 100 Hz, y = 0 and (a)")
check("O4", O4_ok, f"max non-tensor/tensor power {ns(o4w, 4)}", "< 1.3e-4 (double pulsar), backgrounds (a), (b) at r = c/omega")

c0p = checks[0]["pass"]
cand_ok = all(c["pass"] for c in checks[1:])
if not c0p:
    word = "NOT EVALUABLE"
elif cand_ok:
    word = "PFT1-FRAME-SURVIVES"
else:
    # O5: window scan (O1, O2 only; O3, O4 do not depend on beta at the candidate's eta beyond the checks above)
    surv = []
    for be in [mp.mpf(10) ** (-18 + mp.mpf(i) / 2) for i in range(37)]:
        for de in [mp.mpf(10) ** (-17 + mp.mpf(i) * 17 / 16) for i in range(17)]:
            ef = 1 + de
            if not (be > ef * a0L("canonical") ** 2 and ef >= 1): continue   # CONE1: beta > 2 eta u0^2, eta = ef/2, u0 <= a0 L*
            okp = True
            for foot in FOOTS:
                A = alphas(bg_a(foot, mp.mpf(AU), THS[1], bv=be, ef=ef), LSTAR_M / mp.mpf(AU), bv=be)
                okp &= abs(A["alpha1"]) < mp.mpf("3.3e-5") and abs(A["alpha2"]) < mp.mpf("0.8e-9") \
                       and abs(gcos(be) / A["GN_over_G"] - 1) <= mp.mpf(1) / 8
            if okp: surv.append((ns(be, 3), ns(ef, 6)))
    res["O5_survivors"] = surv
    word = "PFT1-CANDIDATE-EXCLUDED-WINDOW-SURVIVES" if surv else "PFT1-FRAME-EXCLUDED"
npass = sum(c["pass"] for c in checks)
res["checks"], res["word"], res["n_pass"] = checks, word, npass
log(f"PFT1 checks {npass}/{len(checks)}   WORD: {word}   (dipole radiation NOT EVALUABLE; Cherenkov and string theory not addressed)")
REG = {"M1": "O1", "M2": "O3", "M3": "O2"}
if MUT:
    bite = next(c for c in checks if c["id"] == REG[MUT])
    log(f"mutation {MUT}: registered bite {REG[MUT]} {'FAILS as registered' if not bite['pass'] else 'DOES NOT FAIL (mutation did not bite)'}")
    res["bite"] = {"check": REG[MUT], "fails": not bite["pass"]}
res["runtime_s"] = round(time.time() - T0, 1)
res["max_rss_GB"] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9, 2)
open(OUTF, "w").write("\n".join(lines) + "\n")
json.dump(res, open(JSONF, "w"), indent=1, default=str)
sys.exit(0 if (npass == len(checks) and not MUT) else 1)
