"""QW8_G2_SCREEN common engine: a two-invariant potential-acceleration screen graded by the record's own graders.

Read-only reuse of the record's committed grader
  closure_2026_12_09/MUT1_lagrangian_mutation_search/mut1_core.py
(the registered reading R: BinsHarness + ArmHarness pooled S4/EXT, pal4, r99, sun_grade, bkey_kinetic_ok)
with one in-process patch: S_member stashes the ambient field `ge` in ctx and dispatches on this lane's
screen dictionaries.  Nothing in closure_*/** or any other lane is written.

The screen multiplies the law's boost exactly as the record's screens do:
    g_obs = g_N + S (g_law - g_N),   S in [0, 1],   g_law = nu(y_N) g_N,  nu = 1/2 + sqrt(1/4 + 1/y_N)
with the two invariants
    y = |Phi_self|/c^2 = G M MSUN / (r c^2)      (dimensionless potential depth, u = log10 y)
    x = g_amb / a0                               (ambient acceleration in footing units, v = log10 x)
and H_w(t) = 1/(1+10^(-t/w)) the frozen logistic in dex.

kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
No network.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import os, sys, math, json, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def _find_repo(d):
    while d != os.path.dirname(d):
        if os.path.isdir(os.path.join(d, "closure_2026_12_09/MUT1_lagrangian_mutation_search")):
            return d
        d = os.path.dirname(d)
    raise RuntimeError("repo root not found above " + HERE)


REPO = _find_repo(HERE)
if os.path.join(REPO, "closure_2026_12_09/MUT1_lagrangian_mutation_search") not in sys.path:
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09/MUT1_lagrangian_mutation_search"))
import mut1_core as M

G, MSUN, AU, PC, KPC = M.G, M.MSUN, M.AU, M.PC, M.KPC
A0 = M.A0
FOOT = M.FOOT
BAND = M.BAND
L95 = M.L95
LMAX = M.LMAX
GE = M.GE
GE_SUN, GE_WB = M.GE_SUN, M.GE_WB
CHI2_LINE = 14.067
PAL4_LINE = 0.02
FLOOR = {"canonical": 21.68, "alt": 22.85}          # pc, D10 native L* at P1 E_mid
LSTAR = 25.0 * PC
CL = 2.99792458e8
C2 = CL * CL
TERMINATION = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
               "adopts nothing; changes no gate word.")

# record objects for the ambient-density family F7 (D10's MW input ledger: M_b 6e10 Msun, Hernquist a = 3 kpc)
MW_MB = 6e10
MW_A = 3 * KPC


# ===================================================================================== the two invariants
def phi_depth(Ms, r):
    """dimensionless potential depth |Phi_self|/c^2 = G M/(r c^2), M in Msun, r in m."""
    return G * np.asarray(Ms, float) * MSUN / (np.asarray(r, float) * C2)


def u_of(Ms, r):
    return np.log10(np.maximum(phi_depth(Ms, r), 1e-300))


def v_of(ge, a0):
    return np.log10(np.maximum(np.asarray(ge, float), 1e-30) / a0)


def Hw(t, w):
    """frozen logistic in dex: 0.5 at t = 0, width w dex."""
    t = np.asarray(t, float)
    with np.errstate(over="ignore"):
        return 1.0 / (1.0 + np.power(10.0, np.clip(-t / w, -300.0, 300.0)))


# ===================================================================================== F7 ambient density
def mw_g(R):
    """Hernquist MW field, g = G M_b/(R+a)^2 (record objects only)."""
    return G * MW_MB * MSUN / (np.asarray(R, float) + MW_A) ** 2


def mw_rho(R):
    R = np.asarray(R, float)
    return MW_MB * MSUN * MW_A / (2 * math.pi * R * (R + MW_A) ** 3)


def R_of_g(ge):
    """invert g = G M_b/(R+a)^2; ge -> 0 gives R -> inf, rho -> 0."""
    ge = np.asarray(ge, float)
    out = np.full(ge.shape, np.inf)
    ok = ge > 0
    out[ok] = np.sqrt(G * MW_MB * MSUN / ge[ok]) - MW_A
    return np.maximum(out, 1e-9)


def L_eff_density(p, ge):
    """L_eff = L0 (rho_8/rho_amb)^alpha with rho_amb the record Hernquist density at R_GC(g_amb).

    L0 is given in pc; the returned length is in metres (the unit of r in the record's contexts).
    """
    rho8 = float(mw_rho(np.array([8 * KPC]))[0])
    R = R_of_g(np.atleast_1d(np.asarray(ge, float)))
    rho = np.where(np.isfinite(R), mw_rho(np.where(np.isfinite(R), R, 1.0)), 0.0)
    with np.errstate(divide="ignore", over="ignore"):
        L = p["L0"] * PC * np.power(rho8 / np.maximum(rho, 1e-300), p["alpha"])
    L = np.where(rho > 0, L, np.inf)
    return L


# ===================================================================================== the screen families
FAMILIES = {
    "F1": dict(par=("u0", "w"), note="PHI-EDGE   S = H_w(u0-u): on where the potential is shallower than u0"),
    "F2": dict(par=("v0", "w"), note="AMB-EDGE   S = H_w(v-v0): on where the ambient field exceeds v0"),
    "F3": dict(par=("u0", "v0", "w"), note="AND        S = H_w(u0-u) H_w(v-v0)"),
    "F4": dict(par=("u0", "v0", "w"), note="OR         S = 1-(1-H_w(u0-u))(1-H_w(v-v0))"),
    "F5": dict(par=("u0", "u1", "w"), note="PHI-BAND   S = H_w(u0-u) H_w(u-u1)"),
    "F6": dict(par=("v0", "u1", "u2", "w"),
               note="NOTCH      S = H_w(v-v0)[H_w(u1-u)+H_w(u-u2)-H_w(u1-u)H_w(u-u2)]"),
    "F7": dict(par=("L0", "alpha"), note="DENSITY    S = H_1(log10(r/L_eff)), L_eff = L0 (rho8/rho_amb)^alpha"),
    "F8": dict(par=("v0", "u2", "w"),
               note="EFE-AND    S = H_w(v0-v) H_w(u-u2): on where the ambient field is LOW and the potential DEEP"),
    "F9": dict(par=("v0", "u1", "u2", "w"),
               note="EFE-NOTCH  S = H_w(v0-v)H_w(u-u2) + H_w(u1-u): EFE-gated deep branch plus an ungated shallow one"),
    # control-only (never scanned, never graded as a candidate): QW5_G8_SHAPE's in-band witness W1
    "RE": dict(par=("c",), note="CONTROL    S = din(r/(c r_e)), r_e = sqrt(G M/g_amb)  (QW5_G8_SHAPE W1)"),
}


def screen(fam, **p):
    return dict(fam=fam, p=dict(p))


def S_of(scr, ctx, a0, ge):
    """the lane's screen value on a context (r, M arrays/scalars); scr is this lane's dict."""
    fam, p = scr["fam"], scr["p"]
    Ms = np.atleast_1d(np.asarray(ctx["M"], float))
    r = np.atleast_1d(np.asarray(ctx["r"], float))
    w = p.get("w", 1.0)
    if fam == "F7":
        L = L_eff_density(p, ge)
        with np.errstate(divide="ignore", invalid="ignore"):
            t = np.log10(np.maximum(r, 1e-300) / np.maximum(L, 1e-300))
        S = Hw(t, 1.0)
        return np.where(np.isfinite(L), S, 0.0)
    u = u_of(Ms, r)
    v = v_of(ge, a0)
    if fam == "F1":
        return Hw(p["u0"] - u, w)
    if fam == "F2":
        return Hw(v - p["v0"], w)
    if fam == "F3":
        return Hw(p["u0"] - u, w) * Hw(v - p["v0"], w)
    if fam == "F4":
        a = Hw(p["u0"] - u, w)
        b = Hw(v - p["v0"], w)
        return 1.0 - (1.0 - a) * (1.0 - b)
    if fam == "F5":
        return Hw(p["u0"] - u, w) * Hw(u - p["u1"], w)
    if fam == "F6":
        a = Hw(p["u1"] - u, w)
        b = Hw(u - p["u2"], w)
        return Hw(v - p["v0"], w) * (a + b - a * b)
    if fam == "RE":
        ge_ = np.broadcast_to(np.asarray(ge, float), np.shape(r))
        ge_ = np.where(np.isfinite(ge_) & (ge_ > 0), ge_, a0)
        re_ = np.sqrt(G * Ms * MSUN / ge_)
        x = np.maximum(r, 1e-300) / (p["c"] * re_)
        return x * x / (1.0 + x * x)
    if fam == "F8":
        return Hw(p["v0"] - v, w) * Hw(u - p["u2"], w)
    if fam == "F9":
        return np.clip(Hw(p["v0"] - v, w) * Hw(u - p["u2"], w) + Hw(p["u1"] - u, w), 0.0, 1.0)
    raise KeyError(fam)


# ===================================================================================== patch mut1_core
_S0 = M.S_member


def S_member(scr, ctx, a0, ge):
    ctx = dict(ctx)
    ctx["ge"] = ge
    if isinstance(scr, dict) and "fam" in scr:
        out = np.clip(np.asarray(S_of(scr, ctx, a0, ge), float), 0.0, 1.0)
        rr = np.shape(np.atleast_1d(np.asarray(ctx["r"], float)))
        return np.asarray(np.broadcast_to(out, rr), float)
    return _S0(scr, ctx, a0, ge)


M.S_member = S_member


def S_eval(scr, ctx, a0, ge):
    """dispatch: this lane's families through S_of, the record's own grammar through mut1_core."""
    if isinstance(scr, dict) and "fam" in scr:
        out = np.clip(np.asarray(S_of(scr, ctx, a0, ge), float), 0.0, 1.0)
        rr = np.shape(np.atleast_1d(np.asarray(ctx["r"], float)))
        return np.asarray(np.broadcast_to(out, rr), float)
    return np.asarray(M.S_member(scr, ctx, a0, ge), float)


# ===================================================================================== the class cells
def pal4_rgrid(foot):
    rlo = (2 * G * 3e4 * MSUN / 1.660e-28) ** (1.0 / 3.0)
    return np.geomspace(min(rlo, L95[foot]) * 0.999, L95[foot], 60)


CLASSES = {}          # built per footing below (x = g_amb/a0 depends on the footing's a0)
for _foot in ("canonical", "alt"):
    _a0 = A0[_foot]
    CLASSES[_foot] = {
        "WB": dict(y=(np.log10(phi_depth(0.5, 30 * 1e3 * AU)), np.log10(phi_depth(2.5, 2 * 1e3 * AU))),
                   x=(math.log10(GE_WB / _a0), math.log10(GE_WB / _a0)),
                   need="partial (S4 in band)"),
        "SUN": dict(y=(np.log10(phi_depth(1.0, 30 * AU)), np.log10(phi_depth(1.0, 0.39 * AU))),
                    x=(math.log10(GE_SUN / _a0), math.log10(GE_SUN / _a0)),
                    need="off (S<=0.02)"),
        "P4": dict(y=(np.log10(phi_depth(3e4, L95[_foot])),
                      np.log10(phi_depth(3e4, (2 * G * 3e4 * MSUN / 1.660e-28) ** (1 / 3.)))),
                   x=(math.log10(GE[_foot]["P4"][0] / _a0), math.log10(GE[_foot]["P4"][1] / _a0)),
                   need="off (S<=0.02)"),
        "SP": dict(y=(np.log10(phi_depth(1e7, LMAX)), np.log10(phi_depth(1e11, LMAX))),
                   x=(math.log10(1e-30 / _a0), math.log10(GE[_foot]["SP"][1] / _a0)),
                   need="on by r<=LMAX"),
        "MW": dict(y=(np.log10(phi_depth(MW_MB, 20 * KPC)), np.log10(phi_depth(MW_MB, 8 * KPC))),
                   x=(math.log10(GE_WB / _a0), math.log10(GE_WB / _a0)),
                   need="on (S>=0.99)"),
    }


# ===================================================================================== checks C1..C7
def band_ok(val, foot):
    lo, hi = BAND[foot]
    return (val is not None) and (lo <= val <= hi)


def pool_S4(scr, foot, a0x, tag=0):
    """mut1_core.g2_grade's own pooled fit, called without the chi2 gate (for controls and distances).

    tag 0 = Arm A's four saved PQ populations (S4); tag 1 = the sixteen EXT draws (EXT).
    """
    A = M.harness("arm")
    a0 = A.A0[foot]
    pops = A.SAVED[foot] if tag == 0 else A.EXT
    vals = []
    for k_, pop in enumerate(pops):
        Sp = M.pair_S(scr, pop, foot, a0x)
        gam = 1.0 + Sp * (A.SPQ[foot].gamma_avg((pop["g_true"] / a0) ** -0.5) - 1.0)
        v = A.vt_custom(pop, np.sqrt(np.maximum(gam, 0.0)))
        vals.append(A.fit(foot, v, pop, np.random.default_rng([20261208, 0 if foot == "canonical" else 1, k_, tag])))
    return float(np.mean(vals))


def c1_g2(scr, foot, a0, full=True, pool_to=25.0):
    """G2: the bins chi2 line, then the pooled S4/EXT only when the bins chi2 is within `pool_to`.

    The pool is a diagnostic for near misses; the PASS test is the record's line, always.
    """
    g2 = M.g2_grade(scr, foot, a0, full=False)
    S4 = EXT = None
    if full and g2["chi2"] <= pool_to:
        S4 = pool_S4(scr, foot, a0, tag=0)
        EXT = pool_S4(scr, foot, a0, tag=1)
    ok = (g2["chi2"] <= CHI2_LINE) and band_ok(S4, foot) and band_ok(EXT, foot)
    return dict(ok=bool(ok), chi2=g2["chi2"], S4=S4, EXT=EXT,
                s4d=M.band_dist(S4, foot) if S4 is not None else 99.0,
                extd=M.band_dist(EXT, foot) if EXT is not None else 99.0)


def c2a_pal4(scr, foot, a0):
    p4 = M.pal4(scr, foot, a0)
    return dict(ok=bool(p4 <= PAL4_LINE), maxS=p4)


def c2b_floor(scr, foot, a0):
    rs = [M.r99(scr, 3e4, ge, a0) / PC for ge in GE[foot]["P4"]]
    return dict(ok=bool(min(rs) >= FLOOR[foot]), r99_pc=rs, floor=FLOOR[foot])


def c3_c4_sun(scr, foot, a0):
    su = M.sun_grade(scr, foot, a0)
    ok3 = bool(su["park"] <= 1.0)
    ok4 = bool(su["worst_planet"] <= 1.0 and su["ppn"] <= 2.3e-5)
    return dict(ok=bool(ok3 and ok4), park=su["park"], worst_planet=su["worst_planet"], ppn=su["ppn"],
                ok_g1=ok3, ok_g3=ok4)


# --- C5 health, re-instantiated for the new key (the record's G8 components applied to S)
_YG = M.YG


def kinetic_ok(a0):
    """record's bkey_kinetic_ok content: 2 I + S Hess W_Q > 0 for S in [0, 1], y in [1e-6, 1e8]."""
    y = _YG
    nu = M.nu_law(y)
    dWdg = 2 * y * (nu - 1)
    d2W = np.gradient(dWdg, y)
    worst = np.inf
    for Sv in np.linspace(0, 1, 21):
        rad = 2 + Sv * d2W
        tra = 2 + Sv * dWdg / y
        worst = min(worst, float(np.min(rad)), float(np.min(tra)))
    return bool(worst > 0), worst


def c5_health(scr, foot, a0):
    msgs = []
    # H1: S in [0,1] over a wide grid of both invariants
    us = np.linspace(-15, -4, 221)
    vs = np.linspace(-8, 2, 201)
    U, V = np.meshgrid(us, vs, indexing="ij")
    # evaluate through the same H_w algebra (no ctx needed): build a fake ctx from y and x
    Ms = np.ones_like(U)
    r = np.ones_like(U)
    yy = np.power(10.0, U)
    r = G * MSUN * Ms / (yy * C2)
    ge = np.power(10.0, V) * a0
    ctx = dict(M=Ms, r=r, T=np.zeros_like(U), g=np.zeros_like(U), rho=np.zeros_like(U))
    S = S_eval(scr, ctx, a0, ge)
    h1 = bool(np.all(S >= -1e-12) and np.all(S <= 1 + 1e-12))
    msgs.append("H1 S in [%.3g, %.3g]" % (float(S.min()), float(S.max())))
    # H2: screened force strictly increasing in the law's own y = g_N/a0 (G8b(i)+(ii))
    yl = _YG
    vv = float(np.mean(np.atleast_1d(v_of(GE[foot]["P4"][0] if foot == "canonical" else GE[foot]["P4"][1], a0))))
    ge_fix = 10.0 ** vv * a0
    ctx2 = dict(M=np.ones_like(yl), r=np.ones_like(yl), T=np.zeros_like(yl), g=np.zeros_like(yl), rho=np.zeros_like(yl))
    # map law-y to a radius through the point-mass field so the same S function applies
    ctx2["r"] = G * MSUN / (yl * a0)
    Sim = np.clip(S_eval(scr, ctx2, a0, ge_fix), 0, 1)
    f = (1.0 + Sim * (M.nu_law(yl) - 1.0)) * yl
    df = np.diff(f)
    h2 = bool(np.all(df > 0))
    msgs.append("H2 min d(f)/dy %.3e" % float(np.min(df)))
    # H3 is printed BESIDE, not gating: the record's own G8 components (G8a kinetic, G8b(i) h' >= 0,
    # G8b(ii) force monotone in y, G8c switch) contain no force-monotonicity-in-r test, and the record's
    # own step screen (form B) would fail it (a step in S produces a jump in g_eff).  Reported as information.
    rr = np.geomspace(1e-3 * AU, 1e6 * PC, 2401)
    h3 = True
    for Ms_, ge_ in ((3e4, GE[foot]["P4"][-1]), (1e7, GE[foot]["SP"][-1]), (1e11, GE[foot]["SP"][-1])):
        gN = G * Ms_ * MSUN / rr ** 2
        yl2 = np.maximum(gN / a0, 1e-30)
        ctx3 = dict(M=np.full_like(rr, Ms_), r=rr, T=np.zeros_like(rr), g=gN, rho=np.zeros_like(rr))
        S3 = np.clip(S_eval(scr, ctx3, a0, ge_), 0, 1)
        geff = gN * (1.0 + S3 * (M.nu_law(yl2) - 1.0))
        if not np.all(np.diff(geff) < 0):
            h3 = False
            msgs.append("H3 non-monotone at M=%.3g ge=%.3g (information)" % (Ms_, ge_))
    msgs.append("H3 caustic-free %s (beside)" % h3)
    h4, worst = kinetic_ok(a0)
    msgs.append("H4 kinetic margin %.3e" % worst)
    # H5: no switch used
    h5 = True
    msgs.append("H5 no switch (single branch)")
    return dict(ok=bool(h1 and h2 and h4 and h5), h1=h1, h2=h2, h3=h3, h4=h4, h5=h5, msg="; ".join(msgs))


def c6a_lengths(scr, foot, a0):
    """G10a's content: the law must be ON inside LMAX for every SPARC mass and both record fields.

    The card parameterises this as label_down(r99); r99 is only meaningful for a monotone screen (it returns
    the FAR edge of a non-monotone one), so the gate is the faithful reading -- min S over r <= LMAX -- and
    r99 and the card's label are printed beside (D4).
    """
    rr = np.geomspace(1e-3 * AU, LMAX, 400)
    worst = 1.0
    for Mg in (1e7, 1e8, 1e9, 1e10, 1e11):
        for ge in GE[foot]["SP"]:
            ctx = dict(M=np.full_like(rr, Mg), r=rr, T=np.zeros_like(rr), g=np.zeros_like(rr), rho=np.zeros_like(rr))
            S = np.clip(np.asarray(np.broadcast_to(S_eval(scr, ctx, a0, ge), rr.shape), float), 0, 1)
            worst = min(worst, float(S.min()))
    lens = [M.r99(scr, Mg, ge, a0) / PC for Mg in (1e7, 1e8, 1e9, 1e10, 1e11) for ge in GE[foot]["SP"]]
    mx = max(lens)
    lab = M.label_down(mx * PC) if np.isfinite(mx) else "k76"
    return dict(ok=bool(worst >= 0.99), minS_inside=worst, max_pc=mx, label=lab,
                word=(M.CW[foot][lab]["G10a"] if np.isfinite(mx) and mx <= LMAX / PC * (1 + 1e-9) else "NOT GRADED"))


def c6b_mw(scr, foot, a0):
    vals = []
    for R in (8 * KPC, 20 * KPC):
        ctx = dict(M=np.array([MW_MB]), r=np.array([R]), T=np.zeros(1), g=np.zeros(1), rho=np.zeros(1))
        vals.append(float(np.atleast_1d(S_eval(scr, ctx, a0, GE_WB))[0]))
    return dict(ok=bool(min(vals) >= 0.99), S=vals)


def c7_sfr1(scr, foot, a0, M_fix=1.5, ge_fix=None):
    """SFR1 D4 operational line: min F^(q) >= 0.5, q in [10,1000], F^ = int S'(x) j0(qx) dx."""
    if ge_fix is None:
        ge_fix = GE_WB
    # find the screen's transition radius at this cell (S = 0.5), if any
    rr = np.geomspace(1e-6 * AU, 1e6 * PC, 20001)
    ctx = dict(M=np.full_like(rr, M_fix), r=rr, T=np.zeros_like(rr), g=np.zeros_like(rr), rho=np.zeros_like(rr))
    S = np.clip(S_eval(scr, ctx, a0, ge_fix), 0, 1)
    if S.max() - S.min() < 1e-12:
        return dict(ok=True, minF=1.0, note="no radial transition: identity filter (F^ = 1)", growth=1.0)
    k = int(np.argmin(np.abs(S - 0.5)))
    rs = float(rr[k])
    x = rr / rs
    # dS/dx by central differences on the log grid
    dS = np.gradient(S, x)
    qs = np.geomspace(10.0, 1000.0, 120)
    j0 = lambda z: np.sinc(z / math.pi)
    _trapz = getattr(np, "trapezoid", None) or np.trapz
    Fq = np.array([_trapz(dS * j0(q * x), x) for q in qs])
    mn = float(Fq.min())
    q100 = float(Fq[np.argmin(np.abs(qs - 100.0))])
    growth = float(1.0 / abs(q100)) if q100 != 0 else float("inf")
    return dict(ok=bool(mn >= 0.5), minF=mn, growth=growth, r_s_pc=rs / PC, q_at_min=float(qs[int(np.argmin(Fq))]),
                note="profile at M=%.4g Msun, g_amb=%.3g m/s^2" % (M_fix, ge_fix))


def card(scr, foot, pool=True):
    """the lane's full verdict for one screen on one footing."""
    a0 = A0[foot]
    out = dict(fam=scr["fam"], p=dict(scr["p"]), foot=foot)
    out["C2a"] = c2a_pal4(scr, foot, a0)
    if out["C2a"]["ok"]:                     # G6 fails -> G10a/G12 plates; but keep the length for reporting
        out["C2b"] = c2b_floor(scr, foot, a0)
    else:
        out["C2b"] = dict(ok=False, r99_pc=[None], floor=FLOOR[foot], skipped=True)
    out["C3C4"] = c3_c4_sun(scr, foot, a0)
    out["C6a"] = c6a_lengths(scr, foot, a0)
    out["C6b"] = c6b_mw(scr, foot, a0)
    out["C5"] = c5_health(scr, foot, a0)
    out["C7"] = c7_sfr1(scr, foot, a0)
    cheap = out["C2a"]["ok"] and out["C3C4"]["ok"] and out["C6a"]["ok"] and out["C6b"]["ok"]
    if cheap or pool:
        out["C1"] = c1_g2(scr, foot, a0, full=pool)
    else:
        out["C1"] = dict(ok=False, chi2=None, S4=None, EXT=None, s4d=99.0, extd=99.0, skipped=True)
    keys = ("C1", "C2a", "C2b", "C3C4", "C5", "C6a", "C6b", "C7")
    out["all_ok"] = all(out[k]["ok"] for k in keys)
    return out


def compact(c):
    return dict(fam=c["fam"], p=c["p"], foot=c["foot"], all_ok=c["all_ok"],
                chi2=c["C1"]["chi2"], S4=c["C1"]["S4"], EXT=c["C1"]["EXT"],
                pal4=c["C2a"]["maxS"], r99P4=c["C2b"]["r99_pc"], park=c["C3C4"]["park"],
                lenSP=c["C6a"]["max_pc"], mwS=c["C6b"]["S"], health=c["C5"]["ok"], minF=c["C7"]["minF"],
                fails=[k for k in ("C1", "C2a", "C2b", "C3C4", "C5", "C6a", "C6b", "C7") if not c[k]["ok"]])
