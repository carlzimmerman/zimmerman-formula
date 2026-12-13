"""QW5_G8_SHAPE common engine.

Read-only reuse of the record's own committed grader:
  closure_2026_12_09/MUT1_lagrangian_mutation_search/mut1_core.py  (registered reading R)
with FXG2's three in-process patches (the `ge` stash, the RE key, the `din` shape), extended here with
the two extra length keys this lane needs (the soft/hard cap at L*) and the lane's own shape registry.

Nothing in closure_*/** is written.  No network.  Numbers come only from this engine.
kappa = 1/2, 5.41 and L* FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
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
    raise RuntimeError("repo root (the directory holding closure_2026_12_09/) not found above " + HERE)
REPO = _find_repo(HERE)
LANE = "QW5_G8_SHAPE"
WAVE = "qwen_4_push wave 2026-12-12"
TERMINATION = (WAVE + "; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
               "adopts nothing; changes no gate word.")

if os.path.join(REPO, "closure_2026_12_09/MUT1_lagrangian_mutation_search") not in sys.path:
    sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09/MUT1_lagrangian_mutation_search"))
import mut1_core as M

G, MSUN, AU, PC, KPC = M.G, M.MSUN, M.AU, M.PC, M.KPC
FOOT = M.FOOT
A0 = M.A0
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}      # FREEZE.md row G2
FLOOR = {"canonical": 21.68, "alt": 22.85}                            # pc, D10 native L* floor
LSTAR = 25.0 * PC                                                     # form B's own screen, FITTED
CHI2_LINE = 14.067
PAL4_LINE = 0.02
LMAX = M.LMAX
STEP25 = dict(M.factor("B", "step", L=LSTAR))

# ===================================================================================== the shape registry
def _ss3(t):  t = np.clip(t, 0.0, 1.0); return 3 * t * t - 2 * t ** 3
def _ss5(u):  u = np.clip(u, 0.0, 1.0); return 6 * u ** 5 - 15 * u ** 4 + 10 * u ** 3

def step_h(x):
    x = np.asarray(x, float); return (x >= 1.0).astype(float)
def gk_h(x):
    x = np.asarray(x, float)
    with np.errstate(over="ignore"): return 1.0 - np.exp(-0.5 * np.minimum(x * x, 1e300))
def din_h(x):
    x = np.asarray(x, float); return x * x / (1.0 + x * x)
def mu_h(x):
    x = np.asarray(x, float); return x / (1.0 + x)
def erf_h(x):
    x = np.asarray(x, float)
    lx = np.log(np.maximum(x, 1e-300))
    return 0.5 * (1.0 + np.vectorize(math.erf)(lx))
def atan_h(x):
    x = np.asarray(x, float); return (2.0 / math.pi) * np.arctan(x)
def css01_h(x):
    x = np.asarray(x, float); return _ss3(x)
def ss231_h(x):
    x = np.asarray(x, float); return _ss3(3.0 * x - 2.0)
def ss3_h(x):
    x = np.asarray(x, float); return _ss3(x - 0.5)
def ss5_h(x):
    x = np.asarray(x, float); return _ss5(x - 0.5)
def css12_h(x):
    x = np.asarray(x, float); return _ss3(x - 1.0)
def cedge_h(x):
    x = np.asarray(x, float)
    with np.errstate(divide="ignore"):
        return np.where(x > 0, np.exp(-1.0 / np.maximum(x, 1e-300)), 0.0)
def qp_h(x):
    x = np.asarray(x, float)
    return np.where(x <= 1.0, 0.5 * x * x, 1.0 - 0.5 * np.exp(-2.0 * (x - 1.0)))
def qd_h(x):
    x = np.asarray(x, float)
    return np.where(x <= 1.0, x * x / (1.0 + x * x), 1.0 - 0.5 * np.exp(-(x - 1.0)))

# exact first derivatives (the shell profile), used by G8b and the SFR1 transfer function
def step_d(x):  raise ValueError("step is a delta shell: handled analytically")
def gk_d(x):
    x = np.asarray(x, float); return x * np.exp(-0.5 * np.minimum(x * x, 1e300))
def din_d(x):
    x = np.asarray(x, float); return 2.0 * x / (1.0 + x * x) ** 2
def mu_d(x):
    x = np.asarray(x, float); return 1.0 / (1.0 + x) ** 2
def erf_d(x):
    x = np.asarray(x, float); lx = np.log(np.maximum(x, 1e-300))
    return (2.0 / math.sqrt(math.pi)) * np.exp(-lx * lx) / np.maximum(x, 1e-300)
def atan_d(x):
    x = np.asarray(x, float); return 2.0 / (math.pi * (1.0 + x * x))
def css01_d(x):
    x = np.asarray(x, float); t = np.clip(x, 0.0, 1.0)
    return np.where((x >= 0) & (x <= 1), 6.0 * t * (1.0 - t), 0.0)
def ss231_d(x):
    x = np.asarray(x, float); t = np.clip(3.0 * x - 2.0, 0.0, 1.0)
    return np.where((x >= 2.0 / 3.0) & (x <= 1.0), 6.0 * t * (1.0 - t) * 3.0, 0.0)
def ss3_d(x):
    x = np.asarray(x, float); t = np.clip(x - 0.5, 0.0, 1.0)
    return np.where((x >= 0.5) & (x <= 1.5), 6.0 * t * (1.0 - t), 0.0)
def ss5_d(x):
    x = np.asarray(x, float); u = np.clip(x - 0.5, 0.0, 1.0)
    return np.where((x >= 0.5) & (x <= 1.5), 30.0 * u ** 2 * (1.0 - u) ** 2, 0.0)
def css12_d(x):
    x = np.asarray(x, float); t = np.clip(x - 1.0, 0.0, 1.0)
    return np.where((x >= 1.0) & (x <= 2.0), 6.0 * t * (1.0 - t), 0.0)
def cedge_d(x):
    x = np.asarray(x, float)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        return np.where(x > 0, np.exp(-1.0 / np.maximum(x, 1e-300)) / np.maximum(x, 1e-300) ** 2, 0.0)
def qp_d(x):
    x = np.asarray(x, float)
    return np.where(x <= 1.0, np.minimum(x, 1.0), np.exp(-2.0 * (x - 1.0)))
def qd_d(x):
    x = np.asarray(x, float)
    return np.where(x <= 1.0, 2.0 * x / (1.0 + x * x) ** 2, 0.5 * np.exp(-(x - 1.0)))

SHAPES = {
    "step":  dict(h=step_h,  d=None,      x_lo=1.0,     x_hi=1.0, fam="A smooth monotone",
                  note="Theta(x>=1); the record's own screen shape; FXG2 N-RE-step"),
    "gk":    dict(h=gk_h,    d=gk_d,      x_lo=0.0,     x_hi=math.inf, fam="A smooth monotone",
                  note="1-exp(-x^2/2); FXG2 N-RE-gk"),
    "din":   dict(h=din_h,   d=din_d,     x_lo=0.0,     x_hi=math.inf, fam="A smooth monotone",
                  note="x^2/(1+x^2) = (1/2)(1+tanh ln x); FXG2 N-RE-din"),
    "mu":    dict(h=mu_h,    d=mu_d,      x_lo=0.0,     x_hi=math.inf, fam="A smooth monotone",
                  note="x/(1+x); the record's own interpolating function mu = x/(1+x) (F = simple)"),
    "erf":   dict(h=erf_h,   d=erf_d,     x_lo=0.0,     x_hi=math.inf, fam="A smooth monotone",
                  note="(1/2)(1+erf(ln x)); Gaussian-smoothed step in log radius, unit log width"),
    "atan":  dict(h=atan_h,  d=atan_d,    x_lo=0.0,     x_hi=math.inf, fam="A smooth monotone",
                  note="(2/pi) arctan x"),
    "css01": dict(h=css01_h, d=css01_d,   x_lo=0.0,     x_hi=1.0, fam="B compact support",
                  note="cubic smoothstep on [0,1]; exactly 1 at x=1"),
    "ss231": dict(h=ss231_h, d=ss231_d,   x_lo=2/3,     x_hi=1.0, fam="B compact support",
                  note="cubic smoothstep on [2/3,1]; exactly 1 at x=1"),
    "ss3":   dict(h=ss3_h,   d=ss3_d,     x_lo=0.5,     x_hi=1.5, fam="B compact support",
                  note="cubic smoothstep (C^1) on [1/2,3/2]"),
    "ss5":   dict(h=ss5_h,   d=ss5_d,     x_lo=0.5,     x_hi=1.5, fam="B compact support",
                  note="quintic smoothstep (C^2) on [1/2,3/2]"),
    "css12": dict(h=css12_h, d=css12_d,   x_lo=1.0,     x_hi=2.0, fam="B compact support",
                  note="cubic smoothstep (C^1) on [1,2]"),
    "cedge": dict(h=cedge_h, d=cedge_d,   x_lo=0.0,     x_hi=math.inf, fam="B compact support",
                  note="exp(-1/x); C^inf, flat at 0; MUT1's cedge with m = 1"),
    "qp":    dict(h=qp_h,    d=qp_d,      x_lo=0.0,     x_hi=math.inf, fam="C two-piece C^1",
                  note="x^2/2 below 1; 1-(1/2)exp(-2(x-1)) above; value 1/2 and slope 1 at 1"),
    "qd":    dict(h=qd_h,    d=qd_d,      x_lo=0.0,     x_hi=math.inf, fam="C two-piece C^1",
                  note="x^2/(1+x^2) below 1; 1-(1/2)exp(-(x-1)) above; value 1/2 and slope 1/2 at 1"),
}
CGRID = (0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0)     # frozen in FROZEN_CRITERIA 3.3

def h_shape(shape, x, f):
    if shape not in SHAPES:
        raise KeyError("shape %r not in this lane's frozen registry" % (shape,))
    return np.clip(SHAPES[shape]["h"](x), 0.0, 1.0)

# ===================================================================================== the patches
_S0, _key0, _h0, _health0 = M.S_member, M.key_x, M.h_shape, M.health

def S_member(scr, ctx, a0, ge):
    ctx = dict(ctx); ctx["ge"] = ge
    return _S0(scr, ctx, a0, ge)

def ell_of(c, re_, klass):
    """the length the shape is keyed to.  klass I/II: c*r_e.  III: soft (or hard) minimum with L*."""
    if klass in ("I", "II"):
        return c * re_
    if klass == "III":
        return c * re_ * LSTAR / (c * re_ + LSTAR)
    if klass == "IIIh":
        return np.minimum(c * re_, LSTAR)
    raise ValueError(klass)

def key_x(f, ctx, a0):
    if f["key"] != "RE":
        return _key0(f, ctx, a0)
    ge = ctx.get("ge", None)
    ge = np.asarray(a0 if ge is None else ge, float)
    ge = np.where(np.isfinite(ge) & (ge > 0), ge, a0)
    with np.errstate(all="ignore"):
        M_ = np.asarray(ctx["M"], float)
        re_ = np.sqrt(G * M_ * MSUN / ge)
        ell = ell_of(f.get("c", 1.0), re_, f.get("klass", "I"))
        return np.asarray(ctx["r"], float) / ell

def health(g, foot, a0x):
    ok, prov, why = _health0(g, foot, a0x)
    if not ok:
        return ok, prov, why
    for f in M.all_factors(g["scr"]):
        if f["key"] == "RE":
            ok2, msg = M.bkey_kinetic_ok([f], a0x)
            if not ok2:
                return False, False, "RE key: " + msg
    return ok, prov, why

M.S_member, M.key_x, M.h_shape, M.health = S_member, key_x, h_shape, health

# ===================================================================================== members
def factor(shape, c=1.0, klass="I"):
    return dict(key="RE", shape=shape, c=float(c), klass=klass)

def member(shape, c=1.0, klass="I", foot="canonical"):
    hi = [factor(shape, c, klass)]
    if klass == "II":
        return M.member(scr=M.single(*hi))
    return M.member(scr=M.switch(A0[foot], hi, [dict(STEP25)]))

def single_member(shape, c=1.0, klass="I"):
    return M.member(scr=M.single(factor(shape, c, klass)))

# ===================================================================================== P1 (graded S4)
def g2_full(scr, foot, a0x):
    g2 = M.g2_grade(scr, foot, a0x, full=False)
    A = M.harness("arm"); a0 = A.A0[foot]
    def pool(pops, tag):
        vals = []
        for k_, pop in enumerate(pops):
            Sp = M.pair_S(scr, pop, foot, a0x)
            gam = 1.0 + Sp * (A.SPQ[foot].gamma_avg((pop["g_true"] / a0) ** -0.5) - 1.0)
            v = A.vt_custom(pop, np.sqrt(np.maximum(gam, 0.0)))
            vals.append(A.fit(foot, v, pop, np.random.default_rng([20261208, 0 if foot == "canonical" else 1, k_, tag])))
        return float(np.mean(vals))
    g2["S4"] = pool(A.SAVED[foot], 0)
    g2["EXT"] = pool(A.EXT, 1)
    g2["S4_d"] = M.band_dist(g2["S4"], foot)
    g2["EXT_d"] = M.band_dist(g2["EXT"], foot)
    return g2

# ===================================================================================== P2 (G6)
def pal4_shape(shape, c, klass, foot):
    sm_ = single_member(shape, c, klass)
    p4 = M.pal4(sm_["scr"], foot, A0[foot])
    rs = [M.r99(sm_["scr"], 3e4, ge, A0[foot]) for ge in M.GE[foot]["P4"]]
    return dict(pal4=p4, r99_P4_pc=max(rs) / PC, r99_P4_min_pc=min(rs) / PC,
                floor_pc=FLOOR[foot], reached=(max(rs) / PC >= FLOOR[foot]),
                reached_min=(min(rs) / PC >= FLOOR[foot]))

def dwarf_length(shape, c, klass, foot):
    m_ = member(shape, c, klass, foot) if klass != "II" else single_member(shape, c, klass)
    lens = max(M.r99(m_["scr"], Mg, ge, A0[foot]) for Mg in (1e7, 1e8, 1e9, 1e10, 1e11)
               for ge in M.GE[foot]["SP"])
    return lens / PC

# ===================================================================================== P3 (G8)
def g8a(shape, c, klass, foot):
    return M.bkey_kinetic_ok([factor(shape, c, klass)], A0[foot])

def g8b(shape, c, klass, foot):
    """(i) positive response h' >= 0 everywhere; (ii) the screened force strictly increasing in y."""
    if shape == "step":
        pos_ok, pos_msg = True, "step: delta response, positive by definition"
    else:
        xs = np.geomspace(1e-8, 1e4, 400001)
        d = SHAPES[shape]["d"](xs)
        k = int(np.argmin(d))
        pos_ok = bool(np.min(d) >= -1e-14)
        pos_msg = "min h' %.3e at x %.3e" % (float(d[k]), float(xs[k]))
    y = M.YG
    # g_ext = a0 (the branch boundary): x = r/(c r_e) = 1/(c sqrt(y)) because g_int = y a0 = G M/r^2
    S = h_shape(shape, 1.0 / (max(c, 1e-300) * np.sqrt(np.maximum(y, 1e-300))), None)
    f = (1.0 + S * (M.nu_law(y) - 1.0)) * y
    mono = bool(np.all(np.diff(f) > 0))
    return (pos_ok and mono), pos_msg + "; min d f %.3e" % float(np.min(np.diff(f)))

def g8c(shape, c, klass, foot):
    if klass == "II":
        return True, "NOT APPLICABLE (single branch, no switch); the record's one-global-time criterion " \
                     "stands alone with the light-cone FAILS printed beside"
    m_ = member(shape, c, klass, foot)
    return M.switch_ok(m_["scr"], A0[foot])

# ===================================================================================== P4 (SFR1)
_Q = np.geomspace(10.0, 1000.0, 61)
_X = np.linspace(0.0, 120.0, 400001)
_TRAPZ = getattr(np, "trapezoid", None) or np.trapz
def fhat(shape):
    """F^(q) = int_0^inf h'(x) j0(q x) dx, normalised so F^(0) = 1."""
    if shape == "step":
        return {float(q): float(np.sin(q) / q) for q in _Q}
    d = SHAPES[shape]["d"](_X)
    out = {}
    for q in _Q:
        out[float(q)] = float(_TRAPZ(d * np.sinc(q * _X / math.pi), _X))
    return out

def p4(shape):
    F = fhat(shape)
    mn = min(F.values())
    return dict(F=F, min_F=mn, growth_at_100=1.0 / abs(F[100.0]) if F[100.0] != 0 else float("inf"),
                pass_K=bool(mn >= 0.5))

# ===================================================================================== words
def word_p1(g2, foot):
    lo, hi = BAND[foot]
    return bool(g2["chi2"] <= CHI2_LINE and lo <= g2["S4"] <= hi and lo <= g2["EXT"] <= hi)

def band_txt(foot):
    return "%.4f-%.4f" % BAND[foot]
