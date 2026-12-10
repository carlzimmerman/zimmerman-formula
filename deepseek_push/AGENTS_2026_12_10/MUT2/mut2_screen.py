#!/usr/bin/env python3
"""MUT2 screens: 1-D factors (MUT1's keys and shapes, extended) and 2-D families
(TWOKEY's) on the action's invariant terms u = log10 T, v = log10 q.

Every screen multiplies the law sector: S in [0,1], 0 = screened (Newton), 1 = law.
The 2-D families and their derivatives are TWOKEY's committed definitions.
"""
import math
import numpy as np
from scipy.special import erf as _erf

LN10 = math.log(10.0)
# ---------------------------------------------------------------- 1-D shapes
SHAPES1 = ["step", "erf", "pow", "cedge", "dpl", "logramp", "gk", "cbox",
           "exp", "rexp", "rpow", "band", "notch", "notchedge"]
SPARS = {"step": [], "erf": ["w"], "pow": ["m"], "cedge": ["m"], "dpl": ["m1", "m2", "b"],
         "logramp": ["w"], "gk": [], "cbox": ["x0"], "exp": ["vs", "n"], "rexp": ["vs", "n"], "rpow": ["vs", "n"],
         "band": ["v1", "v2", "n1", "n2"], "notch": ["vn", "wn", "wd"],
         "notchedge": ["vn", "vc", "n"]}


def sd(x, n):
    with np.errstate(over="ignore", invalid="ignore"):
        return 1.0 / (1.0 + np.exp(np.clip(n * LN10 * x, -700.0, 700.0)))


def h1(shape, x, p):
    """1-D shape h(x): 0 screened (x small), 1 law (x large); band/notch families."""
    x = np.asarray(x, float)
    with np.errstate(all="ignore"):
        lx = np.log(np.maximum(x, 1e-300))
        if shape == "step":
            return (x >= 1.0).astype(float)
        if shape == "erf":
            return 0.5 * (1.0 + _erf(lx / p["w"]))
        if shape == "pow":
            return 1.0 / (1.0 + np.exp(np.minimum(-p["m"] * lx, 700.0)))
        if shape == "cedge":
            return np.exp(-np.exp(np.minimum(-p["m"] * lx, 700.0)))
        if shape == "dpl":
            return 1.0 / (1.0 + np.exp(np.minimum(-p["m1"] * lx, 700.0))
                          + np.exp(np.minimum(-p["m2"] * (lx - math.log(p["b"])), 700.0)))
        if shape == "logramp":
            return np.clip(0.5 + lx / p["w"], 0.0, 1.0)
        if shape == "gk":
            return 1.0 - np.exp(-np.minimum(x * x, 1e300) / 2.0)
        if shape == "cbox":
            t = np.clip((lx - math.log(p["x0"])) / (-math.log(p["x0"])), 0.0, 1.0)
            return 3 * t * t - 2 * t ** 3
        if shape == "exp":                       # 1 - exp(-(x/vs)^n)
            return 1.0 - np.exp(-np.minimum((x / p["vs"]) ** p["n"], 700.0))
        if shape == "rexp":                      # exp(-(x/vs)^n): falls at large x (a value-key edge)
            return np.exp(-np.minimum((x / p["vs"]) ** p["n"], 700.0))
        if shape == "rpow":                      # 1/(1+(x/vs)^n)
            return 1.0 / (1.0 + np.exp(np.minimum(p["n"] * (lx - math.log(p["vs"])), 700.0)))
        if shape == "band":                      # 1 inside [v1, v2] in x (logistic edges)
            a = sd(np.log10(p["v1"] / np.maximum(x, 1e-300)), p["n1"])
            c = sd(np.log10(np.maximum(x, 1e-300) / p["v2"]), p["n2"])
            return a * c
        if shape == "notch":                     # 1 - exp(-((log x - vn)/wn)^2 - (log x - vn)^2/wd^2)
            d = (lx - p["vn"]) / p["wn"]
            e = np.exp(-np.minimum(d * d, 700.0))
            return 1.0 - e
        if shape == "notchedge":                 # (1 - notch) * edge below vc
            d = (lx - p["vn"]) / p["wn"]
            return (1.0 - np.exp(-np.minimum(d * d, 700.0))) * sd(np.log10(p["vc"] / np.maximum(x, 1e-300)), p["n"])
    raise ValueError(shape)


# ---------------------------------------------------------------- 2-D families (TWOKEY)
FAMS2 = ["prod", "tiltband", "qnotch", "qedge", "ridge2d", "qband", "uband", "pysr2d"]
PARS2 = {"prod": ["u1", "n1", "v1", "n2"], "tiltband": ["b", "w1", "w2", "n"],
         "qnotch": ["un", "vn", "wu", "wv"], "qedge": ["u0", "b", "n"],
         "ridge2d": ["u0", "v0", "wu", "wv"], "qband": ["v1", "v2", "n1", "n2"],
         "uband": ["u1", "u2", "n1", "n2"], "pysr2d": []}


def f2(fam, u, v, p):
    """S(u,v) and its dex-derivatives (Su, Sv) for a 2-D family."""
    u = np.asarray(u, float); v = np.asarray(v, float)
    with np.errstate(all="ignore"):
        if fam == "prod":
            s1 = sd(u - p["u1"], p["n1"]); s2 = sd(v - p["v1"], p["n2"])
            S = s1 * s2
            Su = _sdd(u - p["u1"], p["n1"]) * s2
            Sv = s1 * _sdd(v - p["v1"], p["n2"])
            return S, Su, Sv
        if fam == "tiltband":
            w = u + p["b"] * v
            a = sd(p["w1"] - w, p["n"]); c = sd(w - p["w2"], p["n"])
            S = a * c
            dw = _sdd(p["w1"] - w, p["n"]) * c + a * _sdd(w - p["w2"], p["n"])
            return S, dw, dw * p["b"]
        if fam == "qnotch":
            du = (u - p["un"]) / p["wu"]; dv = (v - p["vn"]) / p["wv"]
            e = np.exp(-np.minimum(du * du + dv * dv, 700.0))
            return np.clip(1.0 - e, 0.0, 1.0), 2.0 * du / p["wu"] * e, 2.0 * dv / p["wv"] * e
        if fam == "qedge":
            x = u - p["u0"] - p["b"] * v
            S = sd(x, p["n"]); d = _sdd(x, p["n"])
            return S, d, -d * p["b"]
        if fam == "ridge2d":
            du = (u - p["u0"]) / p["wu"]; dv = (v - p["v0"]) / p["wv"]
            e = np.exp(-np.minimum(du * du + dv * dv, 700.0))
            return e, -2.0 * du / p["wu"] * e, -2.0 * dv / p["wv"] * e
        if fam == "qband":
            a = sd(p["v1"] - v, p["n1"]); c = sd(v - p["v2"], p["n2"])
            S = a * c
            d = -_sdd(p["v1"] - v, p["n1"]) * c + a * _sdd(v - p["v2"], p["n2"])
            return S, np.zeros_like(S), d
        if fam == "uband":
            a = sd(p["u1"] - u, p["n1"]); c = sd(u - p["u2"], p["n2"])
            S = a * c
            d = -_sdd(p["u1"] - u, p["n1"]) * c + a * _sdd(u - p["u2"], p["n2"])
            return S, d, np.zeros_like(S)
        if fam == "pysr2d":
            return _f2expr(u, v, p)
    raise ValueError(fam)


def _sdd(x, n):
    s = sd(x, n)
    return -n * LN10 * s * (1.0 - s)


_EXPR_CACHE = {}
def _f2expr(u, v, p):
    """A PySR expression in (u,v), clipped to [0,1]; derivatives by differences."""
    if "fn" not in p:
        key = p.get("expr", "0")
        if key not in _EXPR_CACHE:
            import sympy as sp
            su, sv = sp.symbols("u v")
            _EXPR_CACHE[key] = sp.lambdify((su, sv), sp.sympify(key), "numpy")
        p = dict(p); p["fn"] = _EXPR_CACHE[key]
    fn = p["fn"]; h = 1e-4
    S = np.clip(fn(u, v), 0.0, 1.0)
    Su = (np.clip(fn(u + h, v), 0, 1) - np.clip(fn(u - h, v), 0, 1)) / (2 * h)
    Sv = (np.clip(fn(u, v + h), 0, 1) - np.clip(fn(u, v - h), 0, 1)) / (2 * h)
    return S, np.nan_to_num(Su), np.nan_to_num(Sv)


def has_T_axis(fac):
    if fac["key"] in ("Tf", "T2"):
        return True
    if fac["key"] == "2D":
        return fac["fam"] not in ("qband",)          # qband does not read u
    return False


# ---------------------------------------------------------------- the factor and the screen
def factor_S(fac, ctx, a0):
    """One factor's value at the points of ctx (r m, M Msun, T s^-2, g m/s^2, rho kg/m^3)."""
    k = fac["key"]
    with np.errstate(all="ignore"):
        if k == "B":
            x = np.asarray(ctx["r"]) / (fac["L"] * np.power(np.asarray(ctx["M"], float), fac["gamma"]))
            return h1(fac["shape"], x, fac)
        if k == "Tf":
            return h1(fac["shape"], fac["Ts"] / np.maximum(ctx["T"], 1e-300), fac)
        if k == "T2":                               # a shape in log10 T directly
            u = np.log10(np.maximum(ctx["T"], 1e-300))
            x = np.power(10.0, u - fac["u0"])
            return h1(fac["shape"], x, fac)
        if k == "Rho":
            x = np.where(np.asarray(ctx["rho"]) > 0, fac["Ts"] / np.maximum(4 * math.pi * 6.67430e-11 * np.asarray(ctx["rho"]), 1e-300), np.inf)
            return h1(fac["shape"], x, fac)
        if k == "Gf":
            return h1(fac["shape"], fac["gs"] / np.maximum(ctx["g"], 1e-300), fac)
        if k == "V":
            rM = np.sqrt(6.67430e-11 * np.asarray(ctx["M"], float) * 1.98892e30 / a0)
            return h1("step", np.asarray(ctx["r"]) / (rM * math.sqrt(fac["alpha"] / 2.0)), fac)
        if k == "Qc":                               # x = qcos / q*
            x = (np.asarray(ctx["g"]) / a0) / fac["qs"]
            return h1(fac["shape"], x, fac)
        if k == "Qe":                               # x = qext / q*
            x = (np.asarray(ctx["g"]) / (0.015 * a0)) / fac["qs"]
            return h1(fac["shape"], x, fac)
        if k == "2D":
            u = np.log10(np.maximum(ctx["T"], 1e-300))
            q = np.asarray(ctx["g"]) / a0 if fac["vkey"] == "qcos" else np.asarray(ctx["g"]) / (0.015 * a0)
            v = np.log10(np.maximum(q, 1e-300))
            S, Su, Sv = f2(fac["fam"], u, v, fac["p"])
            out = fac.copy(); out["_Su"] = Su; out["_Sv"] = Sv; out["_u"] = u; out["_v"] = v
            return np.clip(S, 0.0, 1.0)
    raise ValueError(k)


def branch_screen(scr, ge):
    if scr is None:
        return []
    if scr["mode"] == "switch":
        return scr["hi"] if ge >= scr["gstar"] else scr["lo"]
    return scr["hi"]


def S_of(g, ctx, a0, ge=0.0):
    scr = g.get("scr")
    shp = np.broadcast(np.asarray(ctx["r"], float), np.asarray(ctx["M"], float)).shape
    if scr is None:
        return np.ones(shp)
    S = np.ones(shp)
    for fac in branch_screen(scr, ge):
        S = S * factor_S(fac, ctx, a0)
    return np.clip(S, 0.0, 1.0)


def all_factors(scr):
    if scr is None:
        return []
    out = list(scr["hi"])
    if scr["mode"] == "switch":
        out += list(scr["lo"])
    return out


def keys_of(scr):
    return {f["key"] for f in all_factors(scr)}


def has_T(scr):
    return any(has_T_axis(f) for f in all_factors(scr))


def has_only_values(scr):
    ks = keys_of(scr)
    return ks <= {"B", "Qc", "Qe", "V"} or (ks == {"2D"} and not has_T(scr))


def S_T_deriv(g, ctx, a0, ge=0.0, eps=1e-4):
    """dS/dlog10 T at fixed q, for the G1 S' kernel (T-axis screens only)."""
    T = np.asarray(ctx["T"], float)
    c1 = dict(ctx); c1["T"] = T * math.exp(eps)
    c0 = dict(ctx); c0["T"] = T * math.exp(-eps)
    return (S_of(g, c1, a0, ge) - S_of(g, c0, a0, ge)) / (2 * eps / LN10)
