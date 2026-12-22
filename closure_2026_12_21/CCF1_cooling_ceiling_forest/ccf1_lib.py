"""CCF1 library (FROZEN_CRITERIA.md, b6ecbb1d02): the cooling ceiling V_c and rule 6's layout with the split at V_c instead of v*(z).
Read-only sources: XJ1's xj1_lib2 (shell runs, surf_kpc / rsurf_com, FWN1R's box, gas, flux and data; FRZ1 / FZS1's halo model) and
COOL1's rates. New here: ceilings(), the membership rule, exact() (XJ1's exact_fn with this lane's membership and treatments), tables().
kappa = 1/2 FITTED; footings never pooled; adopts nothing."""
import os, sys, math
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface"))
import xj1_lib2 as XL                                      # read-only
X = XL.X; FOOTS, ZB, ANCH, KT = X.FOOTS, X.ZB, X.ANCH, X.KT
XS = 5.41; G_SI, MSUN_SI = 6.67430e-11, 1.98892e30         # JNT2's constants
A0 = X.A0

# ------------------------------------------------------------------ the ceiling (criteria section 3)
_K = None
def cool1():
    """COOL1's constants and rate functions, executed read-only from its own file."""
    global _K
    if _K is None:
        src = open(os.path.join(REPO, "rebuild_2026_10_22", "COOL1_cooling_threshold", "cool1.py")).read()
        ns = dict(math=math, np=np, MUTATE=False)
        exec(compile(src[src.index("# cgs"):src.index("def R200(")], "cool1_rates", "exec"), ns)
        exec(compile(src[src.index("def Tof("):src.index("def ratio(")], "cool1_tcool", "exec"), ns)
        _K = ns
    return _K
def cool_ratio(V, a0, Zm, x, dens):
    """t_cool / t_cross at x r_M; V in cm/s, a0 in cm/s^2; the gas is all of M_b = V^4 / (G a0)."""
    K = cool1(); rM = V * V / a0; M = V ** 4 / (K["G"] * a0); r = x * rM
    rho = M / (4 * math.pi * rM * r * r) if dens == "iso" else 3 * M / (4 * math.pi * r ** 3)
    return K["tcool"](K["Tof"](V), rho, Zm) / (r / V)
def ceiling(a0, Zm, x, dens):
    g = np.arange(20.0, 3000.0, 2.0) * 1e5; v = np.array([cool_ratio(q, a0, Zm, x, dens) for q in g]) - 1
    i = np.where(v <= 0)[0][-1]
    return brentq(lambda q: cool_ratio(q, a0, Zm, x, dens) - 1, g[i], g[i + 1], xtol=1e-3) / 1e5
CHOICES = [(d, x, Zm) for d in ("uni", "iso") for x in (1.0, 2.0) for Zm in (0.0, 0.1, 0.3, 1.0)]
_CE = {}
def ceilings(ft):
    """km/s: CC median of the 16, CL lowest, CH highest, CZ0 median of the four metal-free choices."""
    if ft not in _CE:
        v = {c: ceiling(A0[ft] * 100, c[2], c[1], c[0]) for c in CHOICES}; a = list(v.values())
        _CE[ft] = dict(CC=float(np.median(a)), CL=min(a), CH=max(a), CZ0=float(np.median([q for c, q in v.items() if c[2] == 0.0])), all={f"{c[0]} x{c[1]:g} Z{c[2]:g}": q for c, q in v.items()})
    return _CE[ft]

# ------------------------------------------------------------------ membership and layouts (criteria sections 3 and 4)
def v_law(hb, ft):
    """(G a0 M_b)^(1/4) in km/s with M_b = M200c / 6.41; hb masses are Msun / h."""
    return (G_SI * A0[ft] * hb["M200c"] / X.rec()["h"] / (1 + XS) * MSUN_SI) ** 0.25 / 1e3
def below(hb, ft, z, bound):
    """bound: 'vstar' (rule 6 as adopted), or a speed in km/s for the ceiling."""
    if bound == "vstar": return not (X.rec()["F"]["v_vir"](hb) > X.vstar(ft, z))
    return v_law(hb, ft) <= bound
def fast(hb, ft): return X.rec()["F"]["v_vir"](hb) > X.rec()["VST"][ft]

class slow_branch:
    """T2: FRZ1's slow-branch baryons for this halo (its regime key lifted inside the block only)."""
    def __init__(self, ft, on): self.ft, self.on = ft, on
    def __enter__(self):
        self.V = X.rec()["VST"]; self.old = self.V[self.ft]
        if self.on: self.V[self.ft] = math.inf
    def __exit__(self, *a): self.V[self.ft] = self.old

def exact(ft, z, bound, col=XL.COL_K[3], mult=1.0, treat="T1"):
    """reference above the bound; below it the law unscaled inside R_set and XJ1's exact junction outside."""
    Z = X.rec(); layout, Bar, CUR = Z["layout"], Z["Bar"], Z["CUR"]
    def fn(hb):
        CUR[0] = 0.0
        if not below(hb, ft, z, bound): return layout(hb, ft, mode="Rb")
        with slow_branch(ft, treat == "T2"):
            R = XL.rsurf_com(hb, ft, z, col, mult)
            if R <= 0: return layout(hb, ft, mode="Rb")
            CUR[0] = R
            rB, MB, inf = layout(hb, ft, mode="B", pre=0.0); rR, MR, _ = layout(hb, ft, mode="Rb"); CUR[0] = 0.0
            if inf["regime"] == "L": return rR, MR, inf
            assert np.array_equal(rB, rR)
            bar = Bar(hb, ft, rB)
        CB, CR = MB - bar, MR - bar
        i = int(np.argmin(np.abs(rB - R))); assert abs(rB[i] / R - 1) < 1e-12
        den = CR[-1] - CR[i]
        if den <= 0: return rB, MB, dict(inf, t=1.0, R_set=R, i_set=i)
        t = (CR[-1] - CB[i]) / den
        return rB, np.where(rB <= rB[i], MB, bar + CB[i] + t * (CR - CR[i])), dict(inf, t=float(t), R_set=R, i_set=i)
    return fn
def reference(ft, z, bound=None, treat="T1"):
    """the cold reference; with treat T2 the haloes below the bound carry the slow branch's baryons (T2's own reference)."""
    Z = X.rec(); layout, CUR = Z["layout"], Z["CUR"]
    def fn(hb):
        CUR[0] = 0.0
        with slow_branch(ft, treat == "T2" and below(hb, ft, z, bound)): return layout(hb, ft, mode="Rb")
    return fn

NAMES = ["R", "Ec3", "CC", "CL", "CH", "CZ0", "CCT2", "RT2"]; GRADED = ["Ec3", "CC", "CL", "CH", "CZ0", "CCT2"]
REF = {nm: "R" for nm in NAMES}; REF["CCT2"] = "RT2"
def make(nm, ft, z):
    c = ceilings(ft)
    if nm == "R": return reference(ft, z)
    if nm == "RT2": return reference(ft, z, c["CC"], "T2")
    if nm == "Ec3": return exact(ft, z, "vstar")
    if nm == "CCT2": return exact(ft, z, c["CC"], treat="T2")
    if nm == "NULL": return exact(ft, z, 0.0)
    if nm == "TW2": return exact(ft, z, c["CC"], col=XL.COL_FOLD, mult=3.0)
    return exact(ft, z, c[nm])

def tables(z, names=NAMES):
    """FWN1R's tables() with this lane's cases."""
    XL.install(); Z = X.rec(); F, L, CUR = Z["F"], Z["L"], Z["CUR"]
    Z["set_z"](z); D = F["S"]["D"]; KKs, PLs = L["KK"], L["PL"]
    L["KK"] = KT.copy(); L["PL"] = L["P_lin"](np.maximum(KT, 1e-5)) * D * D; out = {}
    try:
        for ft in FOOTS:
            t = dict(vstar=X.vstar(ft, z), ceilings={k: v for k, v in ceilings(ft).items() if k != "all"}, n=len(L["HB"]), lM=np.log10(L["MM"]), M=L["MM"].copy(),
                     W=L["W_M"].copy(), RHO=L["RHO_M"], PL=L["PL"].copy(), U={}, I={}, P={}, p1={}, info={})
            for nm in names:
                CUR[0] = 0.0; U, inf = L["U_set"](make(nm, ft, z)); CUR[0] = 0.0; P, p1, I = L["spectra_ta"](U)
                t["U"][nm], t["P"][nm], t["p1"][nm], t["I"][nm] = U, P, p1, I
                tt = [q["t"] for q in inf if isinstance(q, dict) and "t" in q]
                t["info"][nm] = dict(n_law=len(tt), t_min_max=[min(tt), max(tt)] if tt else None)
            t["Mta"] = t["U"]["R"][:, 0].copy(); out[ft] = t
    finally: L["KK"] = KKs; L["PL"] = PLs
    return out
