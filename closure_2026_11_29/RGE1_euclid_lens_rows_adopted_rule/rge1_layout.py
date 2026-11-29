#!/usr/bin/env python3
"""RGE1 library (FROZEN_CRITERIA.md, section 1): form B's adopted rule 6 inside EUC1's lensing engine.
- XJ1's layout: the prefix of xj1_lens3.py up to its boundary marker, executed read-only (as RSC1 does), then
  profile_E(footing, log M_b, z, "k3") (slow lenses) or profile_E(..., 0.0) (the reference, fast lenses).
- D(x) = M3(x) - Mph(x): the adopted cold mass minus the uncapped point-mass law, in units of M_b, x = r / r_M.
- install(E, mode, shift, sign): wraps EUC1's build so each engine it builds knows each lens's z and id, and replaces
  EUC1's Engine by a subclass whose M2D adds M_b P[D](R_E / r_M) (slow) or returns stars (Newtonian) plus the
  reference cold mass (fast). Engines built directly (not through build) keep the law.
Nothing of any source lane is edited. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, io, csv, json, math, time, contextlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
XJ = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
EUC1_DIR = os.path.join(REPO, "closure_2026_11_12", "EUC1_eclipse_saturation_ceiling")
MEMB_CSV = os.path.join(REPO, "closure_2026_11_14", "EUC20_mask_mass_grade_b_reread", "runs", "lnj1", "primary", "lnj1_per_lens.csv")
FOOTS = ("canonical", "alt")
def rel(p): return os.path.relpath(p, REPO)

# ------------------------------------------------------------------ XJ1's layout, read-only
_NS = {}
def xj1():
    if not _NS:
        src = open(os.path.join(XJ, "xj1_lens3.py")).read(); cut = src.index("# ---------------- JNT2's boundary (main mode), copied")
        NS = {"__file__": os.path.join(XJ, "xj1_lens3.py"), "__name__": "xj1_lens3_lib"}
        argv = sys.argv; sys.argv = [argv[0]]
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                exec(compile(src[:cut], "xj1_lens3_prefix", "exec"), NS)
        finally:
            sys.argv = argv
        _NS.update(NS)
    return _NS

SIGN = [1.0]                                                 # the wrong twin sets -1 (sign of D flipped)
def layout(ft, lMb, z, k="k3"):
    NS = xj1(); X, xs, xta, xf, rM = NS["halo"](ft, lMb, z); pcs, M3, inf = NS["profile_E"](ft, lMb, z, k)
    Mph = NS["Mph"]; s = SIGN[0]
    D = lambda x: s * (np.asarray(M3(x), float) - Mph(x))
    return dict(X=X, xta=xta, xset=inf["xset"], xt=inf["xt"], t=inf["t"], rM=rM, M3=M3, D=D, Mph=Mph,
                law_cap=(lambda x, X=X: np.minimum(Mph(x), X)))
def reference(ft, lMb, z):
    NS = xj1(); X, xs, xta, xf, rM = NS["halo"](ft, lMb, z); pcs, CR, inf = NS["profile_E"](ft, lMb, z, 0.0)
    return dict(X=X, xta=xta, rM=rM, C=CR)

def projector(C, x0, xmax, n=3000):
    """RSC1's: projected mass inside x0 of a spherical cumulative mass C(x), integrated to xmax."""
    if x0 >= xmax: return float(C(xmax))
    g = np.geomspace(x0, xmax, n + 1); mid = np.sqrt(g[1:] * g[:-1]); c = np.asarray(C(g), float)
    return float(c[0] + np.sum((1.0 - np.sqrt(np.clip(1.0 - (x0 / mid) ** 2, 0.0, None))) * np.diff(c)))

def proj_many(C, u, x_lo, xmax, n=1500):
    """projector for many u at once (vectorised); C is taken as zero below x_lo, so each grid starts at max(u, x_lo)."""
    u = np.asarray(u, float); a = np.maximum(u, x_lo); out = np.empty(len(u)); top = a >= xmax
    if top.any(): out[top] = float(np.asarray(C(np.array([xmax])), float)[0])
    m = ~top
    if m.any():
        um, am = u[m], a[m]; k = np.arange(n + 1) / n
        g = am[:, None] * (xmax / am[:, None]) ** k[None, :]; mid = np.sqrt(g[:, 1:] * g[:, :-1]); c = np.asarray(C(g), float)
        w = 1.0 - np.sqrt(np.clip(1.0 - (um[:, None] / mid) ** 2, 0.0, None))
        out[m] = np.where(am == um, c[:, 0], 0.0) + np.sum(w * np.diff(c, axis=1), axis=1)
    return out

# ------------------------------------------------------------------ tables
RMAX_KPC = 1.0e6
LG = np.round(np.arange(8.5, 14.3001, 0.05), 4); ZT = np.round(np.arange(0.0, 3.0001, 0.05), 4); LU = np.round(np.arange(-2.5, 1.5001, 0.0625), 4)
def build_tables(ft, log=print):
    """Q[i, j, k] = P[D](u) / u^2 (slow, to 10^6 kpc); QI = the same projected only to r_ta (reported split);
    R[i, j, k] = log10 P[C_ref](u) (fast, to r_ta; constant beyond). u = 10^LU."""
    NS = xj1(); KPCm = 3.0857e19; u = 10.0 ** LU
    Q = np.empty((len(LG), len(ZT), len(LU))); QI = np.empty_like(Q); R = np.empty_like(Q); t0 = time.time()
    for i, lm in enumerate(LG):
        for j, z in enumerate(ZT):
            L = layout(ft, float(lm), float(z)); xbig = RMAX_KPC * KPCm / L["rM"]; xlo = min(L["xset"], L["xt"]) * (1 - 1e-12)
            Q[i, j] = proj_many(L["D"], u, xlo, xbig) / u ** 2
            QI[i, j] = proj_many(L["D"], u, xlo, L["xta"]) / u ** 2
            Rf = reference(ft, float(lm), float(z)); R[i, j] = np.log10(np.maximum(proj_many(Rf["C"], u, 0.0, Rf["xta"]), 1e-300))
        if i % 20 == 0: log(f"  [{ft}] table row {i + 1} / {len(LG)}  [{time.time() - t0:.0f} s]")
    return dict(Q=Q, QI=QI, R=R)

def interp3(T, lm, z, lu):
    """trilinear on (LG, ZT, LU), clamped at the edges."""
    def idx(g, v):
        v = np.clip(np.asarray(v, float), g[0], g[-1]); i = np.clip(np.searchsorted(g, v) - 1, 0, len(g) - 2)
        return i, (v - g[i]) / (g[i + 1] - g[i])
    i, a = idx(LG, lm); j, b = idx(ZT, z); k, c = idx(LU, lu)
    out = 0.0
    for di, wa in ((0, 1 - a), (1, a)):
        for dj, wb in ((0, 1 - b), (1, b)):
            for dk, wc in ((0, 1 - c), (1, c)):
                out = out + wa * wb * wc * T[i + di, j + dj, k + dk]
    return out

# ------------------------------------------------------------------ membership (EUC20's LNJ1 rerun at the in-mask mass)
def membership():
    F = {ft: set() for ft in FOOTS}
    for r in csv.DictReader(open(MEMB_CSV, newline="")):
        if float(r["s_model_can"]) >= 1.0: F["canonical"].add(r["unique_identifier"])
        if float(r["s_model_alt"]) >= 1.0: F["alt"].add(r["unique_identifier"])
    return F

# ------------------------------------------------------------------ the wrapped engine
CFG = dict(mode="law", shift=0.0, fast=True, tables=None, fast_ids=None)
STAT = dict(engines_wrapped=0, engines_plain=0, m2d_calls=0)
def footing_of(E, a0):
    for ft in FOOTS:
        if abs(a0 / E.FOOT[ft] - 1.0) < 1e-9: return ft
    return None
def install(E):
    """wrap EUC1's build and Engine (module object E, shared by every lane that imports euc1)."""
    if getattr(E, "_rge1_installed", False): return
    NS = xj1(); G_l, Msun_l, A0_l = NS["S"]["G"], NS["S"]["Msun"], NS["S"]["A0"]
    Base = E.Engine; orig_build = E.build; CTX = []
    class AdoptedEngine(Base):
        def __init__(self, RE, Re, n, M, rmax=1.0e6 * E.KPC):
            super().__init__(RE, Re, n, M, rmax)
            self.ctx = CTX[-1] if CTX else None
            if self.ctx is None: STAT["engines_plain"] += 1; return
            STAT["engines_wrapped"] += 1
            self.RE = np.asarray(RE, float); self.M = np.asarray(M, float); self.F2D = E.M2D_frac(self.RE, np.asarray(Re, float), np.asarray(n, float))
            ids = self.ctx["ids"]; fi = CFG["fast_ids"] or {ft: set() for ft in FOOTS}
            self.fast = {ft: np.array([i in fi[ft] for i in ids], bool) for ft in FOOTS}
            self.z = np.broadcast_to(np.asarray(self.ctx["z"], float), (self.N,)).copy()
        def M2D(self, B, a0, law):
            base = super().M2D(B, a0, law)
            if self.ctx is None or CFG["mode"] == "law" or law != "S": return base
            ft = footing_of(E, a0)
            if ft is None: return base
            STAT["m2d_calls"] += 1
            B = np.broadcast_to(np.asarray(B, float), (self.N,))
            lMl = np.log10(B * self.M / E.MSUN) + CFG["shift"]; Mbl = 10.0 ** lMl * Msun_l
            rM = np.sqrt(G_l * Mbl / A0_l[ft]); u = self.RE / rM; lu = np.log10(u); T = CFG["tables"][ft]
            out = base + Mbl * interp3(T["Q"], lMl, self.z, lu) * u * u * SIGN[0]
            if CFG["fast"]:
                f = self.fast[ft]
                if f.any():
                    stars = B[f] * self.M[f] * self.F2D[f]
                    out = out.copy(); out[f] = stars + Mbl[f] * 10.0 ** interp3(T["R"], lMl[f], self.z[f], lu[f])
            return out
    def build_w(sample, *args, **kw):
        z = kw.get("z", args[6] if len(args) > 6 else None)
        zz = E.arr(sample, "z") if z is None else np.asarray(z, float)
        CTX.append(dict(z=zz, ids=[r["id"] for r in sample]))
        try: return orig_build(sample, *args, **kw)
        finally: CTX.pop()
    E.Engine = AdoptedEngine; E.build = build_w; E._rge1_installed = True; E._rge1_base_engine = Base; E._rge1_orig_build = orig_build

def import_euc1():
    if EUC1_DIR not in sys.path: sys.path.insert(0, EUC1_DIR)
    os.environ.pop("EUC1_MUTATE", None)
    import euc1 as E
    return E

def tables(log=print, cache=None):
    """build both footings' tables (or load the uncommitted cache, checked against the grid and the sign)."""
    if cache and os.path.exists(cache):
        z = np.load(cache)
        if (np.array_equal(z["LG"], LG) and np.array_equal(z["ZT"], ZT) and np.array_equal(z["LU"], LU) and float(z["sign"]) == SIGN[0]):
            return {ft: dict(Q=z[ft + "_Q"], QI=z[ft + "_QI"], R=z[ft + "_R"]) for ft in FOOTS}
    T = {ft: build_tables(ft, log) for ft in FOOTS}
    if cache:
        np.savez(cache, LG=LG, ZT=ZT, LU=LU, sign=SIGN[0], **{ft + "_" + k: T[ft][k] for ft in FOOTS for k in ("Q", "QI", "R")})
    return T
