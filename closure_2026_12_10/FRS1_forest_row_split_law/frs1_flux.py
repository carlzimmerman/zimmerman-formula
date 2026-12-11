#!/usr/bin/env python3
"""FRS1 stage 2 (FROZEN_CRITERIA_STAGE2.md, committed alone as 992e8b9ef2): the forest row at flux level, relative to dust,
on the DESI DR1 one-dimensional flux power.

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Cold dark energy (a gravitating field component, never a particle).

Usage (run from anywhere; the script locates the repository from its own file location; writes only in its own folder):
  E="OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4 PYTHONHASHSEED=0"
  env $E nice -n 19 python3 frs1_flux.py transfer          -> flux_parts/transfer.json; known answer (f) printed
  env $E nice -n 19 python3 frs1_flux.py run [--only-anchor-primary]
        -> flux_parts/<stage>_z<z>_s<seed>_N<N>[_<tag>].json, one per part; restartable (existing parts skipped);
           SIGTERM stops between parts (exit 75); done-file flux_parts/run.done at the end
  env $E nice -n 19 python3 frs1_flux.py grade [--ka-only] -> frs1_flux.out/.json, frs1_flux_MUTATE.out/.json

Reused code, copied (not imported) with the source named:
  - closure_2026_11_12/FRZ3R_blind_flux_forest_regrade/frz3r_core.py: WORKERS, CLIGHT, KT, frz1() (FRZ1's halo-model prefix,
    executed read-only, which executes CFG556's library: used here ONLY for P_lin, D(z) via set_z, and Om), Grid, white,
    lognormal_smooth, gas, los_velocity, dv_cell, tau_field, tune_A, p1d, flux_p1d, pk3d. Copied unchanged.
    No halo table is built (no hm_tables / prepare / build_fields / halo_parts call).
  - frz3r_run.py: LBOX, LAM0, lam_rec, tau_eff, Fbar, beta_of, the floor at 1e-6 (unchanged).
  - frz3r_grade.py: the gate set-up (ss1_cosmo.forest_setup executed read-only from its own source text; the md5 check);
    COV from the Cholesky factor; dchi2_sel; r_at_points (linear in k between box modes, flat below the fundamental).
    forest_setup's function text is executed alone (the rest of ss1_cosmo.py builds CLASS cosmologies not used here).
  - closure_2026_12_10/FRS1_forest_row_split_law/frs1.py (stage 1; importing it runs its main body, so the functions are
    copied): X22 constants, grow1 (harness H1), solve_h2 (harness H2, CTS1's SOLVE_S_SRC copy), kJ_member; H2's background
    loaded exactly as stage 1 loads it (SV5 sv5_common.load_growth).
New functions (marked NEW): transfer tables, flux_p1d_T0 (flux_p1d with T0 passed to tau_field, for reading T),
  gaussian_cut_field (the Gaussian-cut bracket), the part driver and the grader.

Units and h: a member's Jeans factor is (k_h h / k_c)^2, k_h in h/Mpc, k_c in per Mpc, h = 0.674 (stage 1's frozen member h).
  In H2 a wavenumber k_h is fed as k_h x 0.674 per Mpc, and kJ(a) = k_c / a physical per Mpc (CTS1's background, h_CLASS
  0.65, enters only the growth history). The box (L = 20 Mpc/h), P_lin(k) (k in h/Mpc) and the velocity per cell use FRZ3R's
  cosmology (CFG556: h 0.6736, Om 0.3138): a box mode of wavenumber k h/Mpc takes T^2(k_h = k).
"""
import os, sys, io, json, math, time, glob, signal, hashlib, tarfile, contextlib, warnings
warnings.filterwarnings("ignore")
sys.dont_write_bytecode = True
import numpy as np
import scipy.fft as sfft
from scipy.integrate import solve_ivp
from scipy.linalg import cho_factor, cho_solve

NOTE = ("Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. "
        "kappa = 1/2, 5.41 and L* FITTED.")
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
PARTS = os.path.join(HERE, "flux_parts")
RUNLOG = os.path.join(HERE, "run_frs1_flux.txt")

# ====================================================================== FRZ3R frz3r_core.py (copied unchanged)
WORKERS = 4
CLIGHT = 299792.458
FRZ1 = os.path.join(REPO, "closure_2026_11_10", "FRZ1_forest_redistribution_at_z", "frz1_hm.py")
_NS = None
def frz1():
    global _NS
    if _NS is None:
        src = open(FRZ1).read(); cut = src.index("# ------------------------------------------------------------------ checkpointed run")
        ns = {"__file__": FRZ1, "__name__": "frz1_lib_frz3r"}
        with contextlib.redirect_stdout(io.StringIO()):
            exec(compile(src[:cut], "frz1_hm", "exec"), ns)
        _NS = ns
    return _NS

KT = np.concatenate([[0.0], np.geomspace(1e-3, 400.0, 900)])     # h/Mpc, table grid for U(k)

class Grid:
    def __init__(self, N, Lbox):
        self.N, self.L = N, Lbox; self.dx = Lbox / N
        kf = 2 * np.pi * sfft.fftfreq(N, d=self.dx).astype(np.float32); kz = 2 * np.pi * sfft.rfftfreq(N, d=self.dx).astype(np.float32)
        self.kx = kf[:, None, None]; self.ky = kf[None, :, None]; self.kz = kz[None, None, :]
        self.k = np.sqrt(self.kx ** 2 + self.ky ** 2 + self.kz ** 2).astype(np.float32)
        s = lambda q: np.sinc(q * self.dx / (2 * np.pi))
        self.wcic = (s(self.kx) * s(self.ky) * s(self.kz)) ** 2
        self.wcic = np.maximum(self.wcic, 0.05).astype(np.float32)
        # interpolation index into KT (linear in ln k; k = 0 handled by KT[0] = 0 node)
        kk = self.k.ravel(); lk = np.log(np.maximum(kk, 1e-30)); lt = np.log(np.maximum(KT, 1e-30))
        i = np.clip(np.searchsorted(KT, kk) - 1, 0, len(KT) - 2)
        w = np.where(i == 0, kk / KT[1], (lk - lt[i]) / (lt[i + 1] - lt[i]))
        self.ti = i.astype(np.int32); self.tw = np.clip(w, 0, 1).astype(np.float32)
    def on_grid(self, Ut):
        return ((1 - self.tw) * Ut[self.ti] + self.tw * Ut[self.ti + 1]).reshape(self.k.shape).astype(np.float32)
    def rfft(self, a): return sfft.rfftn(a, workers=WORKERS)
    def irfft(self, a): return sfft.irfftn(a, s=(self.N,) * 3, workers=WORKERS).astype(np.float32)

def white(grid, seed):
    return grid.rfft(np.random.default_rng(seed).standard_normal((grid.N,) * 3).astype(np.float32))

def lognormal_smooth(grid, wk, PT_KT):
    """lognormal field with target power PT (on KT): Gaussian power from xi_G = ln(1 + xi_T) on the grid. Returns (delta_k, G_k, info)."""
    N, V = grid.N, grid.L ** 3
    PT = grid.on_grid(PT_KT); PT.flat[0] = 0.0
    xiT = sfft.irfftn(PT.astype(np.float64), s=(N,) * 3, workers=WORKERS) * N ** 3 / V
    xi_min = float(xiT.min())
    xiG = np.log1p(np.maximum(xiT, -0.999)); del xiT
    PG = sfft.rfftn(xiG, workers=WORKERS).real * V / N ** 3; del xiG
    nneg = int(np.sum(PG < 0)); PG = np.maximum(PG, 0.0); PG.flat[0] = 0.0
    Gk = (wk * np.sqrt(PG / grid.dx ** 3)).astype(np.complex64); del PG
    G = grid.irfft(Gk); s2 = float(np.var(G, dtype=np.float64))
    e = np.exp(G.astype(np.float64) - 0.5 * s2); e /= e.mean()
    dk = grid.rfft((e - 1.0).astype(np.float32)); dk.flat[0] = 0.0
    return dk, Gk, dict(sigG2=s2, xiT_min=xi_min, PG_neg_modes=nneg)

def gas(grid, fk, lam):
    g = grid.irfft(fk * np.exp(-0.5 * (grid.k * lam) ** 2).astype(np.float32)) + 1.0
    return g

def los_velocity(grid, Gk, z, PL_KT, PG_proxy=None):
    """linear-theory LOS (axis 2) peculiar velocity in km/s from the smooth field's Gaussian G (bracket only)."""
    ns = frz1(); L = ns["L"]; Om = L["Om"]
    a = 1 / (1 + z); Ez = math.sqrt(Om * (1 + z) ** 3 + 1 - Om); f = (Om * (1 + z) ** 3 / Ez ** 2) ** 0.55
    k2 = np.maximum(grid.k ** 2, 1e-12)
    vk = 1j * a * 100.0 * Ez * f * grid.kz / k2 * Gk          # km/s (comoving Mpc/h with H in h km/s/Mpc)
    vk.flat[0] = 0.0
    return grid.irfft(vk.astype(np.complex64))

def dv_cell(grid, z):
    ns = frz1(); Om = ns["L"]["Om"]; Ez = math.sqrt(Om * (1 + z) ** 3 + 1 - Om)
    return 100.0 * Ez / (1 + z) * grid.dx                       # km/s per cell (h cancels)

def tau_field(grid, rho, z, beta, gam, T0=1.0e4, broaden=True, vlos=None, nclass=12):
    """FGPA optical depth per pixel (unit amplitude), thermal broadening with b(T) in nclass classes of log b (class-centre b),
    optional redshift-space shift along axis 2 (CIC along the line of sight). Ringing below 0 is clipped."""
    N = grid.N; dv = dv_cell(grid, z)
    t = np.power(rho, np.float32(beta), dtype=np.float32)
    if not broaden and vlos is None: return t
    if broaden:
        lb = (math.log(12.85 * math.sqrt(T0 / 1e4)) + 0.5 * (gam - 1) * np.log(rho)).astype(np.float32)
        edges = np.linspace(float(lb.min()) - 1e-6, float(lb.max()) + 1e-6, nclass + 1)
        cls = (np.digitize(lb, edges) - 1).astype(np.int8); del lb
    else:
        edges = np.array([-50.0, -49.0]); cls = np.zeros(rho.shape, np.int8); nclass = 1
    if vlos is not None:
        sh = vlos / np.float32(dv) + np.arange(N, dtype=np.float32)[None, None, :]
        i0 = np.floor(sh).astype(np.int64); fr = (sh - i0).astype(np.float32); del sh
        base = (np.arange(N, dtype=np.int64)[:, None, None] * N + np.arange(N, dtype=np.int64)[None, :, None]) * N
        f0 = (base + i0 % N).ravel(); f1 = (base + (i0 + 1) % N).ravel(); del i0, base
    kk = 2 * np.pi * sfft.rfftfreq(N, d=1.0)
    out = np.zeros((N, N, N // 2 + 1), np.complex64)
    for c in range(nclass):
        m = cls == c
        if not m.any(): continue
        bc = math.exp(0.5 * (edges[c] + edges[c + 1])) / dv if broaden else 0.0
        src = np.where(m, t, np.float32(0.0)); del m
        if vlos is not None:
            src = (np.bincount(f0, weights=(src * (1 - fr)).ravel(), minlength=N ** 3)
                   + np.bincount(f1, weights=(src * fr).ravel(), minlength=N ** 3)).reshape(N, N, N).astype(np.float32)
        out += sfft.rfft(src, axis=2, workers=WORKERS) * np.exp(-0.25 * (kk * bc) ** 2).astype(np.float32)[None, None, :]
        del src
    return np.maximum(sfft.irfft(out, n=N, axis=2, workers=WORKERS), 0.0).astype(np.float32)   # FFT ringing clipped at 0

def tune_A(tau1, Fbar, linear=False):
    t = tau1.astype(np.float64).ravel()
    if linear: return (1 - Fbar) / t.mean()
    lo, hi = -30.0, 15.0
    sub = t[:: max(1, t.size // 2_000_000)]
    from scipy.optimize import brentq
    f = lambda la, x: float(np.mean(np.exp(-math.exp(la) * x))) - Fbar
    la0 = brentq(lambda la: f(la, sub), lo, hi, xtol=1e-8)
    la = brentq(lambda la: f(la, t), la0 - 0.2, la0 + 0.2, xtol=1e-12)
    return math.exp(la)

def p1d(grid, z, dF):
    N = grid.N; dv = dv_cell(grid, z)
    Fk = sfft.rfft(dF.astype(np.float64), axis=2, workers=WORKERS)
    p = (np.abs(Fk) ** 2).mean(axis=(0, 1)) * dv / N
    kv = 2 * np.pi * sfft.rfftfreq(N, d=dv)
    return kv, p

def flux_p1d(grid, rho, z, beta, gam, Fbar, broaden=True, vlos=None, mode="exp"):
    """mode exp: F = exp(-A tau); lin: F = 1 - A tau (mutation M1); thin: exp with 1 - <F> = 1e-7."""
    t1 = tau_field(grid, rho, z, beta, gam, broaden=broaden, vlos=vlos)
    if mode == "lin":
        A = tune_A(t1, Fbar, linear=True); F = 1.0 - A * t1.astype(np.float64)
    elif mode == "thin":
        A = 1e-7 / float(t1.astype(np.float64).mean()); F = np.exp(-A * t1.astype(np.float64))
    else:
        A = tune_A(t1, Fbar); F = np.exp(-A * t1.astype(np.float64))
    mF = float(F.mean())
    kv, p = p1d(grid, z, F / mF - 1.0)
    return kv, p, dict(A=A, meanF=mF)
def pk3d(grid, fk, nbins=40, kmin=0.3, kmax=None):
    kmax = kmax or 0.9 * np.pi / grid.dx
    w = np.full(grid.k.shape, 2.0, np.float32); w[:, :, 0] = 1.0
    if grid.N % 2 == 0: w[:, :, -1] = 1.0
    e = np.geomspace(kmin, kmax, nbins + 1); kc = np.sqrt(e[1:] * e[:-1])
    ib = np.digitize(grid.k.ravel(), e) - 1; ok = (ib >= 0) & (ib < nbins)
    p = np.abs(fk.ravel()) ** 2 * w.ravel()
    s = np.bincount(ib[ok], weights=p[ok], minlength=nbins); c = np.bincount(ib[ok], weights=w.ravel()[ok], minlength=nbins)
    return kc, s / np.maximum(c, 1) * grid.dx ** 6 / grid.L ** 3

# ====================================================================== NEW (stage 2): flux with T0, Gaussian-cut field
def flux_p1d_T0(grid, rho, z, beta, gam, Fbar, T0):
    """NEW: flux_p1d (mode exp, broadening on, real space) with T0 passed to tau_field. T0 enters ONLY the broadening width
    b = 12.85 sqrt(T0 / 1e4 K) (1 + delta_gas)^((gamma - 1)/2) km/s, as FRZ3R's tau_field takes it; the FGPA amplitude
    (which would carry T0^-0.7) is absorbed by the mean-flux tuning of A."""
    t1 = tau_field(grid, rho, z, beta, gam, T0=T0)
    A = tune_A(t1, Fbar); F = np.exp(-A * t1.astype(np.float64))
    mF = float(F.mean())
    kv, p = p1d(grid, z, F / mF - 1.0)
    return kv, p, dict(A=A, meanF=mF)

def gaussian_cut_field(grid, wk, P_KT):
    """NEW (Gaussian-cut bracket): a Gaussian with power P (on KT) on the white noise wk (normalised as lognormal_smooth
    normalises its Gaussian), then exponentiated and normalised as lognormal_smooth does. Returns (delta_k, G_k, info)."""
    P = grid.on_grid(P_KT); P.flat[0] = 0.0
    Gk = (wk * np.sqrt(P.astype(np.float64) / grid.dx ** 3)).astype(np.complex64); del P
    G = grid.irfft(Gk); s2 = float(np.var(G, dtype=np.float64))
    e = np.exp(G.astype(np.float64) - 0.5 * s2); e /= e.mean()
    dk = grid.rfft((e - 1.0).astype(np.float32)); dk.flat[0] = 0.0
    return dk, Gk, dict(sigG2=s2)

# ====================================================================== FRZ3R frz3r_run.py constants (unchanged)
LBOX = 20.0
GAM = 1.5
LAM0 = 0.079 * 0.6736                        # 79 comoving kpc (Kulkarni+15) in Mpc/h, held in comoving units
def lam_rec(z): return 0.100 * (1 + z) * 0.6736   # record stage16: 100 proper kpc
def tau_eff(z): return 0.751 * ((1 + z) / 4.5) ** 2.90 - 0.132
def Fbar(z, s=1.0): return math.exp(-s * tau_eff(z))
def beta_of(g): return 2.0 - 0.7 * (g - 1.0)

# ====================================================================== frs1.py (stage 1) copies: H1 and H2
OB946 = 0.0493
OC946 = 5.364 * OB946
OM946 = OB946 + OC946
FC, FB = 5.364 / 6.364, 1.0 / 6.364
SRC = 1.5
H_MEMBER = 0.674            # h in the frozen member definition jeans = (k_h h / k_c)^2

def grow1(k_h, arm, jeans=0.0, cs_fn=None, Om=OM946, ai=1e-3, zout=(3.0, 2.0, 0.0), Nend=0.0, mut1=False):
    """frs1.py grow1 (X22 grow L487-507 with the split arm), copied unchanged."""
    OL = 1.0 - Om

    def rhs(N, y):
        a = math.exp(N)
        E2 = Om * a ** -3 + OL
        Oma = Om * a ** -3 / E2
        dlnH = -1.5 * Oma
        src = SRC * Oma * (FC * y[0] + FB * y[2])
        if arm == "cs":
            cs = cs_fn(a)
            J = (cs * k_h / (100.0 * a * math.sqrt(E2))) ** 2
            return [y[1], -(2 + dlnH) * y[1] + src - J * y[0], y[3], -(2 + dlnH) * y[3] + src]
        if arm == "single":
            J = SRC * Oma * FC * jeans
            return [y[1], -(2 + dlnH) * y[1] + src - J * y[0], y[3], -(2 + dlnH) * y[3] + src]
        if arm == "split":
            sc = SRC * Oma * (FC * y[0] / (1 + jeans) + FB * y[2])
        elif arm == "split_m3":
            sc = SRC * Oma * (FC * y[0] * (1 - jeans) + FB * y[2])
        else:
            raise ValueError(arm)
        sb = sc if mut1 else src
        return [y[1], -(2 + dlnH) * y[1] + sc, y[3], -(2 + dlnH) * y[3] + sb]
    Ns = sorted([math.log(1 / (1 + z)) for z in zout])
    y = [ai, ai, ai, ai]
    out = {}
    te = [N for N in Ns if math.log(ai) < N <= Nend]
    sol = solve_ivp(rhs, (math.log(ai), Nend), y, method="LSODA", rtol=1e-8, atol=1e-14, t_eval=te if te else None)
    for j, N in enumerate(te):
        out[round(1 / math.exp(N) - 1, 6)] = (float(sol.y[0][j]), float(sol.y[2][j]))
    out["_end"] = sol.y[:, -1].tolist()
    return out

_N3 = None
def N3():
    """H2's background, loaded exactly as stage 1 loads it (SV5 sv5_common.load_growth)."""
    global _N3
    if _N3 is None:
        sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "SV5_growth_mechanism"))
        import sv5_common as C
        with contextlib.redirect_stdout(io.StringIO()):
            _N3 = C.load_growth()
    return _N3

def solve_h2(kJ, kgrid, zlist, arm, mut1=False):
    """frs1.py solve_h2 (copy of CTS1's SOLVE_S_SRC), copied unchanged except that N3 is fetched by the accessor above."""
    n3 = N3()
    lna_t, lnH_t, dlnH_t, H0c, Om_b0, Om_d0, ai, adec = (n3[k] for k in ("lna_t", "lnH_t", "dlnH_t", "H0c", "Om_b0", "Om_d0", "ai", "adec"))
    kgrid = np.asarray(kgrid, float); nk = len(kgrid); zgrid = np.asarray(zlist, float); lnz = np.log(1 / (1 + zgrid))
    grid = np.unique(np.concatenate([np.linspace(math.log(ai), 0.0, 6001), lnz]))
    y = np.zeros((nk, 4)); y[:, 0] = ai; y[:, 1] = ai
    rec = {}; tset = {float(x): i for i, x in enumerate(lnz)}; I4 = np.eye(4)[None, :, :]
    for n in range(len(grid) - 1):
        hh = grid[n + 1] - grid[n]; lna = 0.5 * (grid[n] + grid[n + 1]); a = math.exp(lna)
        E2 = math.exp(2 * np.interp(lna, lna_t, lnH_t)) / H0c**2; dl = float(np.interp(lna, lna_t, dlnH_t))
        Od = Om_d0 * a**-3 / E2; Ob = Om_b0 * a**-3 / E2; on = a > adec
        jeans = (kgrid / (a * kJ(a))) ** 2
        A = np.zeros((nk, 4, 4)); A[:, 0, 1] = 1; A[:, 1, 1] = -(2 + dl)
        if arm == "J" or arm == "S_m3":
            A[:, 1, 0] = 1.5 * Od * (1 - jeans)
        elif arm == "S":
            A[:, 1, 0] = 1.5 * Od / (1 + jeans)
        else:
            raise ValueError(arm)
        if on:
            A[:, 1, 2] = 1.5 * Ob; A[:, 2, 3] = 1; A[:, 3, 0] = 1.5 * Od; A[:, 3, 2] = 1.5 * Ob; A[:, 3, 3] = -(2 + dl)
            if mut1:
                A[:, 3, 0] = A[:, 1, 0]
        y = np.linalg.solve(I4 - 0.5 * hh * A, ((I4 + 0.5 * hh * A) @ y[:, :, None]))[:, :, 0]
        t = float(grid[n + 1])
        if t in tset: rec[tset[t]] = y.copy()
    dm = np.empty((nk, len(zgrid))); dc = np.empty_like(dm); db = np.empty_like(dm)
    for jz in range(len(zgrid)):
        yy = rec[jz]; a = 1 / (1 + zgrid[jz]); E2 = math.exp(2 * np.interp(math.log(a), lna_t, lnH_t)) / H0c**2
        Od = Om_d0 * a**-3 / E2; Ob = Om_b0 * a**-3 / E2; dm[:, jz] = (Od * yy[:, 0] + Ob * yy[:, 2]) / (Od + Ob)
        dc[:, jz] = yy[:, 0]; db[:, jz] = yy[:, 2]
    return dm, dc, db

def kJ_member(kc):                                                # frs1.py: mu(a) = k_c / a (physical), from the start
    if kc is None:
        return lambda a: np.inf                                   # jeans = 0 exactly (CTS1's dust reference form)
    return lambda a: kc / a

# ====================================================================== NEW: transfer (stage 1's grower, split arm, H2)
MEMBERS = [0.7, 1.0, 5.67, 14.2, 30.0, 100.0, 300.0, 1e4]
CONTROL = 1e4
STAGE1_MEMBERS = [0.7, 1.0, 5.67, 14.2, 30.0, 1e4]
TMEM = [5.67, 14.2, 30.0, 100.0]                                  # reading T's members
KNODE = np.geomspace(0.05, 400.0, 200)                            # h/Mpc, >= 100 log nodes (frozen)
ANCH = (2.2, 3.0, 4.4)
ZB = [round(2.2 + 0.2 * i, 1) for i in range(12)]

def t2_h2(kc, kh, zlist, hconv=H_MEMBER):
    """T^2 on (A) delta_m and (B) delta_b relative to the dust run, H2, split arm; kh in h/Mpc. Returns (T2A, T2B) (nk, nz)."""
    kg = np.asarray(kh, float) * hconv
    rm, _, rb = solve_h2(kJ_member(None), kg, zlist, "J")
    dm, _, db = solve_h2(kJ_member(kc), kg, zlist, "S")
    return (dm / rm) ** 2, (db / rb) ** 2

_REF1 = {}
def t2_h1(kc, kh, zlist, hconv=H_MEMBER):
    """T^2 on (A) and (B), H1 (X22's harness), split arm, jeans = (k_h h / k_c)^2; reference c_s = 0 (stage 1's ref1)."""
    TA = np.empty((len(kh), len(zlist))); TB = np.empty_like(TA)
    for i, k in enumerate(kh):
        g = grow1(float(k), "split", jeans=(float(k) * hconv / kc) ** 2, zout=tuple(zlist))
        rk = (float(k), tuple(zlist))
        if rk not in _REF1:
            _REF1[rk] = grow1(float(k), "cs", cs_fn=lambda a: 0.0, zout=tuple(zlist))
        r = _REF1[rk]
        for j, z in enumerate(zlist):
            zk = round(z, 6)
            TA[i, j] = ((FC * g[zk][0] + FB * g[zk][1]) / (FC * r[zk][0] + FB * r[zk][1])) ** 2
            TB[i, j] = (g[zk][1] / r[zk][1]) ** 2
    return TA, TB

def P(s=""):
    print(s, flush=True)

def logrun(s):
    with open(RUNLOG, "a") as fh:
        fh.write(s.rstrip() + "\n")

def cmd_transfer():
    t0 = time.time()
    os.makedirs(PARTS, exist_ok=True)
    S1 = json.load(open(os.path.join(HERE, "frs1.json")))
    KB = [float(x) for x in S1["bins_hMpc"]]; K5 = float(S1["k5_hMpc"]); KF = np.array(KB + [K5])
    # known answer (f): this code at stage 1's wavenumbers and z list, against frs1.json
    f_rows = {}; f_max = 0.0
    for kc in STAGE1_MEMBERS:
        TA, _ = t2_h2(kc, KF, [3.0, 2.0])
        for j, zs in enumerate(("z3", "z2")):
            want = np.array([S1["members"][str(kc)]["H2|split|A"]["T2"][zs][f"{k:.6f}"] for k in KF])
            dev = float(np.max(np.abs(TA[:, j] - want))); f_max = max(f_max, dev)
            f_rows[f"{kc:g}|{zs}"] = dict(max_abs_dev=dev, T2_k5=float(TA[-1, j]), stage1_T2_k5=float(want[-1]))
    f_ok = f_max <= 1e-6
    P(f"Known answer (f): T^2 (A, H2, split) at the six bins + k5, z 3 and z 2, members {STAGE1_MEMBERS}: max |this - frs1.json| "
      f"= {f_max:.3e} (line 1e-6) -> {'PASS' if f_ok else 'FAIL'}")
    # information: the production call (12 DESI z in one step grid) at stage 1's wavenumbers, z 3
    info_dev = 0.0
    for kc in STAGE1_MEMBERS:
        TA, _ = t2_h2(kc, KF, ZB)
        want = np.array([S1["members"][str(kc)]["H2|split|A"]["T2"]["z3"][f"{k:.6f}"] for k in KF])
        info_dev = max(info_dev, float(np.max(np.abs(TA[:, ZB.index(3.0)] - want))))
    P(f"  information: the production z list (12 DESI bins in one step grid) at z 3 differs from frs1.json by at most {info_dev:.3e}")
    # production tables
    TT = {}
    for kc in MEMBERS:
        TA, TB = t2_h2(kc, KNODE, ZB)
        TT[f"H2|{kc:g}"] = dict(A=TA.tolist(), B=TB.tolist())
        TA1, TB1 = t2_h1(kc, KNODE, list(ANCH))
        TT[f"H1|{kc:g}"] = dict(A=TA1.tolist(), B=TB1.tolist())
        P(f"  member {kc:g}: T2_B (H2) at k 1/3/5 h/Mpc, z 3: " + " / ".join(
            f"{np.interp(math.log(x), np.log(KNODE), TB[:, ZB.index(3.0)]):.4f}" for x in (1, 3, 5)))
    TA, TB = t2_h2(14.2, KNODE, list(ANCH), hconv=1.0)                # M3 unit slip: k_c read in h/Mpc
    TT["H2|14.2|M3_unit_slip"] = dict(A=TA.tolist(), B=TB.tolist())
    out = dict(note=NOTE, knodes_hMpc=KNODE.tolist(), z_H2=ZB, z_H1=list(ANCH), h_member=H_MEMBER, h_CLASS_H2=N3()["H0"] / 100.0,
               tables=TT, KA_f=dict(pass_=f_ok, max_abs_dev=f_max, rows=f_rows, production_zlist_info_dev=info_dev))
    tmp = os.path.join(PARTS, "transfer.json.tmp"); json.dump(out, open(tmp, "w")); os.replace(tmp, os.path.join(PARTS, "transfer.json"))
    P(f"transfer tables written; {time.time() - t0:.0f} s")
    return 0 if f_ok else 3

# ====================================================================== part driver
STOP = {"flag": False}
_TR = None
def TR():
    global _TR
    if _TR is None:
        _TR = json.load(open(os.path.join(PARTS, "transfer.json")))
    return _TR

def T2_KT(kc, z, var="B", harness="H2", tag=None, square=False):
    """T^2 on FRZ3R's table grid KT: linear in ln k between the nodes; held at the first / last node outside."""
    if kc is None:
        return np.ones_like(KT)
    tr = TR()
    key = f"{harness}|{kc:g}" + (f"|{tag}" if tag else "")
    zl = tr["z_H2"] if (harness == "H2" and not tag) else tr["z_H1"]
    j = [round(x, 1) for x in zl].index(round(z, 1))
    t = np.array(tr["tables"][key][var])[:, j]
    out = np.interp(np.log(np.maximum(KT, 1e-30)), np.log(np.array(tr["knodes_hMpc"])), t)
    return out ** 2 if square else out

_PL = {}
def Plin_KT(z):
    if z not in _PL:
        ns = frz1(); ns["set_z"](z); D = ns["S"]["D"]; L = ns["L"]
        _PL[z] = L["P_lin"](KT) * D * D
    return _PL[z]

_GRID = {}
def grid_of(N):
    if N not in _GRID:
        _GRID[N] = Grid(N, LBOX)
    return _GRID[N]

class Part:
    def __init__(self, stage, z, seed, N, tag=""):
        self.stage, self.z, self.seed, self.N, self.tag = stage, z, seed, N, tag
        self.name = os.path.join(PARTS, f"{stage}_z{z:.1f}_s{seed}_N{N}" + (f"_{tag}" if tag else "") + ".json")
        self.res = dict(note=NOTE, stage=stage, z=z, seed=seed, N=N, tag=tag, L=LBOX, fields={}, flux={}, floored={})
        self.nbuild = 0; self.nflux = 0; self.tb = 0.0; self.tf = 0.0
    def build(self, key, wk, PT, kind="lognormal"):
        t = time.time(); grid = grid_of(self.N)
        dk, Gk, info = (lognormal_smooth if kind == "lognormal" else gaussian_cut_field)(grid, wk, PT)
        kc, Pk = pk3d(grid, dk, nbins=40, kmin=0.3)
        self.res["fields"][key] = dict(info=info, P3D=Pk.tolist()); self.res["P3D_k"] = kc.tolist()
        self.tb += time.time() - t; self.nbuild += 1
        return dk, Gk
    def flux(self, tag, key, dk, lam=LAM0, gam=GAM, sF=1.0, vlos=None, T0=None):
        t = time.time(); grid = grid_of(self.N); z = self.z
        rho = gas(grid, dk, lam)
        n = int(np.sum(rho < 1e-6)); self.res["floored"][f"{tag}|{key}"] = n / rho.size
        rho = np.maximum(rho, 1e-6)
        if T0 is None:
            kv, p, inf = flux_p1d(grid, rho, z, beta_of(gam), gam, Fbar(z, sF), vlos=vlos)
        else:
            kv, p, inf = flux_p1d_T0(grid, rho, z, beta_of(gam), gam, Fbar(z, sF), T0)
        del rho
        self.res["flux"].setdefault(tag, {})[key] = dict(p=p.tolist(), **inf, Fbar=Fbar(z, sF))
        self.res["kv"] = kv.tolist(); self.res["dv"] = dv_cell(grid, z)
        self.tf += time.time() - t; self.nflux += 1
    def save(self):
        self.res.update(time_s=self.tb + self.tf, t_build=self.tb, t_flux=self.tf, nbuild=self.nbuild, nflux=self.nflux)
        tmp = self.name + ".tmp"; json.dump(self.res, open(tmp, "w")); os.replace(tmp, self.name)
        P(f"part {os.path.basename(self.name)}: {self.tb + self.tf:.0f} s ({self.nbuild} builds {self.tb:.0f} s, {self.nflux} fluxes {self.tf:.0f} s)")

def mk(stage, z, seed, N, tag=""):
    return os.path.join(PARTS, f"{stage}_z{z:.1f}_s{seed}_N{N}" + (f"_{tag}" if tag else "") + ".json")

def part_primary(z, seed, N=384, stage="prim"):
    p = Part(stage, z, seed, N); grid = grid_of(N); wk = white(grid, seed); PL = Plin_KT(z)
    dk, _ = p.build("R", wk, PL); p.flux("primary", "R", dk); del dk
    dk, _ = p.build("KA_a_T2one", wk, PL * T2_KT(None, z)); p.flux("primary", "KA_a_T2one", dk); del dk
    for kc in MEMBERS:
        dk, _ = p.build(f"{kc:g}", wk, PL * T2_KT(kc, z)); p.flux("primary", f"{kc:g}", dk); del dk
    p.save()

def part_mut(z):
    p = Part("mut", z, 0, 384); grid = grid_of(384); PL = Plin_KT(z)
    wk = white(grid, 0)
    dk, _ = p.build("M1_14.2_T2sq", wk, PL * T2_KT(14.2, z, square=True)); p.flux("primary", "M1_14.2_T2sq", dk); del dk
    dk, _ = p.build("M3_14.2_unit_slip", wk, PL * T2_KT(14.2, z, tag="M3_unit_slip")); p.flux("primary", "M3_14.2_unit_slip", dk); del dk
    del wk
    wk1 = white(grid, 1)
    dk, _ = p.build("M2_control_seed1", wk1, PL * T2_KT(CONTROL, z)); p.flux("primary", "M2_control_seed1", dk); del dk
    p.save()

THERMAL = (("lam_x0.5", dict(lam=0.5 * LAM0)), ("lam_x2", dict(lam=2.0 * LAM0)), ("lam_rec", None),
           ("gam_1.2", dict(gam=1.2)), ("gam_1.6", dict(gam=1.6)), ("Fbar_tau_x0.9", dict(sF=0.9)), ("Fbar_tau_x1.1", dict(sF=1.1)))

def part_brk_thermal(z, key):
    """lambda_P, gamma, mean-flux and velocity brackets for one field (R or a member), seed 0."""
    p = Part("brkth", z, 0, 384, tag=key); grid = grid_of(384); wk = white(grid, 0); PL = Plin_KT(z)
    kc = None if key == "R" else float(key)
    dk, Gk = p.build(key, wk, PL * T2_KT(kc, z)); del wk
    for tag, kw in THERMAL:
        p.flux(tag, key, dk, **(kw if kw is not None else dict(lam=lam_rec(z))))
    v = los_velocity(grid, Gk, z, None); del Gk
    p.flux("vel", key, dk, vlos=v); del v, dk
    p.save()

def part_brk_fields(z, group):
    """gcut: Gaussian-cut reference and members; varA: members on T^2_A (H2); H1: members on T^2_B (H1). Seed 0."""
    p = Part("brkfd", z, 0, 384, tag=group); grid = grid_of(384); wk = white(grid, 0); PL = Plin_KT(z)
    if group == "gcut":
        dk, _ = p.build("R", wk, PL, kind="gauss"); p.flux("gcut", "R", dk); del dk
        for kc in MEMBERS:
            dk, _ = p.build(f"{kc:g}", wk, PL * T2_KT(kc, z), kind="gauss"); p.flux("gcut", f"{kc:g}", dk); del dk
    else:
        for kc in MEMBERS:
            T2 = T2_KT(kc, z, var="A") if group == "varA" else T2_KT(kc, z, var="B", harness="H1")
            dk, _ = p.build(f"{kc:g}", wk, PL * T2); p.flux(group, f"{kc:g}", dk); del dk
    p.save()

TGRID = [(lf, tf, g) for lf in (0.25, 0.5, 1.0) for tf in (0.5, 1.0) for g in (1.2, 1.5)]

def part_readT(z, kc):
    p = Part("readT", z, 0, 384, tag=f"{kc:g}"); grid = grid_of(384); wk = white(grid, 0); PL = Plin_KT(z)
    dk, _ = p.build(f"{kc:g}", wk, PL * T2_KT(kc, z)); del wk
    for lf, tf, g in TGRID:
        p.flux(f"lam{lf}_T0{tf}_gam{g}", f"{kc:g}", dk, lam=lf * LAM0, gam=g, T0=tf * 1.0e4)
    del dk
    p.save()

def plan():
    """frozen order: (1) primary, (2) mutations, (3) brackets other than resolution, (4) reading T, (5) resolution.
    Within (1) the anchors come first (seed 0 then 1), so known answers (a)-(d) can be checked on the first parts."""
    S = {1: [], 2: [], 3: [], 4: [], 5: []}
    order = list(ANCH) + [z for z in ZB if z not in ANCH]
    for z in order:
        for s in (0, 1):
            S[1].append((mk("prim", z, s, 384), lambda z=z, s=s: part_primary(z, s), "prim"))
    for z in ANCH:
        S[2].append((mk("mut", z, 0, 384), lambda z=z: part_mut(z), "mut"))
    for z in ANCH:
        for key in ["R"] + [f"{kc:g}" for kc in MEMBERS]:
            S[3].append((mk("brkth", z, 0, 384, key), lambda z=z, key=key: part_brk_thermal(z, key), "brkth"))
        for g in ("gcut", "varA", "H1"):
            S[3].append((mk("brkfd", z, 0, 384, g), lambda z=z, g=g: part_brk_fields(z, g), "brkfd_" + g))
    for z in ANCH:
        for kc in TMEM:
            S[4].append((mk("readT", z, 0, 384, f"{kc:g}"), lambda z=z, kc=kc: part_readT(z, kc), "readT"))
    for z in ANCH:
        for s in (0, 1):
            S[5].append((mk("res", z, s, 256), lambda z=z, s=s: part_primary(z, s, N=256, stage="res"), "res"))
    return S

# cost units per part kind: (builds, fluxes, N)
COST = {"prim": (10, 10, 384), "mut": (3, 3, 384), "brkth": (1, 8, 384), "brkfd_gcut": (9, 9, 384), "brkfd_varA": (8, 8, 384),
        "brkfd_H1": (8, 8, 384), "readT": (1, 12, 384), "res": (10, 10, 256)}

def cmd_run(only_anchor_primary=False):
    signal.signal(signal.SIGTERM, lambda s, f: STOP.update(flag=True))
    os.makedirs(PARTS, exist_ok=True)
    if not os.path.exists(os.path.join(PARTS, "transfer.json")):
        P("transfer.json missing: run 'transfer' first"); return 2
    S = plan()
    dropped = []
    dropf = os.path.join(PARTS, "dropped_stages.json")
    if os.path.exists(dropf):
        dropped = json.load(open(dropf))["dropped"]
    t_start = time.time()
    first_done = os.path.exists(os.path.join(PARTS, "projection.json"))
    for st in (1, 2, 3, 4, 5):
        if st in dropped:
            P(f"stage {st} dropped by the frozen 10-hour rule: not computed"); continue
        for name, fn, kind in S[st]:
            if only_anchor_primary and not (st == 1 and any(f"_z{z:.1f}_" in os.path.basename(name) for z in ANCH)):
                continue
            if os.path.exists(name):
                continue
            if STOP["flag"]:
                P("SIGTERM: stopped between parts; rerun to resume"); return 75
            fn()
            if not first_done:
                d = json.load(open(name))
                tb = d["t_build"] / d["nbuild"]; tf = d["t_flux"] / d["nflux"]
                tot = 0.0; per_stage = {}
                for s2 in (1, 2, 3, 4, 5):
                    u = 0.0
                    for _, _, k2 in S[s2]:
                        nb, nf, Nn = COST[k2]; sc = (Nn / 384.0) ** 3
                        u += sc * (nb * tb + nf * tf)
                    per_stage[s2] = u; tot += u
                drop = []
                t_left = tot
                for s2 in (5, 4, 3, 2):
                    if t_left <= 10 * 3600: break
                    drop.append(s2); t_left -= per_stage[s2]
                json.dump(dict(note=NOTE, t_build=tb, t_flux=tf, per_stage_s=per_stage, total_s=tot, dropped=drop),
                          open(os.path.join(PARTS, "projection.json"), "w"), indent=1)
                json.dump(dict(note=NOTE, dropped=drop), open(dropf, "w"))
                logrun(f"PROJECTION (written by the job after its first part, {os.path.basename(name)}, before any other part): "
                       f"build {tb:.1f} s, flux {tf:.1f} s per field at N 384; stages 1-5: " +
                       ", ".join(f"{k} {v / 3600:.2f} h" for k, v in per_stage.items()) + f"; total {tot / 3600:.2f} h; "
                       f"10-hour rule -> dropped stages: {drop if drop else 'none'}")
                P(f"projection: {tot / 3600:.2f} h; dropped {drop}")
                dropped = drop; first_done = True
                if st in dropped:
                    break
    if not only_anchor_primary:
        open(os.path.join(PARTS, "run.done"), "w").write(NOTE + "\ndone\n")
    P(f"run finished; {time.time() - t_start:.0f} s this invocation")
    return 0

# ====================================================================== grader (frz3r_grade.py gate, copied)
def gate_setup():
    ss1 = os.path.join(REPO, "closure_2026_11_09", "SS1_self_shielded_conversion", "ss1_cosmo.py")
    src = open(ss1).read(); i0 = src.index("def forest_setup():"); i1 = src.index("KF = np.exp(", i0)
    ns = dict(os=os, math=math, io=io, hashlib=hashlib, tarfile=tarfile, np=np, cho_factor=cho_factor, REPO=REPO, CLIGHT=CLIGHT)
    exec(compile(src[i0:i1], "ss1_cosmo_forest_setup", "exec"), ns)
    with np.errstate(all="ignore"):
        FD = ns["forest_setup"]()
        cf, lower = FD["CF"]; Uc = np.tril(cf).T if lower else np.triu(cf); COV = Uc.T @ Uc
    return FD, COV

def cmd_grade(ka_only=False):
    OUT, OUTM = [], []
    def W(s="", m=False):
        print(s, flush=True); (OUTM if m else OUT).append(str(s))
    FD, COV = gate_setup()
    md5ok = FD["md5"] == "33d7fc21bfd3d745ed71a0bbe80ca433"
    TRJ = TR()
    def dchi2_sel(r, sel):
        d = ((r - 1.0) * FD["Pd"])[sel]; return float(d @ np.linalg.solve(COV[np.ix_(sel, sel)], d))
    def dchi2_cho(r):
        d = (r - 1.0) * FD["Pd"]; return float(d @ cho_solve(FD["CF"], d))
    ALL = np.ones(FD["NB"], bool)
    def bin_sel(z): return FD["zs"] == round(z, 2)
    def r_at_points(kv_by_z, R_by_z):
        r = np.ones(FD["NB"])
        for z in FD["ZB"]:
            z = float(z)
            if z not in R_by_z: continue
            s_ = FD["zs"] == round(z, 2); kv = np.asarray(kv_by_z[z])[1:]; R = np.asarray(R_by_z[z])[1:]
            r[s_] = np.interp(FD["ks"][s_], kv, R)
        return r
    def own_blocks(kvz, Rz, zs):
        r = r_at_points(kvz, Rz); return {z: dchi2_sel(r, bin_sel(z)) for z in zs}
    def D12(kvz, Rz):
        return dchi2_sel(r_at_points(kvz, Rz), ALL)
    def load(fn):
        return json.load(open(fn)) if os.path.exists(fn) else None
    PR = {(z, s): load(mk("prim", z, s, 384)) for z in ZB for s in (0, 1)}
    have_all_prim = all(v is not None for v in PR.values())
    RES = dict(note=NOTE, lane="FRS1 stage 2", criteria="992e8b9ef2", md5=FD["md5"], md5_ok=md5ok, NB=FD["NB"],
               h_member=H_MEMBER, h_box_Plin=0.6736, h_CLASS_H2=TRJ["h_CLASS_H2"])
    W("FRS1 stage 2 (flux level, relative to dust). " + NOTE)
    W(f"Gate: DESI DR1 P1D, {FD['NB']} points, md5 {FD['md5']} ({'matches' if md5ok else 'DOES NOT MATCH'}); "
      f"Delta chi^2 = d C^-1 d, d = (R_F - 1) P_data; gate <= 4.")
    W(f"h: member Jeans factor (k_h 0.674 / k_c)^2 (stage 1); H2 background CLASS h {TRJ['h_CLASS_H2']:.4f} (growth history only); "
      "box 20 Mpc/h, P_lin (CFG556 no-wiggle EH, sigma8 0.811, D(z) from FRZ1's set_z) and velocity per cell at h 0.6736, Om 0.3138.")
    r1 = np.ones(FD["NB"]); gate_r1 = dchi2_sel(r1, ALL); gate_r1c = dchi2_cho(r1)
    covchk = float(np.max(np.abs(COV @ cho_solve(FD["CF"], FD["Pd"]) - FD["Pd"]) / np.abs(FD["Pd"]).max()))
    W(f"Gate at r = 1: {gate_r1:.3e} (COV solve), {gate_r1c:.3e} (Cholesky); COV rebuilt from the factor, rel. residual {covchk:.1e}")
    RES["gate_r1"] = [gate_r1, gate_r1c]; RES["cov_rebuild_rel_residual"] = covchk
    # ------------------------------------------------------------------ helpers on parts
    def ratio(dB, tagB, keyB, dR, tagR, keyR):
        return np.array(dB["flux"][tagB][keyB]["p"]) / np.array(dR["flux"][tagR][keyR]["p"])
    def kvd(d): return np.array(d["kv"])
    KA = {}
    # (a)
    a_ok = True; a_rows = {}
    for (z, s), d in PR.items():
        if d is None: continue
        r = ratio(d, "primary", "KA_a_T2one", d, "primary", "R")
        ex = bool(np.all(r == 1.0)); oc = own_blocks({z: kvd(d)}, {z: r}, [z])[z]
        a_rows[f"z{z}|s{s}"] = dict(exact=ex, max_dev=float(np.max(np.abs(r - 1))), own_block=oc)
        a_ok &= ex and oc == 0.0
    KA["a"] = dict(pass_=bool(a_ok and gate_r1 == 0.0 and md5ok and all(f"z{z}|s{s}" in a_rows for z in ANCH for s in (0, 1))),
                   rows=a_rows, gate_r1=gate_r1, md5_ok=md5ok)
    W(f"Known answer (a): R_F == 1 exactly and own-block Delta chi^2 = 0 for T^2 = 1 through the member path: "
      f"{sum(v['exact'] for v in a_rows.values())}/{len(a_rows)} parts exact (anchors required, all available checked); gate(r=1) {gate_r1}; "
      f"md5 {md5ok} -> {'PASS' if KA['a']['pass_'] else 'FAIL'}")
    # (b) on the primary fields; strict reading: also on the variable-A, H1 and resolution bracket fields (seeds they have)
    def t2_at(kc, z, var="B", harness="H2", tag=None, square=False):
        t = T2_KT(kc, z, var=var, harness=harness, tag=tag, square=square)
        return [float(np.interp(math.log(x), np.log(KT[1:]), t[1:])) for x in (1.0, 3.0, 5.0)]
    def rpaint(parts_and_keys):
        arrs = []
        for dB, keyB, dR, keyR in parts_and_keys:
            arrs.append(np.array(dB["fields"][keyB]["P3D"]) / np.array(dR["fields"][keyR]["P3D"]))
        k = np.array(parts_and_keys[0][0]["P3D_k"]); m = np.nanmean(np.array(arrs), 0); ok = np.isfinite(m) & (m > 0)
        return [float(np.exp(np.interp(math.log(x), np.log(k[ok]), np.log(m[ok])))) for x in (1.0, 3.0, 5.0)]
    b_rows = {}; b_ok = True
    def bcheck(label, pk, t2):
        nonlocal b_ok
        for i, x in enumerate((1, 3, 5)):
            tol = 0.02 + 0.25 * abs(t2[i] - 1); ok = abs(pk[i] - t2[i]) <= tol
            b_rows[f"{label}|k{x}"] = dict(R_paint=pk[i], T2=t2[i], diff=pk[i] - t2[i], tol=tol, ok=bool(ok))
            b_ok &= bool(ok)
    for z in ANCH:
        if PR[(z, 0)] is None or PR[(z, 1)] is None: continue
        for kc in MEMBERS:
            bcheck(f"primary|z{z}|{kc:g}", rpaint([(PR[(z, s)], f"{kc:g}", PR[(z, s)], "R") for s in (0, 1)]), t2_at(kc, z))
    b_brk = {}
    for z in ANCH:
        for g, var, har in (("varA", "A", "H2"), ("H1", "B", "H1")):
            d = load(mk("brkfd", z, 0, 384, g))
            if d is None or PR[(z, 0)] is None: continue
            for kc in MEMBERS:
                bcheck(f"bracket {g}|z{z}|{kc:g}", rpaint([(d, f"{kc:g}", PR[(z, 0)], "R")]), t2_at(kc, z, var=var, harness=har))
        rs = [load(mk("res", z, s, 256)) for s in (0, 1)]
        if all(x is not None for x in rs):
            for kc in MEMBERS:
                bcheck(f"bracket N256|z{z}|{kc:g}", rpaint([(x, f"{kc:g}", x, "R") for x in rs]), t2_at(kc, z))
    nprim_b = sum(1 for k in b_rows if k.startswith("primary"))
    KA["b"] = dict(pass_=bool(b_ok and nprim_b == 3 * len(MEMBERS) * 3), rows=b_rows)
    worst = max(b_rows.items(), key=lambda kv: abs(kv[1]["diff"]) - kv[1]["tol"]) if b_rows else None
    W(f"Known answer (b): matter ratio M/R (pk3d, seed mean) at k 1/3/5 within 0.02 + 0.25|T2_B - 1| of T2_B: "
      f"{sum(v['ok'] for v in b_rows.values())}/{len(b_rows)} rows ok ({nprim_b} primary rows; bracket fields A, H1, N256 checked too, "
      f"strict reading); worst margin {worst[0] if worst else '-'} " + (f"(|diff| {abs(worst[1]['diff']):.4f} vs tol {worst[1]['tol']:.4f})" if worst else "")
      + f" -> {'PASS' if KA['b']['pass_'] else 'FAIL'}")
    for kk, v in b_rows.items():
        if kk.startswith("primary"):
            W(f"   (b) {kk}: M/R {v['R_paint']:.4f}  T2_B {v['T2']:.4f}  diff {v['diff']:+.4f}  tol {v['tol']:.4f}  {'ok' if v['ok'] else 'MISS'}")
    for kk, v in b_rows.items():
        if not kk.startswith("primary") and not v["ok"]:
            W(f"   (b) MISS on a bracket field {kk}: M/R {v['R_paint']:.4f}  T2 {v['T2']:.4f}  diff {v['diff']:+.4f}  tol {v['tol']:.4f}")
    # (c) control
    c_ok = True; c_rows = {}
    for z in ZB:
        if PR[(z, 0)] is None or PR[(z, 1)] is None:
            if not ka_only: c_ok = False
            continue
        kv = kvd(PR[(z, 0)]); kmax = max(float(FD["ks"][bin_sel(z)].max()), 0.5 * math.pi / (CLIGHT * 0.8 / ((1 + z) * 1215.67)))
        sel = (kv > 0) & (kv <= kmax)
        per = [ratio(PR[(z, s)], "primary", f"{CONTROL:g}", PR[(z, s)], "primary", "R") for s in (0, 1)]
        mean = 0.5 * (per[0] + per[1])
        dev_mean = float(np.max(np.abs(mean[sel] - 1))); dev_seed = max(float(np.max(np.abs(p_[sel] - 1))) for p_ in per)
        c_rows[f"{z}"] = dict(max_dev_seed_mean=dev_mean, max_dev_any_seed=dev_seed)
        c_ok &= dev_seed < 1e-3
    zav = [z for z in ZB if PR[(z, 0)] is not None and PR[(z, 1)] is not None]
    if c_ok and zav:
        kvz = {z: kvd(PR[(z, 0)]) for z in zav}
        Rz = {z: 0.5 * sum(ratio(PR[(z, s)], "primary", f"{CONTROL:g}", PR[(z, s)], "primary", "R") for s in (0, 1)) for z in zav}
        c_d = D12(kvz, Rz)
    else:
        c_d = float("nan")
    KA["c"] = dict(pass_=bool(c_ok and c_d < 0.04), rows=c_rows, dchi2=c_d)
    W(f"Known answer (c): control k_c 1e4, max |R_F - 1| over the DESI range, every bin, each seed (strict) "
      f"{max([v['max_dev_any_seed'] for v in c_rows.values()] or [float('nan')]):.2e} (line 1e-3); 12-bin Delta chi^2 {c_d:.3e} (line 0.04) "
      f"-> {'PASS' if KA['c']['pass_'] else 'FAIL'}" + ("" if have_all_prim else " [not all primary parts present]"))
    # (d)
    d_max = 0.0; nfl = 0
    for fn in sorted(glob.glob(os.path.join(PARTS, "*_N*.json"))):
        d = json.load(open(fn))
        for tag, fl in d.get("flux", {}).items():
            for key, v in fl.items():
                d_max = max(d_max, abs(v["meanF"] - v["Fbar"])); nfl += 1
                # independent check of the target itself
                sF = {"Fbar_tau_x0.9": 0.9, "Fbar_tau_x1.1": 1.1}.get(tag, 1.0)
                d_max = max(d_max, abs(v["meanF"] - Fbar(d["z"], sF)))
    KA["d"] = dict(pass_=bool(d_max <= 1e-4 and nfl > 0), max_abs=d_max, n_fluxes=nfl)
    W(f"Known answer (d): max |<F> - F_bar| over {nfl} exponential fluxes (every field and variant on disk) = {d_max:.2e} (line 1e-4) "
      f"-> {'PASS' if KA['d']['pass_'] else 'FAIL'}")
    KA["f"] = dict(pass_=bool(TRJ["KA_f"]["pass_"]), max_abs_dev=TRJ["KA_f"]["max_abs_dev"])
    W(f"Known answer (f): transfer code vs frs1.json (A, H2, split, bins + k5, z 3 / 2, stage-1 members) max |diff| "
      f"{TRJ['KA_f']['max_abs_dev']:.2e} (line 1e-6) -> {'PASS' if KA['f']['pass_'] else 'FAIL'}")
    RES["known_answers"] = KA
    KA_OK = all(v["pass_"] for v in KA.values())
    if ka_only:
        W("[ka-only: known answers on the parts present; no outputs written]")
        return 0 if KA_OK else 4
    if not have_all_prim:
        W("primary parts missing: cannot grade"); return 5
    # ------------------------------------------------------------------ primary, reading F
    kvz = {z: kvd(PR[(z, 0)]) for z in ZB}
    MEM = {}
    for kc in MEMBERS:
        key = f"{kc:g}"
        per = {s: {z: ratio(PR[(z, s)], "primary", key, PR[(z, s)], "primary", "R") for z in ZB} for s in (0, 1)}
        mean = {z: 0.5 * (per[0][z] + per[1][z]) for z in ZB}
        D = D12(kvz, mean); Dcho = dchi2_cho(r_at_points(kvz, mean))
        Ds = {s: D12(kvz, per[s]) for s in (0, 1)}
        pb = own_blocks(kvz, mean, ZB)
        anch_mean = sum(own_blocks(kvz, mean, ANCH).values())
        anch_s0 = own_blocks(kvz, per[0], ANCH)
        MEM[kc] = dict(D12=D, D12_cholesky=Dcho, per_seed=Ds, per_bin=pb, anchor_seed_mean=anch_mean,
                       anchor_s0=sum(anch_s0.values()), anchor_s0_blocks=anch_s0, sum_own_blocks_12=sum(pb.values()),
                       RF_at={f"{z}": {f"{x}": float(np.interp(x, kvz[z][1:], mean[z][1:])) for x in (0.003, 0.01, 0.02)} | {
                           "kmax_bin": float(np.interp(float(FD["ks"][bin_sel(z)].max()), kvz[z][1:], mean[z][1:]))} for z in ZB},
                       per_seed_R=per, mean_R=mean)
    # ------------------------------------------------------------------ brackets (anchor own blocks, ratio rule)
    BR = {kc: {} for kc in MEMBERS}
    BRN = ["lambda_P x 0.5", "lambda_P x 2", "lambda_P = 100 proper kpc", "gamma 1.2", "gamma 1.6", "mean flux tau_eff x 0.9",
           "mean flux tau_eff x 1.1", "peculiar velocities", "cut on the Gaussian", "variable (A)", "harness H1", "resolution N 256"]
    TAGS = dict(zip(BRN[:8], ("lam_x0.5", "lam_x2", "lam_rec", "gam_1.2", "gam_1.6", "Fbar_tau_x0.9", "Fbar_tau_x1.1", "vel")))
    BTH = {(z, key): load(mk("brkth", z, 0, 384, key)) for z in ANCH for key in ["R"] + [f"{kc:g}" for kc in MEMBERS]}
    BFD = {(z, g): load(mk("brkfd", z, 0, 384, g)) for z in ANCH for g in ("gcut", "varA", "H1")}
    RS = {(z, s): load(mk("res", z, s, 256)) for z in ANCH for s in (0, 1)}
    def bval(kc, Rb_by_z, seeds_prim):
        """bracket anchor value (sum of three own blocks), primary anchor value on the same seeds, 12-bin value by the ratio rule."""
        key = f"{kc:g}"
        Db = sum(own_blocks({z: Rb_by_z[z][0] for z in ANCH}, {z: Rb_by_z[z][1] for z in ANCH}, ANCH).values())
        Rp = {z: np.mean([MEM[kc]["per_seed_R"][s][z] for s in seeds_prim], 0) for z in ANCH}
        Dp = sum(own_blocks(kvz, Rp, ANCH).values())
        est = MEM[kc]["D12"] * Db / Dp if Dp > 0 else float("nan")
        return dict(anchor=Db, primary_anchor_same_seeds=Dp, ratio=(Db / Dp if Dp > 0 else float("nan")), est_12bin=est)
    for kc in MEMBERS:
        key = f"{kc:g}"
        for nm in BRN:
            try:
                if nm in TAGS:
                    tg = TAGS[nm]
                    if any(BTH[(z, key)] is None or BTH[(z, "R")] is None for z in ANCH): raise KeyError
                    Rb = {z: (kvd(BTH[(z, key)]), ratio(BTH[(z, key)], tg, key, BTH[(z, "R")], tg, "R")) for z in ANCH}
                    BR[kc][nm] = bval(kc, Rb, (0,))
                elif nm == "cut on the Gaussian":
                    if any(BFD[(z, "gcut")] is None for z in ANCH): raise KeyError
                    Rb = {z: (kvd(BFD[(z, "gcut")]), ratio(BFD[(z, "gcut")], "gcut", key, BFD[(z, "gcut")], "gcut", "R")) for z in ANCH}
                    BR[kc][nm] = bval(kc, Rb, (0,))
                elif nm in ("variable (A)", "harness H1"):
                    g = "varA" if nm == "variable (A)" else "H1"
                    if any(BFD[(z, g)] is None for z in ANCH): raise KeyError
                    Rb = {z: (kvd(BFD[(z, g)]), ratio(BFD[(z, g)], g, key, PR[(z, 0)], "primary", "R")) for z in ANCH}
                    BR[kc][nm] = bval(kc, Rb, (0,))
                else:
                    if any(RS[(z, s)] is None for z in ANCH for s in (0, 1)): raise KeyError
                    Rb = {z: (kvd(RS[(z, 0)]), np.mean([ratio(RS[(z, s)], "primary", key, RS[(z, s)], "primary", "R") for s in (0, 1)], 0)) for z in ANCH}
                    BR[kc][nm] = bval(kc, Rb, (0, 1))
            except KeyError:
                BR[kc][nm] = "NOT COMPUTED"
    # ------------------------------------------------------------------ reading T
    RT = {}
    for kc in TMEM:
        key = f"{kc:g}"; per_anchor = {}
        for z in ANCH:
            d = load(mk("readT", z, 0, 384, key))
            if d is None: per_anchor = None; break
            vals = {}
            for lf, tf, g in TGRID:
                tg = f"lam{lf}_T0{tf}_gam{g}"
                r = ratio(d, tg, key, PR[(z, 0)], "primary", "R")
                vals[tg] = own_blocks({z: kvd(d)}, {z: r}, [z])[z]
            best = min(vals, key=vals.get)
            per_anchor[f"{z}"] = dict(values=vals, min=vals[best], argmin=best, F_s0_own_block=MEM[kc]["anchor_s0_blocks"][z])
        if per_anchor is None:
            RT[kc] = "NOT COMPUTED"; continue
        DT = sum(v["min"] for v in per_anchor.values())
        RT[kc] = dict(per_anchor=per_anchor, dchi2_T=DT, F_anchor_s0=MEM[kc]["anchor_s0"], gate_T=bool(DT <= 4),
                      thermally_degenerate=bool(DT <= 4 and MEM[kc]["anchor_s0"] > 4))
    # ------------------------------------------------------------------ classes
    CL = {}
    for kc in MEMBERS:
        m = MEM[kc]; s0, s1 = m["per_seed"][0], m["per_seed"][1]
        brs = {nm: v for nm, v in BR[kc].items() if not isinstance(v, str)}
        missing = [nm for nm, v in BR[kc].items() if isinstance(v, str)]
        if (s0 > 4) != (s1 > 4):
            c = "NOT RESOLVED"; frag = []
        elif m["D12"] > 4:
            frag = [nm for nm, v in brs.items() if not (v["est_12bin"] > 4)]
            c = "EXCLUDED AT FLUX LEVEL" + (", FRAGILE" if frag else "")
        else:
            frag = [nm for nm, v in brs.items() if not (v["est_12bin"] <= 4)]
            c = "NOT EXCLUDED AT FLUX LEVEL" + (", FRAGILE" if frag else "")
        vals = [v["est_12bin"] for v in brs.values()]
        CL[kc] = dict(cls=c, fragile_by=frag, brackets_missing=missing, bracket_range=[min(vals), max(vals)] if vals else None)
    def base(c): return "NR" if c.startswith("NOT RESOLVED") else ("NE" if c.startswith("NOT EXCLUDED") else "EX")
    order = sorted(MEMBERS)
    mono = True; seen_ne = False
    for kc in order:
        b = base(CL[kc]["cls"])
        if b == "NE": seen_ne = True
        elif b == "EX" and seen_ne: mono = False
    noncontrol = [kc for kc in order if kc != CONTROL]
    ks = None
    for kc in sorted(noncontrol, reverse=True):
        if base(CL[kc]["cls"]) != "NE": break
        ks = kc
    below = [kc for kc in noncontrol if (ks is None or kc < ks)]
    largest_excl = max(below) if below else None
    no_ne = all(base(CL[kc]["cls"]) != "NE" for kc in noncontrol)
    reasons = []
    if not KA_OK: reasons.append("a known answer fails: " + ", ".join(k for k, v in KA.items() if not v["pass_"]))
    # mutations
    MU = {}
    def mut_anchor(keyB, tg="primary"):
        Rz = {}
        for z in ANCH:
            d = load(mk("mut", z, 0, 384))
            if d is None: return None
            Rz[z] = ratio(d, tg, keyB, PR[(z, 0)], "primary", "R")
        return sum(own_blocks(kvz, Rz, ANCH).values())
    base142 = MEM[14.2]["anchor_s0"]; basec = MEM[CONTROL]["anchor_s0"]
    m1 = mut_anchor("M1_14.2_T2sq"); m2 = mut_anchor("M2_control_seed1"); m3 = mut_anchor("M3_14.2_unit_slip")
    MU["M1_cut_doubled_in_log_14.2"] = dict(anchor=m1, primary_anchor=base142, factor=(m1 / base142 if m1 is not None else None),
                                           bites=bool(m1 is not None and m1 / base142 >= 1.5))
    MU["M2_control_other_white_noise"] = dict(anchor=m2, primary_anchor=basec, bites=bool(m2 is not None and m2 > 4))
    MU["M3_unit_slip_14.2"] = dict(anchor=m3, primary_anchor=base142, factor=(m3 / base142 if m3 is not None else None),
                                   bites=bool(m3 is not None and max(m3 / base142, base142 / m3) >= 1.25))
    MU_OK = all(v["bites"] for v in MU.values())
    if not MU_OK: reasons.append("a mutation does not bite: " + ", ".join(k for k, v in MU.items() if not v["bites"]))
    if not mono: reasons.append("classes not monotone in k_c")
    if ks is not None and base(CL[ks]["cls"]) == "NR": reasons.append("k*_flux member NOT RESOLVED")
    if largest_excl is not None and base(CL[largest_excl]["cls"]) == "NR": reasons.append(f"largest excluded member {largest_excl:g} NOT RESOLVED")
    if ks is None or no_ne:
        word = "FOREST ROW HOLDS AT FLUX LEVEL (split law; lognormal build; relative to dust)"; kstxt = "above 300"
    elif ks >= 5.67:
        word = "FOREST ROW HOLDS AT FLUX LEVEL (split law; lognormal build; relative to dust)"; kstxt = f"{ks:g}"
    elif ks > 1:
        word = "FOREST ROW LOOSENS AT FLUX LEVEL, STILL BINDS"; kstxt = f"{ks:g}"
    else:
        word = ("FOREST ROW MOVES INTO THE GALAXY-COMPATIBLE RANGE AT FLUX LEVEL (a hit awaiting an independent build, "
                "not a pass)"); kstxt = f"{ks:g}"
    frag_word = any("FRAGILE" in CL[k]["cls"] for k in (ks, largest_excl) if k is not None)
    if frag_word: word += ", FRAGILE"
    graded_word = word
    if reasons:
        word = "NO VERDICT"
    # k*_T
    kT = None; kT_ok = all(not isinstance(RT[kc], str) for kc in TMEM)
    if kT_ok:
        for kc in sorted(TMEM, reverse=True):
            if not RT[kc]["gate_T"]: break
            kT = kc
    # ------------------------------------------------------------------ print
    W("")
    W("== Reading F per member (12 bins, seed mean of the per-seed ratios; graded)")
    for kc in MEMBERS:
        m = MEM[kc]; c = CL[kc]
        W(f"-- k_c {kc:g} per Mpc" + (" (control)" if kc == CONTROL else "") +
          f": Delta chi^2 {m['D12']:.4g} (Cholesky {m['D12_cholesky']:.4g}; sum of own blocks {m['sum_own_blocks_12']:.4g}); "
          f"seeds 0 / 1: {m['per_seed'][0]:.4g} / {m['per_seed'][1]:.4g}; anchor (3 own blocks) seed mean {m['anchor_seed_mean']:.4g}, "
          f"seed 0 {m['anchor_s0']:.4g}")
        W("   per bin (own block): " + " ".join(f"{z}:{v:.3g}" for z, v in m["per_bin"].items()))
        for z in ANCH:
            ra = m["RF_at"][f"{z}"]
            W(f"   R_F at z {z}: k_v 0.003 {ra['0.003']:.4f}, 0.01 {ra['0.01']:.4f}, 0.02 {ra['0.02']:.4f} s/km, bin max {ra['kmax_bin']:.4f}")
        for nm in BRN:
            v = BR[kc][nm]
            if isinstance(v, str): W(f"   bracket {nm}: {v}"); continue
            W(f"   bracket {nm}: anchor {v['anchor']:.4g} vs primary (same seeds) {v['primary_anchor_same_seeds']:.4g}, ratio "
              f"{v['ratio']:.4g} -> 12-bin {v['est_12bin']:.4g}{'  (<= 4)' if v['est_12bin'] <= 4 else ''}")
        W(f"   CLASS: {c['cls']}" + (f" (FRAGILE by: {'; '.join(c['fragile_by'])})" if c["fragile_by"] else "") +
          (f"; brackets not computed: {', '.join(c['brackets_missing'])}" if c["brackets_missing"] else ""))
        if kc in TMEM and not isinstance(RT[kc], str):
            W(f"   reading T: Delta chi^2_T {RT[kc]['dchi2_T']:.4g} (reading F, same own blocks, seed 0: {RT[kc]['F_anchor_s0']:.4g})"
              + ("  THERMALLY DEGENERATE AT THE ANCHORS" if RT[kc]["thermally_degenerate"] else ""))
    W("")
    W("== Class table")
    W("   k_c     | Delta chi^2 | seed 0 / seed 1 | anchor s0 | bracket 12-bin range | class")
    for kc in MEMBERS:
        m = MEM[kc]; c = CL[kc]; rg = c["bracket_range"]
        W(f"   {kc:<7g} | {m['D12']:11.4g} | {m['per_seed'][0]:.4g} / {m['per_seed'][1]:.4g} | {m['anchor_s0']:9.4g} | "
          + (f"{rg[0]:.4g} to {rg[1]:.4g}" if rg else "-") + f" | {c['cls']}")
    W(f"Monotone in k_c: {mono}")
    W(f"k*_flux = {kstxt}; largest excluded member below it: {largest_excl if largest_excl is not None else '-'}")
    W("")
    W("== Reading T (thermal state free; anchors, seed 0; sets no class)")
    for kc in TMEM:
        v = RT[kc]
        if isinstance(v, str): W(f"   {kc:g}: {v}"); continue
        W(f"   {kc:g}: Delta chi^2_T {v['dchi2_T']:.4g} (gate {'<= 4' if v['gate_T'] else '> 4'}); reading F same blocks/seed {v['F_anchor_s0']:.4g}; "
          + "; ".join(f"z {z}: min {a['min']:.4g} at {a['argmin']} (F {a['F_s0_own_block']:.4g})" for z, a in v["per_anchor"].items())
          + ("  THERMALLY DEGENERATE AT THE ANCHORS" if v["thermally_degenerate"] else ""))
        for z, a in v["per_anchor"].items():
            W(f"      z {z} grid: " + " ".join(f"{t}:{x:.3g}" for t, x in a["values"].items()))
    W(f"k*_T (beside, no word) = {kT if kT is not None else ('none of 5.67-100' if kT_ok else 'NOT COMPUTED')}")
    W("")
    W("== Mutations (see frs1_flux_MUTATE.out)")
    for k, v in MU.items():
        W(f"   {k}: " + json.dumps({kk: vv for kk, vv in v.items()}))
    W("")
    W(f"STAGE WORD: {word}" + (f"  [reasons: {'; '.join(reasons)}; the numbers above are printed ungraded; the class rule would give: {graded_word}]" if reasons else ""))
    W(f"k*_flux {kstxt}; k*_T {kT if kT is not None else '-'}")
    # mutate outputs
    W("FRS1 stage 2 MUTATE outputs (control outputs, not physics). " + NOTE, m=True)
    for k, v in MU.items():
        if k.startswith("M2"):
            W(f"{k}: anchor Delta chi^2 (3 own blocks, seed 0) {v['anchor']:.4g} (unmutated control {v['primary_anchor']:.3g}); "
              f"line > 4 -> {'BITES' if v['bites'] else 'DOES NOT BITE'}", m=True)
        else:
            W(f"{k}: anchor Delta chi^2 (3 own blocks, seed 0) {v['anchor']:.4g} vs primary {v['primary_anchor']:.4g} (x {v['factor']:.4g}); "
              f"line {'>= 1.5 rise' if k.startswith('M1') else '>= 1.25 either way'} -> {'BITES' if v['bites'] else 'DOES NOT BITE'}", m=True)
    W(f"MUTATE: {'ALL BITE' if MU_OK else 'NOT ALL BITE'}", m=True)
    def clean(o):
        if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items() if k not in ("per_seed_R", "mean_R")}
        if isinstance(o, (list, tuple)): return [clean(v) for v in o]
        if isinstance(o, np.ndarray): return o.tolist()
        if isinstance(o, (np.floating,)): return float(o)
        if isinstance(o, (np.bool_,)): return bool(o)
        return o
    RES.update(members={f"{k:g}": clean(v) for k, v in MEM.items()}, brackets={f"{k:g}": clean(v) for k, v in BR.items()},
               classes={f"{k:g}": v for k, v in CL.items()}, monotone=mono, kstar_flux=kstxt, largest_excluded=largest_excl,
               reading_T={f"{k:g}": clean(v) for k, v in RT.items()}, kstar_T=kT, mutations=MU, word=word, word_by_class_rule=graded_word,
               no_verdict_reasons=reasons, KA_all_pass=KA_OK)
    json.dump(clean(RES), open(os.path.join(HERE, "frs1_flux.json"), "w"), indent=1)
    open(os.path.join(HERE, "frs1_flux.out"), "w").write("\n".join(OUT) + "\n")
    json.dump(clean(dict(note=NOTE, lane="FRS1 stage 2 MUTATE", mutations=MU, all_bite=MU_OK)),
              open(os.path.join(HERE, "frs1_flux_MUTATE.json"), "w"), indent=1)
    open(os.path.join(HERE, "frs1_flux_MUTATE.out"), "w").write("\n".join(OUTM) + "\n")
    return 0

if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else ""
    if c == "transfer": sys.exit(cmd_transfer())
    if c == "run": sys.exit(cmd_run(only_anchor_primary="--only-anchor-primary" in sys.argv))
    if c == "grade": sys.exit(cmd_grade(ka_only="--ka-only" in sys.argv))
    print(__doc__); sys.exit(2)
