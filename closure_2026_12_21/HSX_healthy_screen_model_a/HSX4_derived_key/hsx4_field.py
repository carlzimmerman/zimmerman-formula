#!/usr/bin/env python3
"""HSX4 field part: the filter's sensitivity to its length, s(x) = dS_filter/dl^2(x), on 3D FFT grids, and what it does
when the length is keyed on a field (CANDIDATES.md items 4 and 5).
    nice -n 10 python3 -B hsx4_field.py   -> hsx4_field.out, hsx4_field.json
Natural units for each system: G = 1, its mass M = 1, a0 = 1, so lengths are in r_M = sqrt(G M / a0) and fields in a0.
Model A (SHO25): l^2(X) = l_lo^2 + (l_hi^2 - l_lo^2) exp(-(X/X_c)^2).
  s(x) = (1/2) Int_0^1 dt grad(e^{tL} rho^) . grad(e^{(1-t)L} phi_N),  rho^ = (1/4 pi G) div[(nu - 1) grad K phi_N],
  e^{tL} = Gaussian smoothing of width sqrt(t) l (uniform l near each system, as model A has there).
Information only. Footings never pooled. kappa = 1/2 FITTED."""
import os, sys, json, math, time, resource
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.special import erf
from scipy.interpolate import RegularGridInterpolator
np.seterr(all="ignore")
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
OUT, FAILS, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg):
    P(f"{'PASS' if ok else 'FAIL'} {name}: {msg}")
    if not ok: FAILS.append(name)
FOOT = ("canonical", "alt"); A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
G, MS, AU, PC, KPC = 6.6743e-11, 1.98892e30, 1.495978707e11, 3.0856775814913673e16, 3.0856775814913673e19
KAU = 1e3 * AU; PARK = 5.2e-27; PLAN = {"Earth": (1.0, 8.6e-15), "Mars": (1.524, 1.40e-15), "Saturn": (9.58, 6.9e-15)}
LLO = {"canonical": 6.978, "alt": 7.234}; LHI_PC = 30.0; XC_A = 0.12
SHO25_DE = {"canonical": -7.095e3, "alt": -8.357e3}          # J/kg per solar mass, sho25.out section 2
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / np.maximum(y, 1e-300))
eta_of = lambda g, a0: (g / a0) ** 2 / (1 + g / a0)
def mG(t):
    t = np.asarray(t, float); return np.where(t < 1e-2, math.sqrt(2 / math.pi) * (t ** 3 / 3 - t ** 5 / 10), erf(t / math.sqrt(2)) - math.sqrt(2 / math.pi) * t * np.exp(-t * t / 2))
def h_sw(X, xc): return np.exp(-(np.asarray(X, float) / xc) ** 2)
def l2(X, llo, lhi, xc): return llo ** 2 + (lhi ** 2 - llo ** 2) * h_sw(X, xc)
def dl2(X, llo, lhi, xc): return (lhi ** 2 - llo ** 2) * (-2 * np.asarray(X, float) / xc ** 2) * h_sw(X, xc)
def d2l2(X, llo, lhi, xc): X = np.asarray(X, float); return (lhi ** 2 - llo ** 2) * (4 * X ** 2 / xc ** 4 - 2 / xc ** 2) * h_sw(X, xc)
TN, TW = np.polynomial.legendre.leggauss(16); TN = 0.5 * (TN + 1); TW = 0.5 * TW

class Grid:
    def __init__(s, N, B):
        s.N, s.B = N, B; s.dx = 2 * B / N; x = -B + (np.arange(N) + 0.5) * s.dx; s.x = x
        s.X, s.Y, s.Z = np.meshgrid(x, x, x, indexing="ij"); s.R = np.sqrt(s.X ** 2 + s.Y ** 2 + s.Z ** 2)
        k = 2 * math.pi * np.fft.fftfreq(N, d=s.dx); kr = 2 * math.pi * np.fft.rfftfreq(N, d=s.dx)
        s.KX, s.KY, s.KZ = np.meshgrid(k, k, kr, indexing="ij"); s.K2 = s.KX ** 2 + s.KY ** 2 + s.KZ ** 2
    def f(s, a): return np.fft.rfftn(a)
    def b(s, a): return np.fft.irfftn(a, s=(s.N,) * 3)
    def div(s, F): return s.b(1j * (s.KX * s.f(F[0]) + s.KY * s.f(F[1]) + s.KZ * s.f(F[2])))
    def smooth(s, a, sig): return s.b(s.f(a) * np.exp(-0.5 * s.K2 * sig ** 2))
    def grad_smooth_hat(s, ah, sig): e = np.exp(-0.5 * s.K2 * sig ** 2) * ah; return [s.b(1j * kk * e) for kk in (s.KX, s.KY, s.KZ)]

def s_field(gr, gfun, eta, xi, probes):
    """s on the grid and at probe points (n x 3), for a system whose raw Newtonian field (no external part) smoothed at width
    sigma is gfun(sigma) -> 3 arrays (and gfun(sigma, pts) at points); external Newtonian field eta along z; filter length xi.
    Returns s (grid), s at probes, rho^ (grid)."""
    gx, gy, gz = gfun(xi); gz = gz + eta; gm = np.sqrt(gx ** 2 + gy ** 2 + gz ** 2); q = nu(gm) - 1; qe = float(nu(eta)) - 1
    Fv = [q * gx, q * gy, q * gz - qe * eta]
    rho = -gr.div(Fv) / (4 * math.pi)                                         # rho^ = (1/4 pi) div(Q' grad K phi), grad K phi = -g
    rh = gr.f(rho); s = np.zeros_like(rho); sp = np.zeros(len(probes)); axes = (gr.x, gr.x, gr.x)
    for t, w in zip(TN, TW):
        dr = gr.grad_smooth_hat(rh, math.sqrt(t) * xi); sg = math.sqrt(max(1 - t, 0.0)) * xi
        hx, hy, hz = gfun(sg); hz = hz + eta                                    # grad u_{1-t} = -g_{1-t}
        s += w * (-0.5) * (dr[0] * hx + dr[1] * hy + dr[2] * hz)
        if len(probes):
            px, py, pz = gfun(sg, probes); pz = pz + eta
            ip = [RegularGridInterpolator(axes, d, bounds_error=False, fill_value=0.0)(probes) for d in dr]
            sp += w * (-0.5) * (ip[0] * px + ip[1] * py + ip[2] * pz)
    return s, sp, rho

def point_gfun(gr):
    def g(sig, pts=None):
        if pts is None: X, Y, Z, R = gr.X, gr.Y, gr.Z, gr.R
        else: X, Y, Z = pts[:, 0], pts[:, 1], pts[:, 2]; R = np.sqrt(X * X + Y * Y + Z * Z)
        m = mG(R / sig) if sig > 0 else np.ones_like(R); f = -m / R ** 3; return f * X, f * Y, f * Z
    return g

# ------------------------------------------------------------------ SHO25's energy route (copied: Qf, Istar) for the code control
MU, WMU = np.polynomial.legendre.leggauss(96); ST = np.sqrt(1 - MU ** 2); XL = np.geomspace(1e-5, 1e5, 2001)
def Qf(s): s = np.maximum(s, 1e-300); q = np.sqrt(s * s + 4 * s); return -s * s / 2 + (s + 2) / 2 * q - 2 * np.log((s + 2 + q) / 2)
def Istar(eta, xi):
    m = mG(XL / xi); gr_ = -(m / XL ** 2)[:, None] + eta * MU[None, :]; gt = -eta * ST[None, :] * np.ones_like(gr_); s = np.hypot(gr_, gt)
    d = Qf(s) - Qf(eta) - 2 * (float(nu(eta)) - 1) * eta * (-(m / XL ** 2))[:, None] * MU[None, :]; ok = XL < 1e3
    return float(np.sum(((d @ WMU) * 2 * math.pi * XL ** 3)[ok]) * math.log(XL[1] / XL[0]))

# ------------------------------------------------------------------ tidal tensor at the origin from an axisymmetric vector source
def tidal_zz(rho_, z_, Vr, Vz, dA):
    """T_zz(0) = Int V_k d_z d_z d_k (1/|y|), y = -x', azimuth done (2 pi rho). G = 1."""
    r2 = rho_ ** 2 + z_ ** 2; r = np.sqrt(r2); Vx = Vr * rho_ + Vz * z_
    integ = -Vx * (-15 * z_ ** 2 / r ** 7 + 3 / r ** 5) - 6 * Vz * z_ / r ** 5
    return float(np.sum(integ * 2 * math.pi * rho_ * dA))

HI = {}
P("HSX4 field part. Information only; footings never pooled; kappa = 1/2 FITTED. No number here moves a gate word.")
N = int(os.environ.get("HSX4_N", "160")); BOX = float(os.environ.get("HSX4_BOX", "10.0"))
gr = Grid(N, BOX); gp = point_gfun(gr)
P(f"grid {N}^3, half-width {BOX} r_M, spacing {gr.dx:.3f} r_M; Gauss-Legendre {len(TN)} nodes in t")

# =================================================================== 1. the Sun in its field: s(x), code control, A2's mechanism
P("\n== 1. The Sun in the Galactic field: s(x) and the key's own variation as a source")
FIELDS = {"1.778": 1.778e-10, "1.90": 1.90e-10, "2.32": 2.32e-10}
for f in FOOT:
    a0 = A0[f]; rM = math.sqrt(G * MS / a0); xi = LLO[f] * KAU / rM; Tunit = a0 / rM; RES[f] = {}
    for fk, gext in FIELDS.items():
        eta = eta_of(gext, a0); etat = gext / a0
        # probes: a 2D (rho, z) mesh, y = 0, covering the far side of the Sun where the raw keys dip
        zr = np.linspace(-4.0, 4.0, 801); rr = np.linspace(0.0025, 3.0, 300); RR, ZZ = np.meshgrid(rr, zr, indexing="ij")
        pts = np.column_stack([RR.ravel(), np.zeros(RR.size), ZZ.ravel()]); dA = (rr[1] - rr[0]) * (zr[1] - zr[0])
        s, sp, rho = s_field(gr, gp, eta, xi, pts); sp = sp.reshape(RR.shape)
        tot = float(np.sum(s) * gr.dx ** 3 * xi ** 2)                          # Int s l^2 d^3x = dS_f / d ln l^2
        dI = (Istar(eta, xi * 1.02) - Istar(eta, xi / 1.02)) / (4 * math.log(1.02)); ref = dI / (8 * math.pi)
        R_ = dict(int_s_l2=tot, sho25_route=ref)
        if fk == "1.778":
            refJ = SHO25_DE[f] / (a0 * rM)
            check(f"C0a_code_control_{f}", abs(tot / ref - 1) < 0.05 and abs(ref / refJ - 1) < 0.01,
                  f"Int s l^2 d^3x = {tot:+.4f} M a0 r_M; SHO25's energy route (copied) {ref:+.4f}, SHO25's printed {refJ:+.4f} (ratio {tot / ref:.3f})")
        else: P(f"[{f}] field {fk}e-10: Int s l^2 = {tot:+.4f}, energy route {ref:+.4f} (ratio {tot / ref:.3f})")
        # keys near the Sun: raw Newtonian (C0), raw clock acceleration (K-a0); unit vector of each key's field at the probes
        Rp = np.sqrt(RR ** 2 + ZZ ** 2); gNr = -RR / Rp ** 3; gNz = -ZZ / Rp ** 3
        out = {}
        for kid, ext, xc in (("C0", eta, XC_A), ("K-a0", etat, None)):
            vx, vz = gNr, gNz + ext; X = np.sqrt(vx ** 2 + vz ** 2); ux, uz = vx / X, vz / X
            xcs = [xc] if xc else [0.12, 0.25, 0.35, 0.45]
            for x_c in xcs:
                lhi = LHI_PC * PC / rM; L2 = l2(X, xi, lhi, x_c); D1 = dl2(X, xi, lhi, x_c)
                for br, fac in (("linear", 1.0), ("saturated", xi ** 4 / np.maximum(L2, 1e-300) ** 2)):
                    V = sp * D1 * fac                                                     # dS/dX; times dX/d(grad phi) = unit vector / a0
                    Tzz = tidal_zz(RR, ZZ, V * ux, V * uz, dA) * Tunit
                    q2 = 1.5 * abs(Tzz) / PARK; sat = abs(Tzz) * PLAN["Saturn"][0] * AU / PLAN["Saturn"][1]; mars = abs(Tzz) * PLAN["Mars"][0] * AU / PLAN["Mars"][1]
                    out[(kid, x_c, br)] = (q2, sat, mars)
                big = float(np.max(L2 / xi ** 2)); vol = float(np.sum((L2 > 2 * xi ** 2) * 2 * math.pi * RR) * dA)
                out[(kid, x_c, "blob")] = (big, vol)
                P(f"[{f}] {fk}e-10 {kid:5s} X_c {x_c:.2f}: length squared up to {big:.2e} x l_lo^2; volume where it more than doubles {vol:.3e} r_M^3"
                  f" ({vol / (4 / 3 * math.pi * xi ** 3):.2e} of a sphere of radius l_lo). Extra Q2 / Park: linear {out[(kid, x_c, 'linear')][0]:.2e}, saturated "
                  f"{out[(kid, x_c, 'saturated')][0]:.2e}; quadrupole pull at Saturn / its line: {out[(kid, x_c, 'linear')][1]:.2e}, {out[(kid, x_c, 'saturated')][1]:.2e}")
        R_["A2"] = {f"{k[0]}|{k[1]}|{k[2]}": v for k, v in out.items()}
        # local R on this background: 4 pi s l2''(X) (along the key) for the raw keys, at the probes
        for kid, ext, x_c in (("C0", eta, XC_A), ("K-a0", etat, 0.35)):
            vx, vz = gNr, gNz + ext; X = np.sqrt(vx ** 2 + vz ** 2); lhi = LHI_PC * PC / rM
            Rpar = 4 * math.pi * sp * d2l2(X, xi, lhi, x_c); Rper = 4 * math.pi * sp * dl2(X, xi, lhi, x_c) / X
            R_[f"R_{kid}"] = (float(np.nanmin(Rpar)), float(np.nanmax(Rpar)), float(np.nanmin(Rper)), float(np.nanmax(Rper)))
            P(f"[{f}] {fk}e-10 {kid} (X_c {x_c}): local R along the key {R_[f'R_{kid}'][0]:+.2e} to {R_[f'R_{kid}'][1]:+.2e}; across {R_[f'R_{kid}'][2]:+.2e} to {R_[f'R_{kid}'][3]:+.2e}")
        # K-a1 at the Sun: key = |total external + Sun's field smoothed at l_lo| (the filter's own operator, short branch), no saddle;
        # its variation is smoothed by the same operator: V = K[s l2'(X) unit], extra field 4 pi P_L V; tidal at the origin from the 8 cells around it
        gs = gp(xi); Xa = np.sqrt(gs[0] ** 2 + gs[1] ** 2 + (gs[2] + etat) ** 2); ua = [gs[0] / Xa, gs[1] / Xa, (gs[2] + etat) / Xa]
        near = gr.R < 3 * xi; R_["Ka1_Xmin"] = float(Xa[near].min()); R_["Ka1_Xmax"] = float(Xa[near].max()); tab = {}
        K2s = np.where(gr.K2 > 0, gr.K2, 1.0); fil = np.exp(-0.5 * gr.K2 * xi ** 2); c8 = (np.abs(gr.X) < gr.dx) & (np.abs(gr.Y) < gr.dx) & (np.abs(gr.Z) < gr.dx)
        if fk == "1.778": HI[f] = {"K-a1": R_["Ka1_Xmin"] / math.sqrt(math.log((LHI_PC * PC / (LLO[f] * KAU)) ** 2 / 2e-3)),
                                   "K-a2": etat / math.sqrt(math.log((LHI_PC * PC / (LLO[f] * KAU)) ** 2 / 2e-3))}
        for x_c in sorted({0.20, 0.25, 0.30, 0.35, 0.40, 0.45, round(HI[f]["K-a1"], 6)}):
            lhi = LHI_PC * PC / rM; D1 = dl2(Xa, xi, lhi, x_c); Vh = [gr.f(s * D1 * u) * fil for u in ua]; kV = gr.KX * Vh[0] + gr.KY * Vh[1] + gr.KZ * Vh[2]
            Tzz = float(np.mean(gr.b(-4 * math.pi * 1j * gr.KZ * gr.KZ * kV / K2s)[c8])) * Tunit; Ttr = float(np.mean(gr.b(-4 * math.pi * 1j * kV)[c8])) * Tunit
            lmax = float(np.max(l2(Xa[near], xi, lhi, x_c)) / xi ** 2 - 1)
            Rk = gr.smooth(4 * math.pi * s * d2l2(Xa, xi, lhi, x_c), xi); Rq = gr.smooth(4 * math.pi * s * dl2(Xa, xi, lhi, x_c) / Xa, xi)
            tab[x_c] = dict(Q2=1.5 * abs(Tzz - Ttr / 3) / PARK, sat=abs(Ttr / 3) * PLAN["Saturn"][0] * AU / PLAN["Saturn"][1], dl2max=lmax,
                            R=(float(Rk.min()), float(Rk.max()), float(Rq.min()), float(Rq.max())))
        R_["Ka1"] = {str(k): v for k, v in tab.items()}
        P(f"[{f}] {fk}e-10 K-a1 (clock acceleration smoothed at l_lo): key near the Sun from {R_['Ka1_Xmin']:.3f} to {R_['Ka1_Xmax']:.3f}; by X_c: " +
          "; ".join(f"{k:.2f}: length^2 up {v['dl2max']:.1e}, extra Q2/Park {v['Q2']:.1e}, Saturn {v['sat']:.1e}, R {v['R'][0]:+.1e}..{v['R'][1]:+.1e}" for k, v in tab.items()))
        # smoothed keys at the Sun: the key is the external field, uniform; leakage and slope
        smax = float(np.max(np.abs(s))); R_["s_max_abs"] = smax; R_["s_min"] = float(s.min()); R_["s_max"] = float(s.max())
        R_["eps_local_max"] = 4 * math.pi * smax * xi ** 2
        P(f"[{f}] {fk}e-10: s ranges {s.min():+.3e} to {s.max():+.3e} (natural units); 4 pi |s| l^2 at most {R_['eps_local_max']:.3e}")
        RES[f][fk] = R_
        del s, rho

# =================================================================== 2. Pal 4 in its field: s(x) and R
P("\n== 2. Pal 4 (Plummer, Ups 1.6, P4R1's E_mid field) in model A: s(x) and the key's own second variation")
PS = open(os.path.join(REPO, "closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py")).read()
import io, contextlib
ns = {"__file__": os.path.join(REPO, "closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py"), "__name__": "slice"}; argv = sys.argv; sys.argv = [argv[0]]
with contextlib.redirect_stdout(io.StringIO()): exec(PS[:PS.index("# ------------------------------------------------------------------ K2 Newton limit")], ns)
sys.argv = argv
g4 = ns["GC"]["Pal 4"]; P(f"Pal 4: L_V {g4['LV']:.3e}, r_h {g4['rhl']:.2f} pc, R_GC {g4['RGC']:.2f} kpc")
N4 = int(os.environ.get("HSX4_N4", "128"))
for f in FOOT:
    a0 = A0[f]; M = 1.6 * g4["LV"] * MS; rM = math.sqrt(G * M / a0); a = g4["rhl"] * PC / rM
    gext = float(ns["g_of"](f, "E_mid", g4["RGC"] * KPC)); eta = eta_of(gext, a0); etat = gext / a0
    lhi = LHI_PC * PC / rM; llo = LLO[f] * KAU / rM
    B4 = 8 * max(a, lhi); g4r = Grid(N4, B4)
    gN = [-(g4r.X) / (g4r.R ** 2 + a * a) ** 1.5, -(g4r.Y) / (g4r.R ** 2 + a * a) ** 1.5, -(g4r.Z) / (g4r.R ** 2 + a * a) ** 1.5]
    gNh = [g4r.f(c) for c in gN]
    def gfun4(sig, pts=None):
        if pts is not None: raise ValueError
        return [g4r.b(c * np.exp(-0.5 * g4r.K2 * sig ** 2)) for c in gNh]
    Xk = eta_of(gext, a0); lk = math.sqrt(float(l2(Xk, llo, lhi, XC_A)))         # model A's length at Pal 4 (key = 1 kpc-smoothed external field)
    s, _, rho = s_field(g4r, gfun4, eta, lk, np.zeros((0, 3)))
    # keys inside Pal 4: raw Newtonian |g_N + eta|, model A's (eta, uniform), raw clock (total: Newton + phantom), K-a2 (total smoothed at l_hi)
    gl = gfun4(lk); glz = gl[2] + eta; gm = np.sqrt(gl[0] ** 2 + gl[1] ** 2 + glz ** 2); q = nu(gm) - 1; qe = float(nu(eta)) - 1
    Fv = [q * gl[0], q * gl[1], q * glz - qe * eta]; Fh = [g4r.f(c) for c in Fv]; kF = g4r.KX * Fh[0] + g4r.KY * Fh[1] + g4r.KZ * Fh[2]
    K2s = np.where(g4r.K2 > 0, g4r.K2, 1.0); fil = np.exp(-0.5 * g4r.K2 * lk ** 2)
    gph = [g4r.b(-kk * kF / K2s * fil) for kk in (g4r.KX, g4r.KY, g4r.KZ)]      # phantom field: longitudinal part of (nu-1) g_K, smoothed again
    tot = [gN[0] + gph[0], gN[1] + gph[1], gN[2] + gph[2] + etat]
    keys = {"C0 raw Newtonian": (np.sqrt(gN[0] ** 2 + gN[1] ** 2 + (gN[2] + eta) ** 2), XC_A),
            "K-a0 raw clock": (np.sqrt(tot[0] ** 2 + tot[1] ** 2 + tot[2] ** 2), None)}
    ts = [g4r.smooth(c, lhi) for c in tot]; keys["K-a2 clock at l_hi"] = (np.sqrt(ts[0] ** 2 + ts[1] ** 2 + ts[2] ** 2), None)
    inside = g4r.R < 2 * a
    R_ = dict(a=a, lk=lk, lhi=lhi, eta=eta, etat=etat, rM=rM, s_min=float(s.min()), s_max=float(s.max()), llo=llo)
    P(f"[{f}] Pal 4: r_M {rM / PC:.2f} pc, Plummer a {a:.3f} r_M, model A length {lk * rM / PC:.2f} pc, external field (in a0) Newtonian {eta:.4f}, total {etat:.4f}")
    tot4 = float(np.sum(s) * g4r.dx ** 3 * lk ** 2)
    def I4(xi_):                                                                # SHO25's energy route with the Plummer mass smoothed (smooth_mass, copied)
        mP = XL ** 3 / (XL ** 2 + a * a) ** 1.5; am_ = np.sqrt(XL[1:] * XL[:-1])
        ms = np.array([mP[0] * float(mG(x_ / xi_)) + float(np.dot(np.diff(mP), 0.5 * (erf((x_ - am_) / (math.sqrt(2) * xi_)) + erf((x_ + am_) / (math.sqrt(2) * xi_)))
                      - xi_ / (am_ * math.sqrt(2 * math.pi)) * (np.exp(-(x_ - am_) ** 2 / (2 * xi_ ** 2)) - np.exp(-(x_ + am_) ** 2 / (2 * xi_ ** 2))))) for x_ in XL])
        gr_ = -(ms / XL ** 2)[:, None] + eta * MU[None, :]; gt = -eta * ST[None, :] * np.ones_like(gr_); sm_ = np.hypot(gr_, gt)
        d = Qf(sm_) - Qf(eta) - 2 * (float(nu(eta)) - 1) * eta * (-(ms / XL ** 2))[:, None] * MU[None, :]; ok = XL < 1e3
        return float(np.sum(((d @ WMU) * 2 * math.pi * XL ** 3)[ok]) * math.log(XL[1] / XL[0]))
    ref4 = (I4(lk * 1.02) - I4(lk / 1.02)) / (4 * math.log(1.02)) / (8 * math.pi)
    check(f"C0a_pal4_control_{f}", abs(tot4 / ref4 - 1) < 0.1, f"Pal 4: Int s l^2 = {tot4:+.4f}, energy route {ref4:+.4f} (ratio {tot4 / ref4:.3f}; line 10 per cent, the grid is coarser here)")
    P(f"[{f}]   s ranges {s.min():+.3e} to {s.max():+.3e}; 4 pi |s| l^2 at most {4 * math.pi * np.max(np.abs(s)) * lk ** 2:.3e}; Int s l^2 = {tot4:+.4f} M a0 r_M")
    for kn, (Xf, xc0) in keys.items():
        xin = Xf[inside]; P(f"[{f}]   key {kn:22s}: inside 2 r_h from {xin.min():.4f} to {xin.max():.4f} (a0)")
        R_[f"X_{kn}"] = (float(xin.min()), float(xin.max()))
    # R for each key: local (raw) or averaged over the key's smoothing (Gaussian at L_S); X_c of each key from hsx4.py's rule is not known here,
    # so R is tabulated on a grid of X_c and the main script reads the row it needs
    XCS = sorted({0.12, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, round(HI[f]["K-a1"], 6), round(HI[f]["K-a2"], 6)}); RT = {}
    for kn, (Xf, xc0) in keys.items():
        for xc in ([xc0] if xc0 else XCS):
            for LSn, LS in (("raw", 0.0), ("l_hi", lhi), ("1 kpc", KPC / rM)):
                if kn.startswith("C0") and LSn == "l_hi": continue
                Xuse = Xf if LS == 0 else (np.sqrt(sum(g4r.smooth(c, LS) ** 2 for c in (gN[0], gN[1], gN[2] + eta))) if kn.startswith("C0") else
                                          np.sqrt(sum(g4r.smooth(c, LS) ** 2 for c in tot)))
                Rp = 4 * math.pi * s * d2l2(Xuse, llo, lhi, xc); Rq = 4 * math.pi * s * dl2(Xuse, llo, lhi, xc) / Xuse
                if LS > B4 / 3:                                                      # wider than the box: dilution over the Gaussian's peak volume
                    pk = (2 * math.pi * LS ** 2) ** -1.5 * g4r.dx ** 3; Rp = np.array([float(np.sum(Rp)) * pk]); Rq = np.array([float(np.sum(Rq)) * pk])
                elif LS > 0: Rp, Rq = g4r.smooth(Rp, LS), g4r.smooth(Rq, LS)
                RT[f"{kn}|{xc}|{LSn}"] = (float(Rp.min()), float(Rp.max()), float(Rq.min()), float(Rq.max()))
    for kk_, v in RT.items():
        if kk_.split("|")[1] in ("0.12", "0.35", str(round(HI[f]["K-a2"], 6))): P(f"[{f}]   R {kk_:32s}: along {v[0]:+.3e} to {v[1]:+.3e}; across {v[2]:+.3e} to {v[3]:+.3e}")
    R_["R"] = RT; RES[f]["Pal 4"] = R_
    del s, rho, gN, gNh, tot, ts

rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 ** 3
check("resources", rss < 4, f"{rss:.2f} GB, under 4 GB"); P(f"wall {time.time() - T0:.0f} s")
P(f"\n{len(FAILS)} FAIL {FAILS}")
open(os.path.join(HERE, "hsx4_field.out"), "w").write("\n".join(OUT) + "\n")
json.dump(RES, open(os.path.join(HERE, "hsx4_field.json"), "w"), indent=1, default=float)
sys.exit(1 if FAILS else 0)
