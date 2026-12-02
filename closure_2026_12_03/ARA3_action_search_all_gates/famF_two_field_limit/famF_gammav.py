#!/usr/bin/env python3
"""ARA3 family F -- gate G2 (wide-binary gamma_v through the registered Amendment-10 mapping), a second, independent
calculation of G1's Q2 (spectral Picard solver), and the POST HOC DR4 r_b shape (ARA5's catalogue-pair route), for the
two-field members (AeST m_x -> 0) that carry nu_RAR exactly in spherical symmetry, indexed by f_G < D_min = 0.967553.

The Gaia DR4 wide-binary fit carried NO registered label when this was written. G2 uses only the registered band; the
r_b section is POST HOC information (statistical errors only, no registered weight), never a gate.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

The mapping (a COPY of prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py PARTS A, B, C2, D -- that file is never edited
or run here; the frozen pipeline wide_binary_pipeline.py is imported read-only): nonlinear per-star solve on a
(log r, theta) spherical-harmonic grid, boost table B_r(y, theta), the pipeline's own population MC (oriented), fit with
the pipeline's own isotropic estimator, debiased by the C1 control; three composition grades (per-star diagnostic,
total-mass = band FLOOR, benchmark-corrected = band TOP). VALIDATION: at f_G = 0 (one-field AQUAL = Arm A) the copy
must reproduce the four registered anchors 1.1614 / 1.1814 / 1.1917 / 1.2267 at the fixed seeds (regression pin 1e-4).

Two-field extension (exact rescaling; famF_q2_two_field.py header): the scalar psi = alpha/(1 - f_G) obeys AQUAL with
nu_psi(y) = (nu(y) - f_G)/(1 - f_G) and the Galaxy's Newtonian field y_E; the total boost is
    B_tot(y, theta) = f_G + (1 - f_G) B_psi(y, theta)        (Phi_hat linear, no external-field effect).
At saturation this is Mistele 2024 eq. (47) in this normalisation. The benchmark factor f_tm(y) of PART C2 is computed by
QUMOND quadrature and is f_G-independent IDENTICALLY at that grade (the phantom source -(grad nu_psi).g_N times (1 - f_G)
equals -(grad nu).g_N; the total-mass excess f_G + (1-f_G) nu_psi - 1 = nu - 1), so it is computed once.

Usage:  python3 famF_gammav.py [--fG 0,0.5,0.8,0.9,0.95,0.96] [--no-rb] [--twin-G1]
  --twin-G1 (planted): B_tot = (1 - f_G) B_psi (Phi_hat's f_G share dropped); check V2 (isolated law) must fail.
"""
import contextlib
import io
import json
import math
import os
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep"))
import wide_binary_pipeline as wbp  # noqa: E402  (read-only; main() is __main__-guarded)
sys.path.pop(0)

ARGS = sys.argv[1:]
FG_LIST = [0.0, 0.5, 0.8, 0.9, 0.95, 0.96]
if "--fG" in ARGS:
    FG_LIST = [float(v) for v in ARGS[ARGS.index("--fG") + 1].split(",")]
DO_RB = "--no-rb" not in ARGS
TWIN = "--twin-G1" in ARGS
TAG = "_TWIN_G1" if TWIN else ""
D_MIN = 0.9675525455590648
FAIL, NCHK = [], [0]
T0 = time.time()
OUT = {"fG_list": FG_LIST, "twin_G1": TWIN, "rows": {}}


def check(cond, label, detail=""):
    NCHK[0] += 1
    ok = bool(cond)
    print(f"  [{'ok' if ok else 'FAIL'}] {label}" + (f"   {detail}" if detail else ""), flush=True)
    if not ok:
        FAIL.append(label)
    return ok


def info(label, detail=""):
    print(f"  [info] {label}" + (f"   {detail}" if detail else ""), flush=True)


print("ARA3 famF_gammav.py -- two-field members: G2 gamma_v (registered mapping), second Q2 calculation, POST HOC r_b."
      " The DR4 wide-binary fit carried no registered label." + (f"  [PLANTED TWIN G1]" if TWIN else ""))
print(f"  f_G members: {FG_LIST} (healthy iff f_G < D_min = {D_MIN:.6f})")
assert all(0 <= f < D_MIN for f in FG_LIST)

# =================================================================================================
# PART A (copied verbatim) -- kernel, closure inversions
# =================================================================================================


def nu(y):
    y = np.asarray(y, dtype=float)
    s = np.sqrt(np.maximum(y, 1e-300))
    return 1.0 / (1.0 - np.exp(-s))


def dnu_dy(y):
    y = np.asarray(y, dtype=float)
    s = np.sqrt(np.maximum(y, 1e-300))
    u = 1.0 - np.exp(-s)
    du = np.exp(-s) / (2.0 * s)
    return -du / u**2


_YT = np.logspace(-10, 10, 40001)
_XT = _YT * nu(_YT)
assert np.all(np.diff(_XT) > 0)


def y_of_x(x):
    return np.exp(np.interp(np.log(np.asarray(x, float)), np.log(_XT), np.log(_YT)))


A0 = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
REGISTERED_A9 = {"canonical": 1.2139, "alt": 1.2592}
BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}
X_EXT = {f: wbp.GEXT_PHYS / A0[f] for f in A0}
Y_EXT = {f: float(y_of_x(X_EXT[f])) for f in A0}
check(abs(Y_EXT["canonical"] - 1.28903) < 1e-3 and abs(Y_EXT["alt"] - 0.99240) < 1e-3,
      f"A1 closure inversion reproduces y_extN {Y_EXT['canonical']:.5f} / {Y_EXT['alt']:.5f} (recorded 1.28903 / 0.99240)")


class Kern:
    """the scalar psi's AQUAL kernel for member f_G (f_G = 0: bitwise the one-field Arm A kernel)."""

    def __init__(self, fG):
        self.fG = fG
        self.XT = _YT * self.nu(_YT)
        assert np.all(np.diff(self.XT) > 0), "x_psi(y) must be monotonic (f_G < D_min)"
        dxdy = np.diff(self.XT) / np.diff(_YT)
        self.max_dydx = float(np.max(1.0 / dxdy))        # largest eigenvalue d(mu x)/dx of the linearised psi operator
        # Picard gain along the field is 1 - relax d(mu x)/dx: the registered (220, 0.55) is kept verbatim at f_G = 0;
        # stiffer members get relax <= 1.5 / max d(mu x)/dx and 600 iterations (same fixed point). The Picard change
        # metric itself stalls near 1e-3 at the poles (u = +-1, Gauss-node theta differences) for every f_G, the
        # registered f_G = 0 run included, while the boost converges; convergence is therefore judged on the boost
        # (sphere averages at r = 0.3, 1, 3, 30 r_M over the last 50 iterations), check V3.
        self.n_iter, self.relax = (220, 0.55) if fG == 0.0 else (600, min(0.55, 1.5 / self.max_dydx))

    def nu(self, y):
        return (nu(y) - self.fG) / (1.0 - self.fG)

    def dnu_dy(self, y):
        return dnu_dy(y) / (1.0 - self.fG)

    def y_of_x(self, x):
        y = np.exp(np.interp(np.log(np.asarray(x, float)), np.log(self.XT), np.log(_YT)))
        if self.fG == 0.0:
            return y                     # the registered table inversion, verbatim
        # f_G > 0: polish the table value by Newton steps on y nu_psi(y) = x (closed-form derivative). The table's
        # ~1e-7 relative error in mu is harmless at f_G = 0 but, multiplied by the stiff member's large background
        # x_psi,e (7-17), it seeds a spurious far-field phantom source of the size of the physical one (diagnosed 12-02)
        x = np.asarray(x, float)
        for _ in range(3):
            s = np.sqrt(np.maximum(y, 1e-300))
            q = np.exp(-s)
            nu_ = 1.0 / (1.0 - q)
            D_ = nu_ - (s / 2.0) * q / (1.0 - q) ** 2
            f = y * (nu_ - self.fG) / (1.0 - self.fG) - x
            y = np.maximum(y - f / ((D_ - self.fG) / (1.0 - self.fG)), 1e-300)
        return y

    def mu_of_x(self, x):
        return self.y_of_x(x) / np.asarray(x, float)


def tensors(K, yE):
    n0 = float(K.nu(yE))
    dxdy = float(n0 + yE * K.dnu_dy(yE))
    L0 = n0 / dxdy - 1.0
    return dict(nu0=n0, dxdy=dxdy, L0=L0, aq_par=n0, aq_perp=n0 / np.sqrt(1.0 + L0))


# =================================================================================================
# PART B (copied; kernel passed in) -- nonlinear per-star solver
# =================================================================================================


def set_grid(nr, nth, lmax, rmin=1e-3, rmax=3e4):
    global NR, NTH, LMAX, RMIN, RMAX, r, lnr, u_gl, w_gl, sin_th, P, dP, R2
    NR, NTH, LMAX, RMIN, RMAX = nr, nth, lmax, rmin, rmax
    r = np.logspace(np.log10(RMIN), np.log10(RMAX), NR)
    lnr = np.log(r)
    u_gl, w_gl = np.polynomial.legendre.leggauss(NTH)
    sin_th = np.sqrt(1.0 - u_gl**2)
    P = np.zeros((LMAX + 1, NTH))
    P[0] = 1.0
    P[1] = u_gl
    for l in range(1, LMAX):
        P[l + 1] = ((2 * l + 1) * u_gl * P[l] - l * P[l - 1]) / (l + 1)
    dP = np.zeros_like(P)
    for l in range(1, LMAX + 1):
        dP[l] = l * (u_gl * P[l] - P[l - 1]) / (u_gl**2 - 1.0)
    R2 = r[:, None] ** 2


set_grid(1600, 192, 48)


def project_l(S):
    return np.einsum("lt,t,rt->lr", P, w_gl, S) * (np.arange(LMAX + 1) + 0.5)[:, None]


def poisson_harmonic(S, return_l=False):
    Sl = project_l(S)
    Phi_l = np.zeros_like(Sl)
    dPhi_l = np.zeros_like(Sl)
    for l in range(LMAX + 1):
        f_in = Sl[l] * r**(l + 3)
        f_out = Sl[l] * r**(2 - l)
        I_in = np.concatenate([[0.0], np.cumsum(0.5 * (f_in[1:] + f_in[:-1]) * np.diff(lnr))])
        c_out = np.concatenate([[0.0], np.cumsum(0.5 * (f_out[1:] + f_out[:-1]) * np.diff(lnr))])
        I_out = c_out[-1] - c_out
        Phi_l[l] = -(I_in / r**(l + 1) + I_out * r**l) / (2 * l + 1)
        dPhi_l[l] = -(-(l + 1) * I_in / r**(l + 2) + l * r**(l - 1) * I_out) / (2 * l + 1)
    if return_l:
        return Phi_l
    Phi = np.einsum("lr,lt->rt", Phi_l, P)
    dPhi_dr = np.einsum("lr,lt->rt", dPhi_l, P)
    dPhi_dth_over_r = np.einsum("lr,lt,t->rt", Phi_l, dP, -sin_th) / r[:, None]
    return Phi, dPhi_dr, dPhi_dth_over_r


def gN_components(ge):
    gr = ge * u_gl[None, :] - 1.0 / R2
    gt = -ge * sin_th[None, :] + np.zeros_like(R2)
    return gr, gt


def solve_qumond(ge, K):
    gr, gt = gN_components(ge)
    gmag = np.hypot(gr, gt)
    d_dr = (-4.0 / r[:, None] ** 5 + 4.0 * ge * u_gl[None, :] / r[:, None] ** 3) / (2.0 * gmag)
    d_dth_over_r = (2.0 * ge * sin_th[None, :] / R2) / (2.0 * gmag * r[:, None])
    S = -K.dnu_dy(gmag) * (gr * d_dr + gt * d_dth_over_r)
    _, dPr, dPt = poisson_harmonic(S)
    return -1.0 / R2 - dPr, -dPt


def solve_aqual(ge, K, n_iter=None, relax=None, tol=1e-9):
    """one-field AQUAL for the kernel K (verbatim algorithm); also returns the l = 2 potential profile of the final
    anomalous field (u = -chi'), from which the Sun's q_zz is read in PART Q."""
    n_iter = K.n_iter if n_iter is None else n_iter
    relax = K.relax if relax is None else relax
    x_e = ge * float(K.nu(ge))
    g_r_star, g_t_star = solve_qumond(ge, K)
    chi_r = g_r_star + 1.0 / R2
    chi_t = g_t_star.copy()
    conv = np.inf
    w_bg = 1.0 - K.mu_of_x(x_e)
    Wr_bg = w_bg * x_e * u_gl[None, :] + np.zeros_like(R2)
    Wt_bg = -w_bg * x_e * sin_th[None, :] + np.zeros_like(R2)

    def source(chi_r, chi_t):
        Gr = x_e * u_gl[None, :] - 1.0 / R2 + chi_r
        Gt = -x_e * sin_th[None, :] + chi_t
        gmag = np.hypot(Gr, Gt)
        w = 1.0 - K.mu_of_x(np.maximum(gmag, 1e-14))
        Wr, Wt = w * Gr - Wr_bg, w * Gt - Wt_bg
        dr_term = np.gradient(R2 * Wr, lnr, axis=0) / (R2 * r[:, None])
        dth_term = -np.gradient(sin_th[None, :] * Wt * np.ones_like(R2), u_gl, axis=1) / r[:, None]
        return dr_term + dth_term

    i_mon = [int(np.argmin(np.abs(r - rv))) for rv in (0.3, 1.0, 3.0, 30.0)]
    hist = []
    for it in range(n_iter):
        T = source(chi_r, chi_t)
        _, dPr, dPt = poisson_harmonic(T)
        new_r, new_t = dPr, dPt
        dconv = max(np.max(np.abs(new_r - chi_r)) / (np.max(np.abs(chi_r)) + 1e-30),
                    np.max(np.abs(new_t - chi_t)) / (np.max(np.abs(chi_t)) + 1e-30))
        chi_r = (1 - relax) * chi_r + relax * new_r
        chi_t = (1 - relax) * chi_t + relax * new_t
        conv = dconv
        hist.append([0.5 * np.dot((1.0 - chi_r[i] * R2[i, 0]), w_gl) for i in i_mon])
        if conv < tol:
            break
    h = np.array(hist)
    stab = float(np.max(np.abs(h[-1] / h[max(0, len(h) - 51)] - 1.0)))
    Phi_l = poisson_harmonic(source(chi_r, chi_t), return_l=True)
    SOLVE_STAB.append(stab)
    return -1.0 / R2 + chi_r, chi_t, conv, it + 1, -Phi_l[2]


SOLVE_STAB = []


def boost_table(g_r_star):
    return -g_r_star * R2


def qzz_from_profile(u2, rfit=(0.012, 0.05)):
    """u = -chi' near the star is harmonic: u_2(r) = c2 r^2 -> q_zz = 2 c2 (units a0 / r_M)."""
    sel = (r > rfit[0]) & (r < rfit[1])
    c2, icpt = np.polyfit(r[sel] ** 2, u2[sel], 1)
    spread = float(np.max(np.abs((u2[sel] - icpt) / r[sel] ** 2 / c2 - 1)))
    return 2.0 * c2, spread


import importlib.util as _ilu  # noqa: E402

_spec = _ilu.spec_from_file_location("famF_q2_fv", str(HERE / "famF_q2_two_field.py"))
FV = _ilu.module_from_spec(_spec)
_argv = sys.argv
sys.argv = [sys.argv[0]]
_spec.loader.exec_module(FV)
sys.argv = _argv


def fv_boost(fG, yE):
    """independent radial boost table from the FV Newton solver (ARA2 grid): B = f_G + (1-f_G)(1 + r du_star/ds),
    u_star = u + x_e r cos(theta) (the uniform background removed). Returns B[r, c], r, c (cell centres)."""
    Gd = FV.Grid()
    xe = float(FV.z_of_y(yE, fG)) / (1.0 - fG)
    uu, it, du, mu_e, L_e = FV.solve(Gd, FV.make_m_psi(fG), xe)
    dus = np.gradient(uu + xe * Gd.r[:, None] * Gd.c[None, :], Gd.s, axis=0)
    return fG + (1.0 - fG) * (1.0 + Gd.r[:, None] * dus), Gd.r, Gd.c


# =================================================================================================
# PART B' -- solve every member, both footings; checks V2 (isolated law), V3 (saturation = Mistele eq. 47), Q (second Q2)
# =================================================================================================
print("\n" + "=" * 100 + "\nPART B -- per-star solves for each member f_G (scalar psi, total B = f_G + (1-f_G) B_psi)\n" + "=" * 100)
SOLVE = {}
i_sat = int(np.argmin(np.abs(r - 300.0)))
mask_iso = (r > 5e-3) & (r < 50.0)


def compose(fG, Bpsi):
    return (1.0 - fG) * Bpsi if TWIN else fG + (1.0 - fG) * Bpsi


for fG in FG_LIST:
    K = Kern(fG)
    # V2: isolated limit (tiny external field): B_tot = nu(y) for all theta
    gi_r, _, cvi, iti, _ = solve_aqual(1e-6, K, n_iter=160)
    Bi = compose(fG, boost_table(gi_r))
    err_iso = float(np.max(np.abs(Bi[mask_iso] / nu(1.0 / R2)[mask_iso] - 1.0)))
    check(err_iso < 5e-3, f"V2 f_G = {fG}: isolated member carries nu_RAR, max |B_tot/nu(y) - 1| = {err_iso:.2e} over "
          f"5e-3 < r < 50 r_M, all theta (Picard {cvi:.1e}, {iti} it)")
    for f in A0:
        ge = Y_EXT[f]
        gq_r, gq_t = solve_qumond(ge, K)
        ga_r, ga_t, cva, ita, u2 = solve_aqual(ge, K)
        Bpsi_a, Bpsi_q = boost_table(ga_r), boost_table(gq_r)
        SOLVE[(fG, f)] = dict(a=dict(Br=compose(fG, Bpsi_a)), q=dict(Br=compose(fG, Bpsi_q)), conv=cva, iters=ita)
        t = tensors(K, ge)
        B_pred = fG + (1.0 - fG) * t["nu0"] / np.sqrt(1.0 + t["L0"] * (1.0 - u_gl**2))   # Mistele eq. (47), this normalisation
        err_sat = float(np.max(np.abs(SOLVE[(fG, f)]["a"]["Br"][i_sat] / B_pred - 1.0)))
        stab = SOLVE_STAB[-1]
        SOLVE[(fG, f)]["boost_stability"] = stab
        SOLVE[(fG, f)]["V3_far_field_err"] = err_sat
        v3lab = (f"V3 f_G = {fG} {f}: saturated boost at r = 300 r_M vs the analytic two-field linear response (Mistele "
                 f"eq. 47) max angular error {err_sat:.4f}; sphere-avg boost at r = 0.3, 1, 3, 30 r_M moved by {stab:.1e} over "
                 f"the last 50 of {ita} Picard iterations (Picard change metric {cva:.1e}, pole-limited)")
        v3det = f"par {B_pred[np.argmax(u_gl)]:.4f} perp {B_pred[np.argmin(np.abs(u_gl))]:.4f}; L_psi(y_E) = {t['L0']:.4f}"
        if fG == 0.0:
            check(err_sat < 0.02 and stab < 1e-4, v3lab, v3det)
        else:
            # DEPARTURE D2 (RESULT.md): for the stiff members the copied spectral solver's far field (r >~ 10 r_M) carries a
            # +-2-3 % angular wiggle (not a convergence issue: 600 vs 1500 iterations and relax 0.53 vs 0.25 agree to 1e-4);
            # the far field is outside the wide-binary range (r <~ 6 r_M), which V3b validates against the FV solver
            info(v3lab + " [information for f_G > 0; see V3b]", v3det)
            check(stab < 1e-4, f"V3a f_G = {fG} {f}: boost converged (sphere averages moved {stab:.1e} < 1e-4 over the last 50 "
                  f"Picard iterations)")
            Bf, rf_, cf_ = fv_boost(fG, ge)
            Bsp = SOLVE[(fG, f)]["a"]["Br"]
            worst = 0.0
            for i in np.where((rf_ >= 0.2) & (rf_ <= 5.0))[0]:
                j = int(np.argmin(np.abs(r - rf_[i])))
                w_ = (rf_[i] - r[j - 1]) / (r[j] - r[j - 1]) if r[j] >= rf_[i] else (rf_[i] - r[j]) / (r[j + 1] - r[j])
                j0 = j - 1 if r[j] >= rf_[i] else j
                Bs_r = (1 - w_) * Bsp[j0] + w_ * Bsp[j0 + 1]                       # radial linear interpolation
                bs = np.interp(cf_[::-1], u_gl, Bs_r)[::-1]                       # onto the FV cell-centre angles
                worst = max(worst, float(np.max(np.abs(bs / Bf[i] - 1.0))))
            SOLVE[(fG, f)]["V3b_max_rel_diff_vs_FV"] = worst
            check(worst < 0.02, f"V3b f_G = {fG} {f}: wide-binary range 0.2 <= r <= 5 r_M, every angle: the spectral boost "
                  f"agrees with the independent FV Newton solver (famF_q2_two_field.py) within 2 %", f"max |rel diff| {worst:.4f}")
        qpsi, spq = qzz_from_profile(u2)
        q_tot = (1.0 - fG) * qpsi
        SOLVE[(fG, f)]["qzz_spectral"] = q_tot
        SOLVE[(fG, f)]["tensor"] = t
        info(f"f_G = {fG} {f}: spectral second-calculation |q_zz| = {abs(q_tot):.4f} at the Newtonian external field "
             f"y_E = {ge:.5f} (harmonic spread {spq:.1e}); sphere-avg saturated boost "
             f"{0.5*np.dot(SOLVE[(fG, f)]['a']['Br'][i_sat], w_gl):.4f}  ({time.time()-T0:.0f} s)")

# =================================================================================================
# PART C2 (copied verbatim) -- the two-body composition benchmark f_tm(y); f_G-independent at its QUMOND grade
# =================================================================================================
print("\n" + "=" * 100 + "\nPART C2 -- two-body benchmark f_tm(y) (computed once; identical for every f_G)\n" + "=" * 100)


def exact_two_body(y_tot, q, nrho=480, nz=960):
    Mt = 1.0
    M1, M2 = Mt / (1 + q), q * Mt / (1 + q)
    r0 = np.sqrt(Mt / y_tot)
    z1, z2 = -r0 / 2, r0 / 2
    rmax = 3.0e3 * max(r0, 1.0)
    rho = np.logspace(np.log10(1e-3 * r0), np.log10(rmax), nrho)
    zp = np.logspace(np.log10(1e-3 * r0), np.log10(rmax), nz // 2)
    z = np.concatenate([-zp[::-1], zp])
    RHO, Z = np.meshgrid(rho, z, indexing="ij")
    d1r, d1z = RHO, Z - z1
    d2r, d2z = RHO, Z - z2
    s1 = np.sqrt(d1r**2 + d1z**2)
    s2 = np.sqrt(d2r**2 + d2z**2)
    gr = -(M1 * d1r / s1**3 + M2 * d2r / s2**3)
    gz = -(M1 * d1z / s1**3 + M2 * d2z / s2**3)
    gm = np.hypot(gr, gz)
    Jrr = -(M1 * (1 / s1**3 - 3 * d1r**2 / s1**5) + M2 * (1 / s2**3 - 3 * d2r**2 / s2**5))
    Jzz = -(M1 * (1 / s1**3 - 3 * d1z**2 / s1**5) + M2 * (1 / s2**3 - 3 * d2z**2 / s2**5))
    Jrz = -(M1 * (-3 * d1r * d1z / s1**5) + M2 * (-3 * d2r * d2z / s2**5))
    dgm_r = (gr * Jrr + gz * Jrz) / np.maximum(gm, 1e-300)
    dgm_z = (gr * Jrz + gz * Jzz) / np.maximum(gm, 1e-300)
    S = -dnu_dy(gm) * (dgm_r * gr + dgm_z * gz)

    def a_ph_z(zstar):
        dz = zstar - Z
        ker = dz * RHO / np.maximum(RHO**2 + dz**2, 1e-300)**1.5
        return -0.5 * np.trapz(np.trapz(S * ker, rho, axis=0), z)

    a_rel = Mt / r0**2 + (a_ph_z(z1) - a_ph_z(z2))
    eps_ex = a_rel / (Mt / r0**2) - 1.0
    y1_, y2_ = M1 / r0**2, M2 / r0**2
    eps_ps = (nu(y2_) * M2 + nu(y1_) * M1) / Mt - 1.0
    eps_tm = float(nu(y_tot)) - 1.0
    return eps_ex, eps_ps, eps_tm


Y_BENCH = np.array([3.162, 5.62, 10.0, 17.8, 31.6])
F_TM_ROWS = []
for yv in Y_BENCH:
    row = []
    for q in (0.3, 0.5, 0.7, 1.0):
        e_ex, e_ps, e_tm = exact_two_body(yv, q)
        row.append(e_tm / e_ex)
    F_TM_ROWS.append(np.median(row))
F_TM = np.maximum(np.array(F_TM_ROWS), 1.0)
LY_BENCH = np.log10(Y_BENCH)
info(f"f_tm(y) = {', '.join(f'{v:.3f}' for v in F_TM)} at y = {', '.join(f'{v:.2f}' for v in Y_BENCH)}  ({time.time()-T0:.0f} s)")

# =================================================================================================
# PART D (copied; per-member interpolators) -- the pipeline-grade observable
# =================================================================================================
print("\n" + "=" * 100 + "\nPART D -- the frozen pipeline's estimator on each member's anisotropic boost\n" + "=" * 100)
TH_GRID = np.arccos(u_gl)[::-1]


def make_interp(key, form):
    Br = SOLVE[key][form]["Br"][:, ::-1]
    ly = np.log10(1.0 / r**2)[::-1]
    Brr = Br[::-1]

    def interp(ly_q, th_q):
        ly_q = np.clip(ly_q, ly[0], ly[-1])
        th_q = np.clip(th_q, TH_GRID[0], TH_GRID[-1])
        i = np.clip(np.searchsorted(ly, ly_q) - 1, 0, len(ly) - 2)
        j = np.clip(np.searchsorted(TH_GRID, th_q) - 1, 0, len(TH_GRID) - 2)
        fy = (ly_q - ly[i]) / (ly[i + 1] - ly[i])
        ft = (th_q - TH_GRID[j]) / (TH_GRID[j + 1] - TH_GRID[j])
        return ((1 - fy) * (1 - ft) * Brr[i, j] + fy * (1 - ft) * Brr[i + 1, j]
                + (1 - fy) * ft * Brr[i, j + 1] + fy * ft * Brr[i + 1, j + 1])
    return interp


def make_population_oriented(N, rng, a0):
    dr4 = True
    M1 = rng.uniform(0.45, 1.25, N)
    q = rng.uniform(0.30, 1.00, N)
    M2 = np.clip(q * M1, 0.15, None)
    Mt = M1 + M2
    d = (rng.uniform(25.**3, 250.**3, N))**(1 / 3.)
    p = -0.6
    lo, hi = (2 * 0.5)**p, (30 * 2.0)**p
    a_sma = (rng.uniform(hi, lo, N))**(1 / p) * wbp.KAU
    e = np.sqrt(rng.uniform(0, 1, N))
    Ma = rng.uniform(0, 2 * np.pi, N)
    E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    n_ = np.sqrt(wbp.G * Mt * wbp.MSUN / a_sma**3)
    b_ = a_sma * np.sqrt(1 - e**2)
    xo, yo = a_sma * (np.cos(E) - e), b_ * np.sin(E)
    Ed = n_ / (1 - e * np.cos(E))
    vxo, vyo = -a_sma * np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, N), rng.uniform(0, 2 * np.pi, N)
    ci = rng.uniform(-1, 1, N)
    si = np.sqrt(1 - ci**2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    Pv = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Qv = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * Pv + yo * Qv
    v3 = vxo * Pv + vyo * Qv
    r3d = np.linalg.norm(r3, axis=0)
    s_proj = np.hypot(r3[0], r3[1])
    g_true = wbp.G * Mt * wbp.MSUN / r3d**2
    eh = rng.standard_normal((3, N))
    eh /= np.linalg.norm(eh, axis=0)
    psi = np.arccos(np.clip(np.sum(r3 * eh, axis=0) / r3d, -1, 1))
    sp_norm = np.hypot(r3[0], r3[1])
    ep_norm = np.hypot(eh[0], eh[1])
    cosphi_proj = np.abs(r3[0] * eh[0] + r3[1] * eh[1]) / np.maximum(sp_norm * ep_norm, 1e-30)
    G1 = wbp.MG_of_mass(M1) + 5 * np.log10(d / 10.)
    G2 = wbp.MG_of_mass(M2) + 5 * np.log10(d / 10.)
    spm = np.sqrt(wbp.sigma_pm(G1, dr4)**2 + wbp.sigma_pm(G2, dr4)**2)
    splx = 1 / np.sqrt(wbp.sigma_plx(G1, dr4)**-2 + wbp.sigma_plx(G2, dr4)**-2)
    plx = 1000. / d
    d_obs = 1000. / (plx + splx * rng.standard_normal(N))
    dkpc = d / 1000.
    pmx, pmy = v3[0] / (4.74e3 * dkpc), v3[1] / (4.74e3 * dkpc)
    npmx, npmy = spm * rng.standard_normal(N), spm * rng.standard_normal(N)
    s_obs = s_proj * (d_obs / d)
    M_obs = Mt * (1 + 0.05 * rng.standard_normal(N))
    sel = ((s_obs > 2 * wbp.KAU) & (s_obs < 30 * wbp.KAU) & (d < 250.)
           & (np.maximum(G1, G2) < 17.) & (d_obs > 0) & (M_obs > 0.2))
    return dict(pmx=pmx[sel], pmy=pmy[sel], npmx=npmx[sel], npmy=npmy[sel],
                d_obs=d_obs[sel], s_obs=s_obs[sel], M_obs=M_obs[sel],
                g_true=g_true[sel], psi=psi[sel], cosphi_proj=cosphi_proj[sel],
                M1=M1[sel], M2=M2[sel], Mt=Mt[sel], r3d=r3d[sel],
                g_proj=wbp.G * M_obs[sel] * wbp.MSUN / s_obs[sel]**2,
                vc_obs=np.sqrt(wbp.G * M_obs[sel] * wbp.MSUN / s_obs[sel]**2 * s_obs[sel]))


def vtilde_injected(pop, gamma_sys):
    vX = (gamma_sys * pop['pmx'] + pop['npmx']) * 4.74e3 * (pop['d_obs'] / 1000.)
    vY = (gamma_sys * pop['pmy'] + pop['npmy']) * 4.74e3 * (pop['d_obs'] / 1000.)
    return np.hypot(vX, vY) / pop['vc_obs']


def gamma_full_solve(pop, key, form, composition="perstar"):
    itp = make_interp(key, form)
    a0 = A0[key[1]]
    y1 = wbp.G * pop['M1'] * wbp.MSUN / pop['r3d']**2 / a0
    y2 = wbp.G * pop['M2'] * wbp.MSUN / pop['r3d']**2 / a0
    yt = np.maximum(y1 + y2, 1e-12)
    if composition == "perstar":
        B_rel = (itp(np.log10(y2), pop['psi']) * pop['M2']
                 + itp(np.log10(np.maximum(y1, 1e-12)), np.pi - pop['psi']) * pop['M1']) / pop['Mt']
    else:
        B_rel = itp(np.log10(yt), pop['psi'])
        if composition == "corrected":
            fcorr = np.where(yt >= Y_BENCH[0], np.interp(np.log10(yt), LY_BENCH, F_TM), 1.0)
            B_rel = 1.0 + (B_rel - 1.0) / fcorr
    return np.sqrt(np.maximum(B_rel, 0.0))


def run_fit_case(pop_data, gamma_sys, mod, a0, rng):
    vt = vtilde_injected(pop_data, gamma_sys)
    logy = np.log10(pop_data['g_proj'] / a0)
    med_d, sig_d, _ = wbp.bin_medians(logy, vt, boot=200, rng=rng)
    g, sg, chi2, nb, kap = wbp.fit_gamma(med_d, sig_d, mod, wbp.GRID)
    return g, sg, kap


N_PRE = 140000


def one_seed(key, seed):
    """the original one_seed(base=True) with its rng call order kept (C1, C2, the three grades, the QUMOND fork)."""
    f = key[1]
    a0 = A0[f]
    rng = np.random.default_rng(seed)
    pop_d = make_population_oriented(N_PRE, rng, a0)
    keep = rng.permutation(len(pop_d['pmx']))[:30000]
    pop_d = {k: v[keep] for k, v in pop_d.items()}
    pop_m = wbp.make_population(400000, rng, dr4=True)
    with contextlib.redirect_stdout(io.StringIO()):
        mod = wbp.model_medians(pop_m, a0, wbp.GRID, rng)
    tgt = REGISTERED_A9[f]
    g_iso = wbp.gamma_of_y(pop_d['g_true'] / a0, tgt, wbp.y_extN(a0))
    gC1, sC1, kC1 = run_fit_case(pop_d, g_iso, mod, a0, rng)
    bias = gC1 - tgt
    out = dict(bias=bias, registered=tgt)
    y_t = pop_d['g_true'] / a0
    B_avg_r = 0.5 * np.einsum("rt,t->r", SOLVE[key]["a"]["Br"], w_gl)
    ly_grid = np.log10(1.0 / r**2)[::-1]
    B_avg = np.interp(np.log10(np.clip(y_t, 1e-9, 1e9)), ly_grid, B_avg_r[::-1])
    gC2, sC2, _ = run_fit_case(pop_d, np.sqrt(np.maximum(B_avg, 0.0)), mod, a0, rng)
    out['iso_shape'] = (gC2 - bias, sC2)
    for comp in ("perstar", "totalmass", "corrected"):
        g_, s_, k_ = run_fit_case(pop_d, gamma_full_solve(pop_d, key, "a", comp), mod, a0, rng)
        out[comp] = (g_ - bias, s_, k_)
    gQ, sQ, kQ = run_fit_case(pop_d, gamma_full_solve(pop_d, key, "q"), mod, a0, rng)
    out['qumond'] = (gQ - bias, sQ, kQ)
    return out


RESULTS = {}
for fG in FG_LIST:
    for f in A0:
        key = (fG, f)
        R = one_seed(key, 4242 + (0 if f == "canonical" else 1))
        RESULTS[key] = R
        lo, hi = BAND[f]
        fl, tp = R["totalmass"][0], R["corrected"][0]
        inter = (tp >= lo) and (fl <= hi)
        inside = (lo <= fl <= hi) and (lo <= tp <= hi)
        R["G2_overlap"] = inter
        R["G2_inside"] = inside
        print(f"  f_G = {fG:4.2f} [{f:9s}] FLOOR (total-mass) {fl:.4f} +- {R['totalmass'][1]:.4f}  TOP (corrected) {tp:.4f}  "
              f"per-star {R['perstar'][0]:.4f}  QUMOND fork {R['qumond'][0]:.4f}  iso-shape {R['iso_shape'][0]:.4f}  "
              f"kappa {R['corrected'][2]:.3f}  -> registered band {lo}-{hi}: {'INSIDE' if inside else ('OVERLAPS' if inter else 'OUTSIDE')}"
              f"  ({time.time()-T0:.0f} s)", flush=True)

if 0.0 in FG_LIST:
    R0c, R0a = RESULTS[(0.0, "canonical")], RESULTS[(0.0, "alt")]
    check(abs(R0c["totalmass"][0] - 1.1614) < 1e-4 and abs(R0c["corrected"][0] - 1.1814) < 1e-4
          and abs(R0a["totalmass"][0] - 1.1917) < 1e-4 and abs(R0a["corrected"][0] - 1.2267) < 1e-4,
          "E3 VALIDATION PIN: at f_G = 0 the copied mapping reproduces Amendment 10's four registered anchors exactly at the "
          "fixed seeds (1.1614 / 1.1814 canonical, 1.1917 / 1.2267 alt)",
          f"{R0c['totalmass'][0]:.4f} / {R0c['corrected'][0]:.4f} / {R0a['totalmass'][0]:.4f} / {R0a['corrected'][0]:.4f}")

# =================================================================================================
# PART R -- POST HOC: DR4 r_b per separation bin on the catalogue's own pairs (ARA5's route, copied)
# =================================================================================================
RB = {}
if DO_RB:
    print("\n" + "=" * 100 + "\nPART R -- POST HOC, information only: r_b per bin on the DR4 catalogue (ARA5's catalogue-pair route)"
          "\n" + "=" * 100)
    from scipy.stats import chi2 as CHI2
    CAT4 = REPO / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv"
    ARA5J = REPO / "closure_2026_12_03/ARA5_dr4_shape_test/ara5.json"
    EDGES = [2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
    RB_MEAS = np.array([0.0310, 0.0291, 0.0810, 0.0627, 0.0726, 0.0494, 0.1035])
    RB_SIG = np.array([0.0164, 0.0155, 0.0254, 0.0280, 0.0401, 0.0643, 0.0839])
    KORB = 40

    def orbits3(rng, alpha, m):
        e = rng.uniform(0, 1, m) ** (1 / (alpha + 1)); Mn = rng.uniform(0, 2 * math.pi, m); E = Mn.copy()
        for _ in range(60): E = E - (E - e * np.sin(E) - Mn) / (1 - e * np.cos(E))
        rr_ = 1 - e * np.cos(E); x = np.cos(E) - e; y = np.sqrt(1 - e * e) * np.sin(E); vx = -np.sin(E) / rr_; vy = np.sqrt(1 - e * e) * np.cos(E) / rr_
        ci = rng.uniform(-1, 1, m); w = rng.uniform(0, 2 * math.pi, m)
        X = x * np.cos(w) - y * np.sin(w); Y = x * np.sin(w) + y * np.cos(w); VX = vx * np.cos(w) - vy * np.sin(w); VY = vx * np.sin(w) + vy * np.cos(w)
        rs = np.hypot(X, Y * ci); vs = np.hypot(VX, VY * ci); si = np.sqrt(1 - ci * ci)
        return rs, vs * np.sqrt(rs), rr_ / rs, X / rr_, Y * ci / rr_, Y * si / rr_

    def cat_geometry(path, G_, MS_, AU_):
        d = np.genfromtxt(path, delimiter=",", names=True)
        s = d["sep_kAU"] * 1e3 * AU_; M1 = d["M1_msun"]; M2 = d["M2_msun"]; Mt = (M1 + M2) * MS_; n = len(s)
        lg, bg = np.radians(d["l_gal"]), np.radians(d["b_gal"]); GL, GB, GN = -np.sin(lg), -np.sin(bg) * np.cos(lg), np.cos(bg) * np.cos(lg)
        rng = np.random.default_rng(2026110302); idx = np.repeat(np.arange(n), KORB); _, vN, ratio, ux, uy, uz = orbits3(rng, 1.2, n * KORB)
        om = np.random.default_rng(2026110402).uniform(0, 2 * math.pi, n * KORB)
        mu = (np.cos(om) * ux - np.sin(om) * uy) * GL[idx] + (np.sin(om) * ux + np.cos(om) * uy) * GB[idx] + uz * GN[idx]
        return dict(n=n, idx=idx, s=s, sk_rep=d["sep_kAU"][idx], vN=vN, r3=s[idx] * ratio, mu=mu, Mt=Mt[idx])

    def rb_pred(geo, vb, nboot=20):
        v0 = geo["vN"]; v1 = v0 * vb; sk = geo["sk_rep"]; out, sig = [], []
        masks = [(sk >= lo) & (sk < hi) for lo, hi in zip(EDGES[:-1], EDGES[1:])]
        for m in masks:
            out.append(np.median(v1[m & (v1 < wbp.VTCAP)]) / np.median(v0[m & (v0 < wbp.VTCAP)]) - 1)
        rr = np.random.default_rng(7); n = geo["n"]; bs = []
        for _ in range(nboot):
            pk = rr.integers(0, n, n); ii = (pk[:, None] * KORB + np.arange(KORB)[None, :]).ravel()
            a0_, a1_, sb = v0[ii], v1[ii], sk[ii]; row = []
            for lo, hi in zip(EDGES[:-1], EDGES[1:]):
                m = (sb >= lo) & (sb < hi); row.append(np.median(a1_[m & (a1_ < wbp.VTCAP)]) / np.median(a0_[m & (a0_ < wbp.VTCAP)]) - 1)
            bs.append(row)
        return np.array(out), np.array(bs).std(0, ddof=1)

    def chi2s(rp, sp, meas=RB_MEAS):
        s2 = RB_SIG ** 2 + sp ** 2; c0 = float(np.sum((meas - rp) ** 2 / s2))
        ym, yp = 1 + meas, 1 + rp; c = float(np.sum(ym * yp / s2) / np.sum(yp * yp / s2)); c = max(c, 1.0)
        cc = float(np.sum((ym - c * yp) ** 2 / s2))
        return dict(chi2_0=c0, p_0=float(CHI2.sf(c0, 7)), c=c, chi2_c=cc, p_c=float(CHI2.sf(cc, 6)))

    geo4 = cat_geometry(CAT4, wbp.G, wbp.MSUN, wbp.AU)
    info(f"DR4 catalogue {geo4['n']} pairs x {KORB} orbits (sha256 not re-hashed here; ARA5 prints it)")
    # route validation: Newton -> 0; ARA5's closed-form M2 (isotropic EFE) reproduced from ara5.json
    _YT5 = np.logspace(-12, 12, 48001); _XT5 = _YT5 / (-np.expm1(-np.sqrt(_YT5)))
    y5 = lambda xx: np.exp(np.interp(np.log(np.asarray(xx, float)), np.log(_XT5), np.log(_YT5)))
    nu5 = lambda yy: 1.0 / (-np.expm1(-np.sqrt(np.maximum(np.asarray(yy, float), 1e-300))))
    rp0, _ = rb_pred(geo4, np.ones_like(geo4["r3"]))
    a5 = json.load(open(ARA5J))
    dev_m2 = 0.0
    for f in A0:
        yv = wbp.G * geo4["Mt"] / (geo4["r3"] ** 2 * A0[f]); yE5 = float(y5(wbp.GEXT_PHYS / A0[f]))
        rpm2, _ = rb_pred(geo4, np.sqrt(nu5(np.sqrt(yv * yv + yE5 ** 2))))
        dev_m2 = max(dev_m2, float(np.max(np.abs(rpm2 - np.array(a5["rb"][f]["M2_iso"]["rb"])))))
    check(np.all(np.abs(rp0) < 1e-12) and dev_m2 < 1e-9,
          "R0 route validation: Newton gives r_b = 0 in every bin; ARA5's isotropic-EFE model M2 reproduced from ara5.json",
          f"max |dev| M2 = {dev_m2:.1e}")
    tm = np.linspace(-1, 1, 201)
    for fG in FG_LIST:
        for f in A0:
            Br = SOLVE[(fG, f)]["a"]["Br"]                      # [r, u_gl] (u_gl ascending)
            Bt = np.array([np.interp(tm, u_gl, Br[i]) for i in range(len(r))])
            xq = geo4["r3"] / np.sqrt(wbp.G * geo4["Mt"] / A0[f])
            lx = np.log(np.clip(xq, r[0], r[-1]))
            fx = (lx - lnr[0]) / (lnr[-1] - lnr[0]) * (len(r) - 1); i = np.clip(fx.astype(int), 0, len(r) - 2); a = fx - i
            fm = (np.clip(geo4["mu"], -1, 1) + 1) / 2 * (tm.size - 1); j = np.clip(fm.astype(int), 0, tm.size - 2); b = fm - j
            B = (1 - a) * (1 - b) * Bt[i, j] + a * (1 - b) * Bt[i + 1, j] + (1 - a) * b * Bt[i, j + 1] + a * b * Bt[i + 1, j + 1]
            rp, sp = rb_pred(geo4, np.sqrt(np.maximum(B, 0.0)))
            cs = chi2s(rp, sp)
            RB[f"{fG}_{f}"] = dict(rb=rp.tolist(), sig_mc=sp.tolist(), **cs)
            print(f"  f_G = {fG:4.2f} [{f:9s}] r_b " + " ".join(f"{v:+.3f}" for v in rp) +
                  f"   chi2_0 {cs['chi2_0']:.1f} (p {cs['p_0']:.1e}); c {cs['c']:.3f}, chi2_c {cs['chi2_c']:.1f}  (POST HOC)", flush=True)
    print("  measured (DR4, registered r_b): " + " ".join(f"{v:+.3f}" for v in RB_MEAS) +
          "; ARA5's Arm A (QUMOND route): chi2 37.5 canonical / 74.5 alt")

# =================================================================================================
# PART E -- G2 words and the spectral Q2 table
# =================================================================================================
print("\n" + "=" * 100 + "\nPART E -- G2 by member (rule stated in RESULT.md: PASSES iff the member's [FLOOR, TOP] intersects the "
      "registered band on both footings; the strict reading 'both grades inside' is printed beside)\n" + "=" * 100)
for fG in FG_LIST:
    rc, ra = RESULTS[(fG, "canonical")], RESULTS[(fG, "alt")]
    word = "PASSES" if (rc["G2_overlap"] and ra["G2_overlap"]) else "FAILS"
    strict = "PASSES" if (rc["G2_inside"] and ra["G2_inside"]) else "FAILS"
    print(f"  f_G = {fG:4.2f}: canonical [{rc['totalmass'][0]:.4f}, {rc['corrected'][0]:.4f}] vs 1.1614-1.1814; alt "
          f"[{ra['totalmass'][0]:.4f}, {ra['corrected'][0]:.4f}] vs 1.1917-1.2267 -> G2 {word} (strict reading {strict}); "
          f"spectral |q_zz| {abs(SOLVE[(fG,'canonical')]['qzz_spectral']):.4f} / {abs(SOLVE[(fG,'alt')]['qzz_spectral']):.4f}")
    OUT["rows"][str(fG)] = dict(
        G2=word, G2_strict=strict,
        canonical=dict(floor=rc["totalmass"][0], top=rc["corrected"][0], perstar=rc["perstar"][0], qumond=rc["qumond"][0],
                       iso_shape=rc["iso_shape"][0], kappa_top=rc["corrected"][2], bias=rc["bias"],
                       qzz_spectral_Newtonian_split=SOLVE[(fG, "canonical")]["qzz_spectral"],
                       saturation_tensor=SOLVE[(fG, "canonical")]["tensor"]),
        alt=dict(floor=ra["totalmass"][0], top=ra["corrected"][0], perstar=ra["perstar"][0], qumond=ra["qumond"][0],
                 iso_shape=ra["iso_shape"][0], kappa_top=ra["corrected"][2], bias=ra["bias"],
                 qzz_spectral_Newtonian_split=SOLVE[(fG, "alt")]["qzz_spectral"],
                 saturation_tensor=SOLVE[(fG, "alt")]["tensor"]))
OUT["F_TM"] = F_TM.tolist()
OUT["rb_posthoc"] = RB
OUT["checks_failed"] = FAIL
OUT["n_checks"] = NCHK[0]
name = "famF_gammav" + TAG + ("" if FG_LIST == [0.0, 0.5, 0.8, 0.9, 0.95, 0.96] else "_fG" + "_".join(str(v) for v in FG_LIST))
json.dump(OUT, open(HERE / (name + ".json"), "w"), indent=1, default=float)
print(f"\nCHECKS: {NCHK[0] - len(FAIL)}/{NCHK[0]} passed" + ("" if not FAIL else f"; FAILED: {FAIL}") +
      f"   runtime {time.time()-T0:.0f} s")
sys.exit(1 if FAIL else 0)
