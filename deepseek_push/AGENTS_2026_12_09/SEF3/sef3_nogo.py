#!/usr/bin/env python3
"""SEF3 stage D: why the cross term cannot cancel the S' term - the exact structural no-go.

The two linear-in-delta-chi sources in the chi equation:
    template     :  -2 d_i[ S(T) m G_i ]                                  (vector divergence, rank 1)
    S' term      :  +(2/3) d_i d_j[ S'(T) W_Q c^2 X^TF_ij / K ]            (double divergence, rank 2)
    cross term   :  +2u d_i(Phi_b) d_i(delta chi) = 2u G_i d_i(delta chi)  (vector, rank 1, SAME rank as the template)

Cancellation of the S' term by the cross term needs  u G_i = -(1/3) d_j[ S'(K) W_Q X^TF_ij / K ]  for every i,
i.e. a single scalar u must equal three component ratios.  This script computes those ratios.
    python3 sef3_nogo.py   ->  sef3_nogo.out / sef3_nogo.json
Information only. Adopts nothing, changes no gate word. Footings never pooled.
"""
import os, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
G_SI, MSUN, T_HOST = 6.6743e-11, 1.98892e30, 9.078628914060305e-30
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
GCAS, AU, PARK = 2.32e-10, 1.495978707e11, 5.2e-27
N, TS = 0.7, 10 ** (-203 / 8)
nu = lambda y: 0.5 + np.sqrt(0.25 + 1 / np.maximum(y, 1e-300))
_YS = np.logspace(-8, 9, 8001)
_I = 2 * _YS * (nu(_YS) - 1)
_CUM = np.concatenate([[(4 / 3) * _YS[0] ** 1.5], (4 / 3) * _YS[0] ** 1.5 + np.cumsum(0.5 * (_I[1:] + _I[:-1]) * np.diff(_YS))])
WQ = lambda g, a0: a0 ** 2 * np.interp(np.log(g / a0), np.log(_YS), _CUM)
Sf = lambda K: 1 / (1 + (K / TS) ** N)
Sp = lambda K: -N * (K / TS) ** N / K / (1 + (K / TS) ** N) ** 2
out, RES = [], {}


def P(s=""):
    print(s, flush=True)
    out.append(str(s))


P("== The two sources in the chi equation ==")
P("  template    : -2 d_i[ S(T) m G_i ]                     -> a vector divergence")
P("  S' term     : +(2/3) d_i d_j[ S'(T) W_Q c^2 X^TF_ij/K ] -> a double divergence of a traceless tensor")
P("  cross term  : +2u G_i d_i(dchi), G = grad Phi_b        -> a vector, the SAME rank as the template")
P("  cancellation needs  u = -d_j[S' W_Q X^TF_ij / K] / (3 G_i)  for EVERY i; one scalar u, three ratios.")

P("\n== The ratio in the Sun's frame, r and theta components ==")
RES["components"] = {}


def fields(f, r, th):
    """Cartesian-consistent components in the (r, theta) plane, phi = 0, z-hat = the Galactic field direction."""
    a0 = A0[f]
    ge = GCAS
    gs = G_SI * MSUN / r ** 2
    # the background gradient
    gr = gs - ge * np.cos(th)          # +rhat component of g = -gs rhat + ge zhat?  RGT1: gm^2 = gs^2+ge^2-2 gs ge cos th
    gt = -ge * np.sin(th)
    # (RGT1's g = gs rhat - ge zhat, with theta measured from zhat; the radial component along rhat is gs - ge cos th)
    gm = np.sqrt(np.maximum(gs ** 2 + ge ** 2 - 2 * gs * ge * np.cos(th), 1e-300))
    K = 2 * G_SI * MSUN / r ** 3 + T_HOST
    W = WQ(gm, a0)
    return gr, gt, gm, K, W


def A_tensor(f, r, th):
    """A_ij = S'(K) W_Q X^TF_ij / K in the (r, theta) orthonormal frame."""
    gr, gt, gm, K, W = fields(f, r, th)
    Xrr = 2 * G_SI * MSUN / r ** 3
    Xtt = -G_SI * MSUN / r ** 3
    c = Sp(K) * W / K
    return c * Xrr, c * Xtt, gr, gt


P("  frame: rhat, that,  A = diag(2c, -c, -c) GM/r^3 with c = S'(K) W_Q/K;  traceless, A_tt = A_pp = -A_rr/2")
P("  divergence on a traceless axisymmetric A:  V_r = d_r A_rr + 3 A_rr/r ;  V_th = -(1/(2r)) d_th A_rr")
P("  (this is RGT1's sp_terms up to the overall 3: V_r = 3 (dC/dr + 3C/r) with C = S'<W_Q>/3)")
for f in A0:
    rr = np.geomspace(600 * AU, 3e5 * AU, 4001)
    thg = np.linspace(0.15, np.pi - 0.15, 25)
    R, TH = np.meshgrid(rr, thg, indexing='ij')
    Arr, Att, gr, gt = A_tensor(f, R, TH)
    dArr_dr = np.gradient(Arr, rr, axis=0)
    dArr_dth = np.gradient(Arr, thg[1] - thg[0], axis=1)
    Vr = dArr_dr + 3 * Arr / R
    Vth = -dArr_dth / (2 * R)
    u_r = -Vr / (2 * gr)
    with np.errstate(all='ignore'):
        u_th = -Vth / (2 * gt)
    sel = (TH > 0.6) & (TH < 2.4) & (R > 1e3 * AU) & (R < 1e5 * AU)
    ur, uth = u_r[sel], u_th[sel]
    rat = np.abs(ur / uth)
    RES["components"][f] = dict(
        u_r_min=float(ur.min()), u_r_median=float(np.median(ur)), u_r_max=float(ur.max()),
        u_th_min=float(np.nanmin(uth)), u_th_median=float(np.nanmedian(uth)), u_th_max=float(np.nanmax(uth)),
        ratio_median=float(np.nanmedian(rat)), ratio_min=float(np.nanmin(rat)), ratio_max=float(np.nanmax(rat)))
    P(f"  [{f}] u needed from the r component:      [{ur.min():+.3e}, {ur.max():+.3e}], median {np.median(ur):+.3e}")
    P(f"        u needed from the theta component: [{np.nanmin(uth):+.3e}, {np.nanmax(uth):+.3e}], median {np.nanmedian(uth):+.3e}")
    P(f"        |u_r/u_th| median {np.nanmedian(rat):.3e}, range [{np.nanmin(rat):.3e}, {np.nanmax(rat):.3e}]")
    P(f"        -> no single scalar u reproduces both components.")

P("\n== The theta dependence at fixed r (1e4 AU) ==")
RES["theta_dependence"] = {}
for f in A0:
    rr = np.array([1e4 * AU])[:, None]
    thg = np.linspace(0.2, np.pi - 0.2, 21)[None, :]
    Arr, Att, gr, gt = A_tensor(f, rr + 0 * thg, thg)
    Vr = 3 * Arr / rr                      # algebraic part (the radial derivative part is r-only)
    Vth = -np.gradient(Arr, axis=1) / (2 * rr)
    ur = -Vr / (2 * gr)
    uth = -Vth / (2 * gt)
    RES["theta_dependence"][f] = dict(theta=[float(x) for x in thg[0]], u_r=[float(x) for x in ur[0]],
                                      u_th=[float(x) for x in uth[0]])
    P(f"  [{f}] theta = " + ", ".join(f"{x:.2f}" for x in thg[0]))
    P(f"        u_r  = " + ", ".join(f"{x:+.3e}" for x in ur[0]))
    P(f"        u_th = " + ", ".join(f"{x:+.3e}" for x in uth[0]))

P("\n== Summary of the no-go ==")
P("  1. The cross term's only linear-in-dchi contribution is the vector 2u G_i. The S' term's is the tensor")
P("     divergence V_i = (2/3) d_j[S' W_Q c^2 X^TF_ij / K]: a double divergence of a traceless symmetric tensor.")
P("  2. Cancellation needs u = -V_i/(2 G_i) to be one number for i = r, theta, phi. The r and theta ratios")
P("     differ by orders of magnitude (table above) and vary by > 6 dex with radius (sef3_sun.out).")
P("  3. A constant u therefore cancels the S' term nowhere; it rescales it by 1 + O(u) everywhere.")
P("  4. Magnitude: the window has u <= 1.25e-5. The required u is 0.45 (median) at the Sun and 0.01, 0.30,")
P("     1.65, 4.75 in binaries at 5, 12, 20, 30 kAU: 4.6 to 6 dex above the window, and > 1 where the")
P("     static law's G rescale (1-u)^-2 diverges.")

json.dump(RES, open(os.path.join(HERE, "sef3_nogo.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "sef3_nogo.out"), "w").write("\n".join(out) + "\n")
