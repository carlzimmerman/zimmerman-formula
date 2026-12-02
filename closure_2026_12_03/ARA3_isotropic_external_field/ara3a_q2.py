#!/usr/bin/env python3
"""ARA3 family A -- gates G1 (S3, Q2) and G3 (S2, planetary anomalous acceleration) for the split-field model A-iii-Q.

Criteria FROZEN_CRITERIA.md (66d7bdf9e0), field equation as corrected in DEPARTURES D3. The DR4 wide-binary fit carried
no registered label; not used here. kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

Field equation (units G M_sun = 1, a0 = 1, length r_M = sqrt(G M / a0)):
    lap Phi = div g_N + (1 - S) div[(nu~ - 1) g_r] + S div[(nu~ - 1) g_s],
    g_s = S g_N = y_eN z^ + h(r) r^,  g_r = (1 - S) g_N = k(r) r^,  nu~ = nu( sqrt(|g_r|^2 + |g_s|^2) ),
    S = (1 - ell^2 lap)^-n,  n = 1 (Yukawa kernel) or 2 (cusp-free kernel).
A point Sun in the Galaxy's uniform Newtonian field y_eN z^. The finite-ell terms are what break spherical symmetry
(through the cross term 2 y_eN h cos(theta) in |g_s|^2) and what leak a monopole into the planetary region (through S
acting on the phantom shell at ~ r_M). Everything is computed exactly in l = 0, 1, 2 channels (Legendre projection on
64 Gauss nodes), the smoothing by TWO independent routes: (M1) finite-difference radial solve of (1 - ell^2 lap_l) u = s;
(M2) the exact Yukawa Green's function ell^-2 kappa i_l(kappa r<) k_l(kappa r>) by quadrature.

Outputs per footing and ell: Q2 (s^-2) against Park 2026 5.2e-27; the anomalous radial acceleration at Mars and Saturn
(m/s^2) against 1.4e-15 / 7.0e-15; the l = 1 non-uniform (tidal-like) acceleration at Saturn. Twin T1: a planted
P2 term in nu~ must give |Q2| above the bound.
Usage: python3 ara3a_q2.py [--twin T1]
"""
import json, math, os, sys, time
import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla
from scipy.special import spherical_in, spherical_kn

HERE = os.path.dirname(os.path.abspath(__file__))
TWIN = "--twin" in sys.argv
T0 = time.time()
G, MSUN, AU, PC = 6.67430e-11, 1.98892e30, 1.495978707e11, 3.0856775814913673e16
GM = G * MSUN
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
GE_OBS = 1.778e-10
PARK, HEES = 5.2e-27, 9.0e-27
B_MARS, B_SAT = 1.4e-15, 7.0e-15
R_MARS, R_SAT = 1.5237 * AU, 9.5826 * AU


def nu(y):
    s = np.sqrt(np.maximum(y, 1e-300))
    return 1.0 / (-np.expm1(-s))


def nu_m1(y):
    """nu - 1 = e^-s / (1 - e^-s), accurate where it is tiny."""
    s = np.sqrt(np.maximum(y, 1e-300))
    return np.exp(-s) / (-np.expm1(-s))


_YT = np.logspace(-10, 10, 40001)
_XT = _YT * nu(_YT)


def y_of_x(x):
    return float(np.exp(np.interp(math.log(x), np.log(_XT), np.log(_YT))))


XL, WL = np.polynomial.legendre.leggauss(64)   # cos(theta) nodes


def P(l, x):
    return np.polynomial.legendre.legval(x, [0] * l + [1])


def Pd(l, x):
    return np.polynomial.legendre.legval(x, np.polynomial.legendre.legder([0] * l + [1]))


def project(F, l):
    """F[r, j] on the Gauss nodes -> radial coefficient of P_l."""
    return (2 * l + 1) / 2.0 * (F * WL[None, :] * P(l, XL)[None, :]).sum(1)


def smooth_fd(r, s, l, ell, n):
    """(1 - ell^2 lap_l)^n u = s on a log grid, regular at 0, decaying at infinity (method M1)."""
    N = r.size; u = np.log(r); du = u[1] - u[0]
    # lap_l f = r^-2 [ f_uu + f_u - l(l+1) f ]
    main = 1.0 + ell ** 2 / r ** 2 * (2.0 / du ** 2 + l * (l + 1))
    up = -ell ** 2 / r ** 2 * (1.0 / du ** 2 + 0.5 / du)
    lo = -ell ** 2 / r ** 2 * (1.0 / du ** 2 - 0.5 / du)
    Amat = sps.diags([lo[1:], main, up[:-1]], [-1, 0, 1], format="csc")
    out = s.copy()
    for _ in range(n):
        out = spla.spsolve(Amat, out)
    return out


def smooth_green(r, s, l, ell, n):
    """exact Yukawa Green's function in the l channel by quadrature (method M2)."""
    kap = 1.0 / ell
    x = kap * r
    il = spherical_in(l, np.minimum(x, 600))
    kl = (2 / np.pi) * spherical_kn(l, np.minimum(x, 600))
    w = np.gradient(r)  # trapezoid-like weights on the log grid
    out = s.copy()
    for _ in range(n):
        f = out * r ** 2 * w
        inner = np.cumsum(il * f)            # sum_{r' <= r} i_l(kr') f
        outer = np.cumsum((kl * f)[::-1])[::-1]
        u = kap * (kl * (inner - 0.5 * il * f) + il * (outer - 0.5 * kl * f))
        out = u / ell ** 2
    return out


def poisson_l(r, src, l):
    """lap Phi_l = src_l : Phi_l(r) = -(1/(2l+1)) [ r^-(l+1) Int_0^r s^(l+2) src + r^l Int_r^inf s^(1-l) src ]."""
    def cumtrapz(y):
        c = np.concatenate([[0.0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(r))])
        return c
    a = cumtrapz(r ** (l + 2) * src)
    b_all = cumtrapz(r ** (1 - l) * src); b = b_all[-1] - b_all
    return -(a * r ** -(l + 1) + b * r ** l) / (2 * l + 1), a, b


def solve(f, ell_pc, n, method, twin=False):
    a0 = A0[f]; rM = math.sqrt(GM / a0)
    yE = y_of_x(GE_OBS / a0)
    ell = ell_pc * PC / rM
    rmax = max(200 * ell, 1e4)
    r = np.logspace(-5.5, math.log10(rmax), 9000)
    # smoothed point field: m(r) = kernel mass inside r
    x = r / ell
    if n == 1:
        m = -np.expm1(-x) - x * np.exp(-x)
    else:
        m = -np.expm1(-x) - np.exp(-x) * (x + x * x / 2)
    h = -m / r ** 2                   # radial component of S g_N,sun
    k = -(1 - m) / r ** 2             # radial component of (1 - S) g_N,sun ((1-m) computed stably below)
    one_m = np.where(x < 1e-3, 1.0 - (x * x / 2 if n == 1 else x ** 3 / 6), 1 - m)
    k = -one_m / r ** 2
    C = XL[None, :]
    A2 = k[:, None] ** 2 + h[:, None] ** 2 + yE ** 2 + 2 * yE * h[:, None] * C
    W = nu_m1(np.sqrt(A2))            # nu~ - 1 on (r, cos theta)
    if twin:
        W = W + 0.01 * nu_m1(np.sqrt(k ** 2 + yE ** 2))[:, None] * P(2, XL)[None, :]
    sm = smooth_fd if method == "M1" else smooth_green
    lnr = np.log(r)

    def d_dr(fr):
        return np.gradient(fr, lnr) / r

    res = {}
    for l in (0, 1, 2):
        wl = project(W, l)
        # term (1 - S) div[(nu~-1) k r^]  and  S div[(nu~-1) h r^]: radial vector x P_l -> P_l only
        t_r = d_dr(r ** 2 * k * wl) / r ** 2
        t_h = d_dr(r ** 2 * h * wl) / r ** 2
        res[l] = dict(t_r=t_r, t_h=t_h)
    # term S[ yE d/dz (nu~-1) ]: d/dz (w P_l) = w' cos P_l + (w / r) sin^2 P_l'  -> project onto l = 0, 1, 2
    DZ = np.zeros_like(W)
    for l in range(0, 12):
        wl = project(W, l)
        DZ += d_dr(wl)[:, None] * C * P(l, XL)[None, :] + (wl / r)[:, None] * (1 - C ** 2) * Pd(l, XL)[None, :]
    out = {}
    for l in (0, 1, 2):
        tz = yE * project(DZ, l)
        src_r = res[l]["t_r"]
        src = src_r - sm(r, src_r, l, ell, n) + sm(r, res[l]["t_h"] + tz, l, ell, n)
        Phi, a, b = poisson_l(r, src, l)
        out[l] = dict(src=src, Phi=Phi, a=a, b=b)
    # SI read-outs
    def at(rr):
        return np.interp(math.log(rr / rM), lnr, np.arange(r.size))
    iS, iM = at(R_SAT), at(R_MARS)
    rs, rm = R_SAT / rM, R_MARS / rM
    # l = 0: anomalous radial acceleration -dPhi/dr = -(1/r^2) Int_0^r s^2 src
    g0 = lambda rr: -np.interp(rr, r, out[0]["a"]) / rr ** 2 * a0
    # l = 2: Phi_2 near the Sun = C2 r^2 P2  ->  Q2 = 3 C2 (units a0 / r_M)
    C2_sat = np.interp(rs, r, out[2]["Phi"]) / rs ** 2
    C2_mars = np.interp(rm, r, out[2]["Phi"]) / rm ** 2
    Q2 = 3 * C2_sat * a0 / rM
    Q2m = 3 * C2_mars * a0 / rM
    # l = 1: Phi_1 = f(r) cos; uniform part f'(0) r is free fall; non-uniform part at Saturn
    f1 = out[1]["Phi"]; slope0 = np.interp(1e-4 * rm, r, f1) / (1e-4 * rm)
    g1_nonuni = abs(np.interp(rs, r, np.gradient(f1, r)) - slope0) * a0
    return dict(footing=f, ell_pc=ell_pc, n=n, method=method, ell_rM=ell, yE=yE, rM_AU=rM / AU,
                Q2=Q2, Q2_at_mars=Q2m, g0_mars=g0(rm), g0_sat=g0(rs), g1_nonuniform_sat=g1_nonuni,
                uniform_l1_field=slope0 * a0)


def main():
    rows = []
    print("ARA3 family A -- G1 (Q2) and G3 (S2 tail) for A-iii-Q; the DR4 fit carried no registered label.")
    cases = [("canonical", e, n) for n in (1, 2) for e in (0.3, 1.0, 3.0, 10.0, 30.0)] + \
            [("alt", e, n) for n in (1, 2) for e in (0.3, 1.0, 3.0, 10.0, 30.0)]
    if TWIN:
        cases = [("canonical", 10.0, 2)]
    for f, e, n in cases:
        r1 = solve(f, e, n, "M1", twin=TWIN)
        r2 = solve(f, e, n, "M2", twin=TWIN)
        rows.append(dict(M1=r1, M2=r2))
        def fmt(rr):
            return (f"Q2 {rr['Q2']:+.3e} (at Mars {rr['Q2_at_mars']:+.3e}) /Park {abs(rr['Q2'])/PARK:.2e}; "
                    f"g0 Mars {rr['g0_mars']:+.2e} /bnd {abs(rr['g0_mars'])/B_MARS:.2e}; "
                    f"Saturn {rr['g0_sat']:+.2e} /bnd {abs(rr['g0_sat'])/B_SAT:.2e}; l1 non-uniform Sat {rr['g1_nonuniform_sat']:.1e}")
        print(f"  {f:9s} ell {e:5.1f} pc n={n}  M1: {fmt(r1)}")
        if r2:
            print(f"  {'':9s} {'':12s} n={n}  M2: {fmt(r2)}")
    checks = {}
    if not TWIN:
        # K3 control: ell << r_M puts the Sun's field at r ~ r_M into the environment term -> plain QUMOND, whose
        # Q2 for this kernel ARA2 computed independently: AQUAL 3.189e-26 / (AQUAL/QUMOND 1.294) = 2.464e-26
        ctl = solve("canonical", 3e-5, 2, "M1")
        ref = 3.189e-26 / 1.294
        checks["K3_small_ell_recovers_QUMOND"] = abs(abs(ctl["Q2"]) / ref - 1) < 0.03
        print(f"  [{'PASS' if checks['K3_small_ell_recovers_QUMOND'] else 'FAIL'}] K3 ell = 3e-5 pc (6 AU): |Q2| = "
              f"{abs(ctl['Q2']):.4e} vs ARA2's QUMOND {ref:.4e} (within 3 %)")
        for e in (1e-3, 3e-3, 0.01, 0.03, 0.1):
            c2 = solve("canonical", e, 2, "M1")
            print(f"      ell scan canonical n=2 {e:7.3f} pc: Q2 {c2['Q2']:+.3e} (/Park {abs(c2['Q2'])/PARK:.2e}), "
                  f"g0 Saturn {c2['g0_sat']:+.2e} (/bnd {abs(c2['g0_sat'])/B_SAT:.2e}), Mars {c2['g0_mars']:+.2e}")
            rows.append(dict(M1=c2, M2=None, scan=True))
        # K4: the two smoothing routes agree within 5 % on Q2 and on the Saturn tail wherever ell >= 0.3 pc
        agree = all(abs(rw["M1"]["Q2"] / rw["M2"]["Q2"] - 1) < 0.05 and abs(rw["M1"]["g0_sat"] / rw["M2"]["g0_sat"] - 1) < 0.05
                    for rw in rows if rw.get("M2"))
        checks["K4_M1_M2_agree"] = agree
        print(f"  [{'PASS' if agree else 'FAIL'}] K4 finite-difference and Green's-function smoothing agree within 5 %")
        g1 = all(abs(rw["M1"]["Q2"]) <= PARK and abs(rw["M1"]["g0_mars"]) < B_MARS and abs(rw["M1"]["g0_sat"]) < B_SAT
                 for rw in rows if not rw.get("scan") and rw["M1"]["ell_pc"] >= 0.3)
        print(f"  G1 / G3(S2) for A-iii-Q at every ell >= 0.3 pc, both kernels, both footings: {'PASSES' if g1 else 'FAILS'}")
        checks["G1_G3_pass_ell_ge_0.3pc"] = g1
    out = dict(criteria="66d7bdf9e0", rows=rows, checks=checks, bounds=dict(park=PARK, hees=HEES, mars=B_MARS, saturn=B_SAT))
    # verdict cells at the registered scan
    json.dump(out, open(os.path.join(HERE, "ara3a_q2_TWIN_T1.json" if TWIN else "ara3a_q2.json"), "w"), indent=1,
              default=float)
    if TWIN:
        q = abs(rows[0]["M1"]["Q2"])
        print(f"TWIN T1: planted 1 % P2 term gives |Q2| = {q:.3e} -> {'BITES (above bound)' if q > PARK else 'DOES NOT BITE'}")
    print(f"runtime {time.time() - T0:.0f} s")


if __name__ == "__main__":
    main()
