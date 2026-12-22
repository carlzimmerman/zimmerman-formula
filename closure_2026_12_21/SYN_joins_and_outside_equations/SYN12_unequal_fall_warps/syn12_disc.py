"""SYN12 step 2: the disc's own stiffness and the push on each ring, both from the law. python3 -B syn12_disc.py <foot> -> disc_<foot>.npz, .out
Units inside: length R_d, acceleration a0; q = G M_b/(a0 R_d^2). Legendre series on a logarithmic radial grid."""
from syn12_lib import *
from scipy.special import eval_legendre
from scipy.interpolate import CubicSpline
import time, warnings
warnings.filterwarnings('ignore', message='.*matmul.*')   # false alarms of the Accelerate library; every result is checked for finiteness below
NR, NT, LM, HZ = 420, 160, 110, 0.2; lr = np.linspace(math.log(0.02), math.log(3e5), NR); r = np.exp(lr); dl = lr[1] - lr[0]
mu, wm = np.polynomial.legendre.leggauss(NT); st = np.sqrt(1 - mu ** 2); L = np.arange(LM + 1); PL = np.array([eval_legendre(l, mu) for l in L])
dP = np.zeros_like(PL)
for l in L[1:]: dP[l] = -st * l * (mu * PL[l] - PL[l - 1]) / (mu ** 2 - 1)      # dP_l/dtheta
R = r[:, None] * st; Z = r[:, None] * mu; dV = 2 * np.pi * r[:, None] ** 3 * dl * wm
NOD = np.array([0, .5, 1, 1.5, 2, 2.5, 3, 3.5, 4, 5, 6.5, 8.5]); NB = len(NOD)
def basis(x):
    x = np.minimum(x, NOD[-1]); return np.array([CubicSpline(NOD, np.eye(NB)[j], bc_type=((1, 0.0), (1, 0.0)))(x) for j in range(NB)])
BR = basis(R)
def inout(a, b):
    """A = r^-(l+1) int_0^r s^(l+1) a ds, B = r^l int_r^inf s^-l b ds, for a, b [l, r]"""
    A = np.zeros_like(a); B = np.zeros_like(b); u, v = np.exp(-(L + 1) * dl), np.exp(-L * dl); fa, fb = a * r, b * r; A[:, 0] = fa[:, 0] / (L + 2)
    for i in range(1, NR): A[:, i] = u * (A[:, i - 1] + 0.5 * dl * fa[:, i - 1]) + 0.5 * dl * fa[:, i]
    for i in range(NR - 2, -1, -1): B[:, i] = v * (B[:, i + 1] + 0.5 * dl * fb[:, i + 1]) + 0.5 * dl * fb[:, i]
    return A, B
proj = lambda f, K: (2 * L[:, None] + 1) / 2 * ((f * wm) @ K.T).T       # [l, r]
def fields(z, q, e, law=True):
    """density with rings shifted by z(R); returns rho, Newton a_z, extra a_z (units a0) with uniform outside baryon field e along z"""
    rho = np.exp(-np.minimum(R, 60)) / (2 * np.pi) / (2 * HZ) / np.cosh(np.clip((Z - z) / HZ, -300, 300)) ** 2; rho /= (rho * dV).sum()
    A, B = inout(proj(rho, PL) * r, proj(rho, PL) * r); k = -4 * np.pi * q / (2 * L[:, None] + 1); p = k * (A + B); dpr = k * (-(L[:, None] + 1) * A + L[:, None] * B) / r
    gr = -(PL.T @ dpr).T; gt = -(dP.T @ p).T / r[:, None]; azN = gr * mu - gt * st
    if not law: return rho, azN, 0 * azN
    Gr, Gt = gr + e * mu, gt - e * st; w = W(np.sqrt(Gr ** 2 + Gt ** 2) + 1e-14); winf = W(abs(e)) if e else 0.0
    Fr, Ft = -(w * Gr - winf * e * mu), -(w * Gt + winf * e * st)            # w grad(phi) = -w g
    Fl = proj(Fr, PL); T = -proj(Ft, dP); A, B = inout(T - L[:, None] * Fl, T + (L[:, None] + 1) * Fl); k = -1 / (2 * L[:, None] + 1)
    et = k * (A + B); der = k * (-(L[:, None] + 1) * A + L[:, None] * B) / r + Fl
    hr = -(PL.T @ der).T; ht = -(dP.T @ et).T / r[:, None]; return rho, azN, hr * mu - ht * st + winf * e
def pushes(z, q, e, law=True):
    rho, aN, aL = fields(z, q, e, law); return np.array([[(rho * b * a * dV).sum() for b in BR] for a in (aN, aL)])
def system(q, e, eps=0.02):
    S = np.zeros((2, NB, NB))
    for j in range(NB): S[:, :, j] = -(pushes(eps * BR[j], q, 0.0) - pushes(-eps * BR[j], q, 0.0)) / (2 * eps)
    E = (pushes(0 * R, q, e)[1] - pushes(0 * R, q, -e)[1]) / 2; return S[0], S[1], E
def Re_kpc(M, s=1.0): return s * 1.35 * 0.1 * M ** 0.14 * (1 + M / 3.98e10) ** 0.25
if __name__ == "__main__":
    foot = sys.argv[1]; t0 = time.time(); a0 = A0[foot]; O = open(os.path.join(HERE, f"disc_{foot}.out"), "w"); BAD = 0
    def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
    P(f"SYN12 disc response, {foot}; information only; footings never pooled"); LMS = np.array([9.2, 9.7, 10.2, 10.6, 11.0]); SC = (0.75, 1.0, 1.33); out = {}; eN = 8.4e-15 / a0
    for s in SC:
        for lm in LMS:
            Ms = 10 ** lm; Mb = float(baryons(Ms)); Rd = Re_kpc(Ms, s) / 1.678; q = GM * Mb / (Rd * 1e-3) ** 2 / a0; SN, SL, E = system(q, eN); m = np.array([(fields(0 * R, q, 0.0, False)[0] * b * dV).sum() for b in BR])
            sym = max(np.abs(X - X.T).max() / np.abs(X).max() for X in (SN, SL)); rig = max(np.abs(X.sum(1)).max() / np.abs(X).max() for X in (SN, SL)); tot = E.sum() / (W(eN) * eN)
            u = np.array([1.0 * (x / 3) ** 2 for x in NOD]); u -= (m * u).sum() / m.sum(); st_f = (u @ (SN + SL) @ u) / (u @ SN @ u); prof = E / np.maximum(m, 1e-30) / E.sum()
            ok = np.isfinite(SL).all() and sym < 0.05 and rig < 0.03 and abs(tot - 1) < 0.03 and abs(m.sum() - 1) < 1e-3; BAD += not ok
            P(f"{'PASS' if ok else 'FAIL'} R_e x {s:4.2f}, lg M* {lm:4.1f}, M_b {Mb:.2e}, R_e {Rd*1.678:.2f} kpc, q {q:.2f}: asymmetry {sym:.1e}, rigid shift {rig:.1e}, mean push over (nu-1)g_e {tot:.4f}; stiffness against Newton x {st_f:.2f}; push at 0, 1, 2, 3, 5 R_d over the mean " + " ".join(f"{prof[i]:.2f}" for i in (0, 2, 4, 6, 9)))
            out[f"{s}_{lm}"] = np.concatenate([[Mb, Rd, q], m, E / E.sum(), SN.ravel(), SL.ravel()])
    np.savez(os.path.join(HERE, f"disc_{foot}.npz"), LMS=LMS, SC=np.array(SC), **out); P("ALL PASS" if not BAD else "SOME FAIL"); print(f"[{time.time()-t0:.0f} s]"); sys.exit(1 if BAD else 0)
