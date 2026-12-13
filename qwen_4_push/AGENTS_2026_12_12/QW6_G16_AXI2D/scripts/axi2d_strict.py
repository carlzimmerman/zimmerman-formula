#!/usr/bin/env python3
"""QW6_G16_AXI2D strict-EL 2D admissibility attempt (M2, gate G5b).

Polar (s,theta) solver for the exact 2D lift of the record's F[C,Q] EL that reduces to (N4) under spherical
symmetry:  C_ss - (2/s) C_s + (1/s^2) C_tt + mu^2 s^2 W'(p) = 0,  p = (Q-C)/(s^2/r_M^2),  W'(p)=p/(1-|p|).
Domain s in [3,250] kpc (the inner 3 kpc is where the 1D spherical MW source already requires |p| >= 1),
theta in [0, pi/2], Dirichlet C = C_1D(3 kpc) at the inner face and C = 0 at the outer face, Neumann at both
symmetry axes.  Source Q = (s/r_M)^2 |g_b,N|/a0 from the record's Newtonian McMillan field (read-only PSR1 grid).
A |p| >= 1 node means the frozen |p|<1 admissibility fails.  This is a scanned family, not a general no-go.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import math
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu


class Polar:
    def __init__(self, Ns=180, Nt=61, smin=3.0, smax=250.0, a=3.0):
        self.Ns, self.Nt, self.smin, self.smax = Ns, Nt, smin, smax
        u = np.arange(Ns) / (Ns - 1)
        self.s = smin + (smax - smin) * (np.exp(a * u) - 1) / (np.exp(a) - 1)
        self.t = np.linspace(0, math.pi / 2, Nt)
        self.hs = np.diff(self.s); self.dt = self.t[1] - self.t[0]
        self.S, self.T = np.meshgrid(self.s, self.t, indexing="ij")
        self.R = self.S * np.cos(self.T); self.Z = self.S * np.sin(self.T)
        self.n = Ns * Nt

    def idx(self, i, k): return i * self.Nt + k

    def kin(self):
        Ns, Nt = self.Ns, self.Nt
        rows, cols, vals = [], [], []
        for i in range(Ns):
            for k in range(Nt):
                p = self.idx(i, k)
                if i == 0 or i == Ns - 1:
                    rows.append(p); cols.append(p); vals.append(1.0); continue
                hp, hm = self.hs[i], self.hs[i - 1]
                c_ip = 2.0 / (hp * (hp + hm)); c_im = 2.0 / (hm * (hp + hm)); c_i = -(c_ip + c_im)
                cm = -2.0 / self.s[i]; dp = cm / (hp + hm); dm = -cm / (hp + hm)
                dt2 = 1.0 / (self.dt ** 2); cap = dt2 / (self.s[i] ** 2)
                rows.append(p); cols.append(p); vals.append(c_i + dp + dm - 2 * cap)
                rows.append(p); cols.append(self.idx(i + 1, k)); vals.append(c_ip + dp)
                rows.append(p); cols.append(self.idx(i - 1, k)); vals.append(c_im + dm)
                if k == 0:
                    rows.append(p); cols.append(self.idx(i, 1)); vals.append(2 * cap)
                elif k == Nt - 1:
                    rows.append(p); cols.append(self.idx(i, Nt - 2)); vals.append(2 * cap)
                else:
                    rows.append(p); cols.append(self.idx(i, k + 1)); vals.append(cap)
                    rows.append(p); cols.append(self.idx(i, k - 1)); vals.append(cap)
        return sparse.csc_matrix((vals, (rows, cols)), shape=(self.n, self.n))


def run_strict_2d(C, gr, rho, solN, rM, eta, verbose=False):
    """Returns the M2 attempt's status. The source and the 1D inner face are built from the same read-only grid."""
    from scipy.interpolate import RegularGridInterpolator
    FR = RegularGridInterpolator((gr.Rc, gr.zc), solN["dPdR"])
    FZ = RegularGridInterpolator((gr.Rc, gr.zc), solN["dPdz"])
    g = Polar()
    pts = np.column_stack([np.maximum(g.R, gr.Rc[0]).ravel(), np.maximum(g.Z, gr.zc[0]).ravel()])
    gR = FR(pts).reshape(g.Ns, g.Nt); gz = FZ(pts).reshape(g.Ns, g.Nt)
    gmag = np.hypot(gR, gz)
    x2 = (g.S / rM) ** 2
    Q = x2 * gmag / C.A0["canonical"]
    A = g.kin()
    # 1D strict inner face: from the run's solve? recompute a short spherical solve on x in [0.2, 25]
    mus = np.linspace(-1, 1, 401)
    def shell(rr):
        z = rr * mus; R = np.sqrt(np.maximum(rr ** 2 - z ** 2, 0))
        return 2 * math.pi * rr ** 2 * np.trapz(C.PF.rho_stars_mcm(R, z) + C.PF.rho_gas(R, z), mus)
    rg = np.geomspace(1e-3, 600, 400); sh = np.array([shell(r) for r in rg])
    Mbs = np.concatenate([[0], np.cumsum(0.5 * (sh[1:] + sh[:-1]) * np.diff(rg))])
    from scipy.integrate import solve_bvp
    x = np.linspace(0.2, 25, 6000); y = np.zeros((2, x.size)); y[0] = 0.25
    def ode(x, y):
        Cc, Cp = y; q = np.interp(x * rM, rg, Mbs) / C.M_MODEL; pp = (q - Cc) / x ** 2
        return np.vstack([Cp, 2 * Cp / x - eta ** 2 * (q - Cc) / np.maximum(1 - np.abs(pp), 1e-2)])
    sol = solve_bvp(ode, lambda ya, yb: np.array([ya[0], yb[0]]), x, y, tol=1e-6, max_nodes=200000)
    cin = float(sol.sol(3.0 / rM)[0])
    C0 = np.full((g.Ns, g.Nt), cin)
    for i in range(g.Ns):
        C0[i, :] = float(np.interp(g.s[i] / rM, x, sol.sol(x)[0]))
    Cc = C0.copy(); cap = 1e-2; maxabs = float("nan"); converged = False; rs = []
    for it in range(8):
        p = (Q - Cc) / x2; ab = np.abs(p); maxabs = float(ab.max())
        den = np.maximum(1 - ab, cap)
        b = C.MU ** 2 * g.S ** 2 * (p / den); b[0, :] = 0; b[-1, :] = 0
        Rr = (A @ Cc.ravel()).reshape(g.Ns, g.Nt) + b
        rn = float(np.max(np.abs(Rr))); rs.append(rn)
        jd = -C.MU ** 2 * rM ** 2 / den ** 2; jd[0, :] = 0; jd[-1, :] = 0
        J = (A + sparse.diags(jd.ravel())).tocsc()
        delta = splu(J).solve(-Rr.ravel()).reshape(g.Ns, g.Nt)
        alpha = 1.0
        for _ in range(35):
            Cn = Cc + alpha * delta
            pn = (Q - Cn) / x2
            bn = C.MU ** 2 * g.S ** 2 * (pn / np.maximum(1 - np.abs(pn), cap)); bn[0, :] = 0; bn[-1, :] = 0
            Rn = (A @ Cn.ravel()).reshape(g.Ns, g.Nt) + bn
            if np.max(np.abs(Rn)) < rn * (1 - 1e-4): break
            alpha *= 0.5
        Cc = Cn
        if verbose: print(f"  strict 2D it {it}: |R| {rn:.2e} |p|max {maxabs:.4f} alpha {alpha:.1e}")
        if rn < 1e-8:
            converged = True; break
    p = (Q - Cc) / x2
    return dict(two_d_status=("solved" if converged else "not converged in 8 Newton steps (scanned family)"),
                two_d_max_abs_p=float(maxabs), two_d_final_abs_p=float(np.abs(p).max()),
                two_d_converged=bool(converged), two_d_nodes=int(g.n), two_d_residuals=rs,
                two_d_inner_face_kpc=3.0, two_d_inner_C=cin)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
