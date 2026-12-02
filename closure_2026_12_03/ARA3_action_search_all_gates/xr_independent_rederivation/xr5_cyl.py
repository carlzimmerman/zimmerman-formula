"""Cylindrical (R, z) finite-volume solver for one-field AQUAL with a uniform external field,
written from scratch for the XR re-derivation (blind to the lane's code).

Problem (units GM = a0 = 1, lengths in r_M):
    div[ mu(|grad phi|) grad phi ] = 4 pi delta^3(x),   grad phi -> eta z_hat at infinity.
Split phi = -1/r + psi; G_N = grad(-1/r) = (R, z)/r^3 analytic. In every cell
    sum_faces [ mu(|G|) (G_N.n + d_n psi) - G_N.n ] A = 0,   G = G_N + grad_h psi,
i.e. the point mass is removed analytically (near the Sun mu = 1 to e^{-1/r}, so psi is smooth there).

Grid: R faces R_f = c sinh(xi), xi uniform on [0, asinh(Rout/c)]; z faces z_f = c sinh(zeta),
zeta uniform on [-asinh(Rout/c), +asinh(Rout/c)] (even count, z = 0 is a face; origin at a cell corner
on the axis). Cell-centred psi. Axis: zero flux. Outer box faces: Dirichlet with the linearised far field
    AQUAL:  psi_far = eta z + 1/r - 1/( mu_e sqrt(1+L) sqrt(R^2 + z^2/(1+L)) ),  L = dln mu/dln x at eta
    QUMOND: psi_far = eta z + 1/r - nu_e (1 + (L_N/2) sin^2 th)/r,  L_N = dln nu/dln y at eta_N
Tangential gradient on a face: average of the two adjacent cell-centred gradients (cell-centred
gradient = mean of the two face normal gradients); analytic on boundary faces.

Nonlinear scheme: Kacanov (frozen-coefficient Picard): solve sum[mu_k d_n psi_{k+1} + (mu_k - 1) G_N.n] A = 0,
a symmetric linear system (SuperLU), repeated to a fixed point; then the true nonlinear residual is
recomputed by an independent routine.

Quadrupole extraction (two independent ways):
  E1 Green quadrature over the box: lap psi = div W, W = (1 - mu) G, U = W - W_inf,
     Q_zz = (1/2) Sum_cells [6 U_z z/r^5 + (U.x)(3/r^5 - 15 z^2/r^7)] V_cell     (V_cell = Int R dR dz)
  E2 least-squares fit of psi on cells with r < r_fit to the regular harmonics r^l P_l, l = 0..6;
     Q_zz = d_z^2 (A2 r^2 P2) = 2 A2.
TWIN switch: twin_sign=True flips the sign of the source term inside the linear assembly (a planted bug).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from xr_kernel import mu_of_x, dlnmu_dlnx, nu_minus_1, nu_of_y, dlnnu_dlny, y_of_x


class Grid:
    def __init__(self, NR, Rout, c=0.25):
        self.NR, self.NZ, self.Rout, self.c = NR, 2 * NR, Rout, c
        xmax = np.arcsinh(Rout / c)
        xi = np.linspace(0, xmax, NR + 1)
        ze = np.linspace(-xmax, xmax, 2 * NR + 1)
        self.Rf = c * np.sinh(xi)
        self.zf = c * np.sinh(ze)
        self.Rf[-1] = Rout
        self.zf[0], self.zf[-1] = -Rout, Rout
        self.Rc = c * np.sinh(0.5 * (xi[1:] + xi[:-1]))
        self.zc = c * np.sinh(0.5 * (ze[1:] + ze[:-1]))
        self.dz = np.diff(self.zf)
        self.Az = 0.5 * (self.Rf[1:]**2 - self.Rf[:-1]**2)          # z-face area / (2 pi), per R cell
        self.AR = self.Rf[:, None] * self.dz[None, :]                 # R-face area / (2 pi), (NR+1, NZ)
        self.V = self.Az[:, None] * self.dz[None, :]                  # cell volume / (2 pi)
        self.dRc = np.diff(self.Rc)                                   # centre spacing (NR-1)
        self.dzc = np.diff(self.zc)
        self.dR_out = Rout - self.Rc[-1]
        self.dz_bot = self.zc[0] + Rout
        self.dz_top = Rout - self.zc[-1]
        RR, ZZ = np.meshgrid(self.Rc, self.zc, indexing="ij")
        self.RR, self.ZZ = RR, ZZ


def far_field(model, eta):
    """Returns psi_far(R, z) and its gradient function for the Dirichlet data."""
    if model == "aqual":
        mue = float(mu_of_x(np.array([eta]))[0])
        L = float(dlnmu_dlnx(np.array([eta]))[0])
        k = 1.0 / (mue * np.sqrt(1 + L))

        def f(R, z):
            r = np.sqrt(R * R + z * z)
            rp = np.sqrt(R * R + z * z / (1 + L))
            return eta * z + 1 / r - k / rp

        def g(R, z):
            r3 = (R * R + z * z)**1.5
            rp3 = (R * R + z * z / (1 + L))**1.5
            return -R / r3 + k * R / rp3, eta - z / r3 + k * z / (1 + L) / rp3
        return f, g, dict(mu_e=mue, L=L)
    if model == "qumond":
        etaN = float(y_of_x(np.array([eta]))[0])
        nue = float(nu_of_y(np.array([etaN]))[0])
        LN = float(dlnnu_dlny(np.array([etaN]))[0])

        def f(R, z):
            r = np.sqrt(R * R + z * z)
            s2 = R * R / (r * r)
            return eta * z + 1 / r - nue * (1 + 0.5 * LN * s2) / r

        def g(R, z):
            h = 1e-6 * np.maximum(1.0, np.sqrt(R * R + z * z))
            return (f(R + h, z) - f(R - h, z)) / (2 * h), (f(R, z + h) - f(R, z - h)) / (2 * h)
        return f, g, dict(eta_N=etaN, nu_e=nue, L_N=LN)
    if model == "newton":
        return (lambda R, z: eta * z), (lambda R, z: (0 * R, 0 * z + eta)), {}
    raise ValueError(model)


def GN(R, z):
    r3 = (R * R + z * z)**1.5
    return R / r3, z / r3


class Problem:
    def __init__(self, grid, eta, model="aqual", twin_sign=False):
        self.g, self.eta, self.model, self.twin = grid, eta, model, twin_sign
        self.f_far, self.g_far, self.far_info = far_field(model, eta)
        g = grid
        # Dirichlet data on boundary faces
        self.psi_out = self.f_far(np.full(g.NZ, g.Rout), g.zc)          # R = Rout faces
        self.psi_bot = self.f_far(g.Rc, np.full(g.NR, -g.Rout))
        self.psi_top = self.f_far(g.Rc, np.full(g.NR, g.Rout))
        self.tan_out = self.g_far(np.full(g.NZ, g.Rout), g.zc)[1]       # d_z psi on outer R face
        self.tan_bot = self.g_far(g.Rc, np.full(g.NR, -g.Rout))[0]      # d_R psi on bottom z face
        self.tan_top = self.g_far(g.Rc, np.full(g.NR, g.Rout))[0]
        # Newtonian point-mass field on faces
        self.GN_Rface = GN(g.Rf[:, None], g.zc[None, :])                # (NR+1, NZ) components
        self.GN_zface = GN(g.Rc[:, None], g.zf[None, :])                # (NR, NZ+1)
        self.GN_cell = GN(g.RR, g.ZZ)
        if model == "qumond":
            etaN = self.far_info["eta_N"]
            # QUMOND source: lap psi = div[(nu - 1)(G_N + eta_N z_hat)]; face normal components
            def S(R, z, comp):
                gr, gz = GN(R, z)
                gz = gz + etaN
                y = np.sqrt(gr * gr + gz * gz)
                f = nu_minus_1(np.maximum(y, 1e-300))
                return f * (gr if comp == 0 else gz)
            self.q_SR = S(g.Rf[:, None], g.zc[None, :], 0)
            self.q_Sz = S(g.Rc[:, None], g.zf[None, :], 1)

    # ---------- gradients ----------
    def face_normal_grads(self, psi):
        g = self.g
        gR = np.empty((g.NR + 1, g.NZ))
        gR[0] = 0.0
        gR[1:g.NR] = (psi[1:] - psi[:-1]) / g.dRc[:, None]
        gR[g.NR] = (self.psi_out - psi[-1]) / g.dR_out
        gz = np.empty((g.NR, g.NZ + 1))
        gz[:, 0] = (psi[:, 0] - self.psi_bot) / g.dz_bot
        gz[:, 1:g.NZ] = (psi[:, 1:] - psi[:, :-1]) / g.dzc[None, :]
        gz[:, g.NZ] = (self.psi_top - psi[:, -1]) / g.dz_top
        return gR, gz

    def cell_grads(self, gR, gz):
        return 0.5 * (gR[:-1] + gR[1:]), 0.5 * (gz[:, :-1] + gz[:, 1:])

    def face_fields(self, psi):
        """Total field G = G_N + grad psi on R faces and z faces (both components)."""
        g = self.g
        gR, gz = self.face_normal_grads(psi)
        cR, cz = self.cell_grads(gR, gz)
        tz_R = np.empty((g.NR + 1, g.NZ))
        tz_R[0] = cz[0]
        tz_R[1:g.NR] = 0.5 * (cz[:-1] + cz[1:])
        tz_R[g.NR] = self.tan_out
        tR_z = np.empty((g.NR, g.NZ + 1))
        tR_z[:, 0] = self.tan_bot
        tR_z[:, 1:g.NZ] = 0.5 * (cR[:, :-1] + cR[:, 1:])
        tR_z[:, g.NZ] = self.tan_top
        GRf = (self.GN_Rface[0] + gR, self.GN_Rface[1] + tz_R)
        Gzf = (self.GN_zface[0] + tR_z, self.GN_zface[1] + gz)
        return GRf, Gzf, (gR, gz), (cR, cz)

    # ---------- linear assembly: sum_faces [a d_n psi + S] A = 0 ----------
    def assemble_solve(self, aR, az, SR, Sz):
        g = self.g
        NR, NZ = g.NR, g.NZ
        sgn = -1.0 if self.twin else 1.0
        idx = np.arange(NR * NZ).reshape(NR, NZ)
        rows, cols, vals = [], [], []
        rhs = np.zeros((NR, NZ))
        diag = np.zeros((NR, NZ))
        # interior R faces i+1/2, i = 0..NR-2 (face index i+1)
        T = aR[1:NR] * g.AR[1:NR] / g.dRc[:, None]
        Fs = sgn * SR[1:NR] * g.AR[1:NR]
        a, b = idx[:-1], idx[1:]
        rows += [a.ravel(), b.ravel()]
        cols += [b.ravel(), a.ravel()]
        vals += [T.ravel(), T.ravel()]
        diag[:-1] -= T
        diag[1:] -= T
        rhs[:-1] -= Fs
        rhs[1:] += Fs
        # outer R face (Dirichlet)
        Tb = aR[NR] * g.AR[NR] / g.dR_out
        diag[-1] -= Tb
        rhs[-1] -= Tb * self.psi_out + sgn * SR[NR] * g.AR[NR]
        # interior z faces
        T = az[:, 1:NZ] * g.Az[:, None] / g.dzc[None, :]
        Fs = sgn * Sz[:, 1:NZ] * g.Az[:, None]
        a, b = idx[:, :-1], idx[:, 1:]
        rows += [a.ravel(), b.ravel()]
        cols += [b.ravel(), a.ravel()]
        vals += [T.ravel(), T.ravel()]
        diag[:, :-1] -= T
        diag[:, 1:] -= T
        rhs[:, :-1] -= Fs
        rhs[:, 1:] += Fs
        # bottom face (outward normal -z): flux out = -(a d_z psi + S_z) A
        Tb = az[:, 0] * g.Az / g.dz_bot
        diag[:, 0] -= Tb
        rhs[:, 0] -= Tb * self.psi_bot - sgn * Sz[:, 0] * g.Az
        # top face
        Tt = az[:, NZ] * g.Az / g.dz_top
        diag[:, -1] -= Tt
        rhs[:, -1] -= Tt * self.psi_top + sgn * Sz[:, NZ] * g.Az
        rows.append(idx.ravel()); cols.append(idx.ravel()); vals.append(diag.ravel())
        M = sp.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                          shape=(NR * NZ, NR * NZ))
        sol = spla.splu(M, permc_spec="COLAMD").solve(rhs.ravel())
        return sol.reshape(NR, NZ)

    # ---------- independent nonlinear residual ----------
    def residual(self, psi):
        """Cell residual sum_faces [mu(|G|) G.n - G_N.n] A (AQUAL) or [d_n psi - (nu-1)G_Ntot.n] A (QUMOND),
        written without the assembly routine; returned normalised by the cell's total |flux|."""
        g = self.g
        GRf, Gzf, (gR, gz), _ = self.face_fields(psi)
        if self.model == "aqual":
            muR = mu_of_x(np.hypot(*GRf))
            muz = mu_of_x(np.hypot(*Gzf))
            FR = (muR * GRf[0] - self.GN_Rface[0]) * g.AR
            Fz = (muz * Gzf[1] - self.GN_zface[1]) * g.Az[:, None]
            mag = np.abs(muR * GRf[0] * g.AR)
            magz = np.abs(muz * Gzf[1] * g.Az[:, None])
        elif self.model == "qumond":
            FR = (gR - self.q_SR) * g.AR
            Fz = (gz - self.q_Sz) * g.Az[:, None]
            mag, magz = np.abs(gR * g.AR), np.abs(gz * g.Az[:, None])
        else:
            FR, Fz = gR * g.AR, gz * g.Az[:, None]
            mag, magz = np.abs(FR), np.abs(Fz)
        res = (FR[1:] - FR[:-1]) + (Fz[:, 1:] - Fz[:, :-1])
        scale = mag[1:] + mag[:-1] + magz[:, 1:] + magz[:, :-1] + 1e-300
        return res, res / scale

    # ---------- solve ----------
    def solve(self, tol_rel=1e-12, maxit=300, verbose=False, psi0=None):
        """Picard to max|dpsi| < tol_rel * max|psi| (the iteration contracts by ~0.6 per step and
        reaches a round-off floor ~2e-13 max|psi| at NR = 240); also stops on a round-off plateau:
        after 40 iterations, if max|dpsi| < 1e-10 max|psi| and the last 10 steps did not improve on the
        best earlier step."""
        g = self.g
        if self.model == "qumond":
            psi = self.assemble_solve(np.ones((g.NR + 1, g.NZ)), np.ones((g.NR, g.NZ + 1)),
                                      -self.q_SR, -self.q_Sz)
            return psi, {"iterations": 1}
        if self.model == "newton":
            psi = self.assemble_solve(np.ones((g.NR + 1, g.NZ)), np.ones((g.NR, g.NZ + 1)),
                                      np.zeros((g.NR + 1, g.NZ)), np.zeros((g.NR, g.NZ + 1)))
            return psi, {"iterations": 1}
        psi = self.eta * g.ZZ.copy() if psi0 is None else psi0.copy()
        hist = []
        for it in range(maxit):
            GRf, Gzf, _, _ = self.face_fields(psi)
            muR = mu_of_x(np.hypot(*GRf))
            muz = mu_of_x(np.hypot(*Gzf))
            SR = (muR - 1) * self.GN_Rface[0]
            Sz = (muz - 1) * self.GN_zface[1]
            new = self.assemble_solve(muR, muz, SR, Sz)
            d = np.max(np.abs(new - psi))
            psi = new
            hist.append(d)
            if verbose and (it < 5 or it % 10 == 0):
                print(f"   Picard it {it:3d}: max|dpsi| = {d:.3e}", flush=True)
            scale = max(1.0, np.max(np.abs(psi)))
            if d < tol_rel * scale:
                break
            if it > 40 and d < 1e-10 * scale and min(hist[-10:]) >= min(hist[:-10]):
                break
        return psi, {"iterations": it + 1, "last_dpsi": hist[-1], "hist": hist}

    # ---------- extraction ----------
    def qzz_green(self, psi):
        g = self.g
        gR, gz = self.face_normal_grads(psi)
        cR, cz = self.cell_grads(gR, gz)
        GR = self.GN_cell[0] + cR
        Gz = self.GN_cell[1] + cz
        if self.model == "aqual":
            w = 1 - mu_of_x(np.hypot(GR, Gz))
            mue = self.far_info["mu_e"]
            UR, Uz = w * GR, w * Gz - (1 - mue) * self.eta
        elif self.model == "qumond":
            etaN = self.far_info["eta_N"]
            GzN = self.GN_cell[1] + etaN
            f = nu_minus_1(np.maximum(np.hypot(self.GN_cell[0], GzN), 1e-300))
            UR, Uz = f * self.GN_cell[0], f * GzN - (self.far_info["nu_e"] - 1) * etaN
        else:
            UR, Uz = 0 * GR, 0 * Gz
        R, z = g.RR, g.ZZ
        r2 = R * R + z * z
        r5 = r2 * r2 * np.sqrt(r2)
        K = 6 * Uz * z / r5 + (UR * R + Uz * z) * (3 / r5 - 15 * z * z / (r5 * r2))
        return 0.5 * np.sum(K * g.V)

    def qzz_fit(self, psi, r_fit, lmax=6):
        g = self.g
        r = np.sqrt(g.RR**2 + g.ZZ**2)
        m = r < r_fit
        rr, cc = r[m], g.ZZ[m] / r[m]
        cols = []
        for l in range(lmax + 1):
            Pl = np.polynomial.legendre.legval(cc, [0] * l + [1])
            cols.append(rr**l * Pl)
        A = np.stack(cols, axis=1)
        if m.sum() < 3 * (lmax + 1):
            return float("nan"), int(m.sum())
        coef, *_ = np.linalg.lstsq(A, psi[m], rcond=None)
        return 2 * coef[2], int(m.sum())
