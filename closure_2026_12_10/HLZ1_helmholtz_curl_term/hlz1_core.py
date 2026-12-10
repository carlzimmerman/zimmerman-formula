"""HLZ1 core: axisymmetric (R, z >= 0) cell-centred finite-volume solver for Newton, AQUAL (form B's action,
mu = x/(1+x)) and QUMOND (curl-free projection of nu g_N), on a stretched grid with Dirichlet outer box.
Spec: FROZEN_CRITERIA.md section 1. New code (not QX4's aqual.py, not PSR1's psr1_field.py).
Units: kpc, Msun, km/s; accelerations in (km/s)^2/kpc. Information only; adopts nothing."""
import math
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu

G = 4.30091e-6
KPC_M = 3.0856775814913673e19
ACC = 1e6 / KPC_M                                   # (km/s)^2/kpc -> m/s^2
A0_SI = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
A0 = {k: v / ACC for k, v in A0_SI.items()}


def nu(y):
    y = np.maximum(y, 1e-300)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def mu(x):
    return x / (1.0 + x)


def stretched_faces(d0, uniform_to, growth, fmax):
    f = [0.0]
    while f[-1] < uniform_to - 1e-12:
        f.append(f[-1] + d0)
    d = d0
    while f[-1] < fmax:
        d *= growth
        f.append(f[-1] + d)
    return np.array(f)


class Grid:
    def __init__(self, dR, R_u, dz0, fmax, growth=1.06, geom="cyl", bcR="dir", bcz="dir", bc0="sym", z_u=0.0, fmax_z=None):
        self.Rf = stretched_faces(dR, R_u, growth, fmax)
        self.zf = stretched_faces(dz0, max(z_u, dz0), growth, fmax if fmax_z is None else fmax_z)
        self.Rc = 0.5 * (self.Rf[1:] + self.Rf[:-1]); self.zc = 0.5 * (self.zf[1:] + self.zf[:-1])
        self.dR = np.diff(self.Rf); self.dz = np.diff(self.zf)
        self.nR, self.nz = len(self.Rc), len(self.zc)
        self.geom, self.bcR, self.bcz, self.bc0 = geom, bcR, bcz, bc0
        if geom == "cyl":
            self.ARf = 2 * math.pi * self.Rf[:, None] * self.dz[None, :]          # (nR+1, nz) R-face areas
            self.Azf = (math.pi * (self.Rf[1:] ** 2 - self.Rf[:-1] ** 2))[:, None] * np.ones(self.nz + 1)[None, :]
            self.V = (math.pi * (self.Rf[1:] ** 2 - self.Rf[:-1] ** 2))[:, None] * self.dz[None, :]
        else:                                                                     # Cartesian slab/columns, unit depth
            self.ARf = np.ones(self.nR + 1)[:, None] * self.dz[None, :]
            self.Azf = self.dR[:, None] * np.ones(self.nz + 1)[None, :]
            self.V = self.dR[:, None] * self.dz[None, :]
        self.N = self.nR * self.nz
        self.idx = np.arange(self.N).reshape(self.nR, self.nz)

    def cell_mass(self, rho, ng=3):
        """Cell integral of rho (half space z >= 0) with ng x ng Gauss points."""
        x, w = np.polynomial.legendre.leggauss(ng)
        M = np.zeros((self.nR, self.nz))
        for a, wa in zip(x, w):
            R = self.Rc[:, None] + 0.5 * a * self.dR[:, None]
            for b, wb in zip(x, w):
                z = self.zc[None, :] + 0.5 * b * self.dz[None, :]
                RR, ZZ = np.broadcast_arrays(R, z)
                jac = (2 * math.pi * RR) if self.geom == "cyl" else 1.0
                M += 0.25 * wa * wb * rho(RR, ZZ) * jac * self.dR[:, None] * self.dz[None, :]
        return M

    # ---------------------------------------------------------------- gradients
    def cell_grad(self, phi):
        gR = np.empty_like(phi); gz = np.empty_like(phi)
        Rc, zc = self.Rc, self.zc
        gR[1:-1] = (phi[2:] - phi[:-2]) / (Rc[2:] - Rc[:-2])[:, None]
        gR[0] = (phi[1] - phi[0]) / (Rc[1] + Rc[0])                              # mirror about the axis
        gR[-1] = (phi[-1] - phi[-2]) / (Rc[-1] - Rc[-2])
        gz[:, 1:-1] = (phi[:, 2:] - phi[:, :-2]) / (zc[2:] - zc[:-2])[None, :]
        if self.bc0 == "sym":
            gz[:, 0] = (phi[:, 1] - phi[:, 0]) / (zc[1] + zc[0])
        else:
            gz[:, 0] = (phi[:, 1] - phi[:, 0]) / (zc[1] - zc[0])
        gz[:, -1] = (phi[:, -1] - phi[:, -2]) / (zc[-1] - zc[-2])
        return gR, gz

    def face_fields(self, phi, phib, transverse=True):
        """Normal gradients and |grad| on all faces. Returns dict with interior R faces (nR-1, nz), outer R faces (nz),
        interior z faces (nR, nz-1), outer z faces (nR,), z=0 faces (nR,) (Dirichlet mutation only)."""
        gR, gz = self.cell_grad(phi)
        Rc, zc, Rf, zf = self.Rc, self.zc, self.Rf, self.zf
        t = 1.0 if transverse else 0.0
        out = {}
        # interior R faces
        dRc = (Rc[1:] - Rc[:-1])[:, None]
        nrm = (phi[1:] - phi[:-1]) / dRc
        wl = ((Rf[1:-1] - Rc[:-1]) / (Rc[1:] - Rc[:-1]))[:, None]
        tr = t * ((1 - wl) * gz[:-1] + wl * gz[1:])
        out["Ri"] = (nrm, np.hypot(nrm, tr), dRc)
        # outer R faces
        dout = (Rf[-1] - Rc[-1])
        if self.bcR == "dir":
            nrm = (phib["R"] - phi[-1]) / dout
        else:
            nrm = np.zeros(self.nz)
        out["Ro"] = (nrm, np.hypot(nrm, t * gz[-1]), dout)
        # interior z faces
        dzc = (zc[1:] - zc[:-1])[None, :]
        nrm = (phi[:, 1:] - phi[:, :-1]) / dzc
        wl = ((zf[1:-1] - zc[:-1]) / (zc[1:] - zc[:-1]))[None, :]
        tr = t * ((1 - wl) * gR[:, :-1] + wl * gR[:, 1:])
        out["zi"] = (nrm, np.hypot(nrm, tr), dzc)
        dout = (zf[-1] - zc[-1])
        if self.bcz == "dir":
            nrm = (phib["z"] - phi[:, -1]) / dout
        else:
            nrm = np.zeros(self.nR)
        out["zo"] = (nrm, np.hypot(nrm, t * gR[:, -1]), dout)
        if self.bc0 == "dir0":
            nrm = (phi[:, 0] - 0.0) / zc[0]
            out["z0"] = (nrm, np.hypot(nrm, t * gR[:, 0]), zc[0])
        return out

    # ---------------------------------------------------------------- assembly: sum_faces T (phi_nb - phi_c) = rhs
    def assemble(self, cR, cRo, cz, czo, cz0=None):
        """c* are coefficient multipliers (mu or 1) on faces. Returns (A, bdir_unit-weights) where the Dirichlet
        contribution is sum T_dir * phi_bc (returned as arrays of T on outer faces)."""
        nR, nz, I = self.nR, self.nz, self.idx
        rows, cols, vals = [], [], []
        diag = np.zeros((nR, nz))
        # interior R faces
        T = self.ARf[1:-1] * cR / (self.Rc[1:] - self.Rc[:-1])[:, None]
        a, b = I[:-1].ravel(), I[1:].ravel(); Tv = T.ravel()
        rows += [a, b]; cols += [b, a]; vals += [Tv, Tv]
        diag[:-1] -= T; diag[1:] -= T
        # interior z faces
        T = self.Azf[:, 1:-1] * cz / (self.zc[1:] - self.zc[:-1])[None, :]
        a, b = I[:, :-1].ravel(), I[:, 1:].ravel(); Tv = T.ravel()
        rows += [a, b]; cols += [b, a]; vals += [Tv, Tv]
        diag[:, :-1] -= T; diag[:, 1:] -= T
        TRo = np.zeros(nz); Tzo = np.zeros(nR); Tz0 = np.zeros(nR)
        if self.bcR == "dir":
            TRo = self.ARf[-1] * cRo / (self.Rf[-1] - self.Rc[-1]); diag[-1] -= TRo
        if self.bcz == "dir":
            Tzo = self.Azf[:, -1] * czo / (self.zf[-1] - self.zc[-1]); diag[:, -1] -= Tzo
        if self.bc0 == "dir0":
            Tz0 = self.Azf[:, 0] * cz0 / self.zc[0]; diag[:, 0] -= Tz0
        rows.append(I.ravel()); cols.append(I.ravel()); vals.append(diag.ravel())
        A = sparse.csc_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.N, self.N))
        return A, TRo, Tzo, Tz0

    def bvals(self, phi_bc):
        return {"R": phi_bc(np.full(self.nz, self.Rf[-1]), self.zc), "z": phi_bc(self.Rc, np.full(self.nR, self.zf[-1]))}

    def rhs_dir(self, TRo, Tzo, phib):
        b = np.zeros((self.nR, self.nz))
        b[-1] += TRo * phib["R"]; b[:, -1] += Tzo * phib["z"]
        return b


# -------------------------------------------------------------------- boundary potentials
def phi_newton_point(M):
    return lambda R, z: -G * M / np.sqrt(R * R + z * z)


def phi_law_point(M, a0):
    """Radial integral of the algebraic law for a point mass M (constant chosen at r = 1 kpc)."""
    lr = np.linspace(math.log(1e-4), math.log(1e8), 40001); r = np.exp(lr)
    gN = G * M / r ** 2; g = nu(gN / a0) * gN
    f = g * r                                          # dphi/dlnr
    ph = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(lr))])
    ph -= np.interp(0.0, lr, ph)
    return lambda R, z: np.interp(0.5 * np.log(R * R + z * z), lr, ph)


# -------------------------------------------------------------------- solves
def solve_newton(g, Mc, phi_bc):
    phib = g.bvals(phi_bc)
    one_R = np.ones((g.nR - 1, g.nz)); one_z = np.ones((g.nR, g.nz - 1))
    A, TRo, Tzo, Tz0 = g.assemble(one_R, np.ones(g.nz), one_z, np.ones(g.nR), np.ones(g.nR))
    rhs = 4 * math.pi * G * Mc - g.rhs_dir(TRo, Tzo, phib)
    lu = splu(A)
    return lu.solve(rhs.ravel()).reshape(g.nR, g.nz), (A, lu, TRo, Tzo, phib)


def solve_qumond(g, Mc, phi_bc_N, phi_bc_Q, a0, mut=None):
    phiN, (A1, lu, TRo1, Tzo1, phibN) = solve_newton(g, Mc, phi_bc_N)
    ff = g.face_fields(phiN, phibN, transverse=not (mut and mut.get("no_transverse")))
    cR = nu(ff["Ri"][1] / a0); cRo = nu(ff["Ro"][1] / a0); cz = nu(ff["zi"][1] / a0); czo = nu(ff["zo"][1] / a0)
    cz0 = nu(ff["z0"][1] / a0) if "z0" in ff else np.ones(g.nR)
    An, TRo, Tzo, _ = g.assemble(cR, cRo, cz, czo, cz0)
    S = (An @ phiN.ravel()).reshape(g.nR, g.nz) + g.rhs_dir(TRo, Tzo, phibN)    # div(nu grad phi_N) cell sums
    phibQ = g.bvals(phi_bc_Q)
    rhs = S - g.rhs_dir(TRo1, Tzo1, phibQ)
    phiQ = lu.solve(rhs.ravel()).reshape(g.nR, g.nz)
    return phiN, phiQ


def solve_aqual(g, Mc, phi_bc, a0, phi0, tol=1e-8, maxit=300, relax=0.7, mut=None, region=None, stop=None):
    mut = mut or {}
    phib = g.bvals(phi_bc); phi = phi0.copy()
    trans = not mut.get("no_transverse")
    mufun = (lambda x: np.ones_like(x)) if mut.get("mu_one") else mu
    RR, ZZ = np.meshgrid(g.Rc, g.zc, indexing="ij")
    reg = (np.hypot(RR, ZZ) < region) if region else np.ones_like(RR, bool)
    gold = None; it = 0; ch = np.inf
    for it in range(1, maxit + 1):
        ff = g.face_fields(phi, phib, transverse=trans)
        c = [mufun(ff[k][1] / a0) for k in ("Ri", "Ro", "zi", "zo")]
        cz0 = mufun(ff["z0"][1] / a0) if "z0" in ff else np.ones(g.nR)
        A, TRo, Tzo, _ = g.assemble(*c, cz0)
        rhs = 4 * math.pi * G * Mc - g.rhs_dir(TRo, Tzo, phib)
        new = splu(A).solve(rhs.ravel()).reshape(g.nR, g.nz)
        phi = phi + relax * (new - phi)
        gR, gz = g.cell_grad(phi); gm = np.hypot(gR, gz)
        if gold is not None:
            ch = float(np.max(np.abs(gm[reg] - gold[reg]) / np.maximum(gm[reg], 1e-300)))
            if ch < tol:
                break
        gold = gm
        if stop is not None:
            stop()
    return phi, it, ch


# -------------------------------------------------------------------- readouts
def midplane_gR(g, phi, R):
    z0, z1 = g.zc[0], g.zc[1]
    if g.bc0 == "sym":
        Aphi = (z1 ** 2 * phi[:, 0] - z0 ** 2 * phi[:, 1]) / (z1 ** 2 - z0 ** 2)
    else:
        Aphi = phi[:, 0]
    d = np.empty_like(Aphi)
    d[1:-1] = (Aphi[2:] - Aphi[:-2]) / (g.Rc[2:] - g.Rc[:-2])
    d[0] = (Aphi[1] - Aphi[0]) / (g.Rc[1] + g.Rc[0]); d[-1] = (Aphi[-1] - Aphi[-2]) / (g.Rc[-1] - g.Rc[-2])
    return np.interp(np.log(np.atleast_1d(R)), np.log(g.Rc), d)


def field_at(g, phi, R, z):
    """(g_R, g_z) = grad phi at points (bilinear on cell-centred gradients)."""
    from scipy.interpolate import RegularGridInterpolator
    gR, gz = g.cell_grad(phi)
    pts = np.column_stack([np.atleast_1d(R), np.atleast_1d(z)])
    fR = RegularGridInterpolator((g.Rc, g.zc), gR, bounds_error=False, fill_value=None)
    fz = RegularGridInterpolator((g.Rc, g.zc), gz, bounds_error=False, fill_value=None)
    return fR(pts), fz(pts)


def vertical_gz_1d(g, phi, z):
    """For slab controls: g_z along z at the middle column."""
    gR, gz = g.cell_grad(phi)
    i = g.nR // 2
    return np.interp(z, g.zc, gz[i])


# -------------------------------------------------------------------- model densities
def expdisc(M, Rd, hz):
    c = M / (4 * math.pi * Rd * Rd * hz)
    return lambda R, z: c * np.exp(-R / Rd - np.abs(z) / hz)


def plummer(M, b):
    c = 3 * M / (4 * math.pi * b ** 3)
    return lambda R, z: c * (1 + (R * R + z * z) / b ** 2) ** -2.5


def mn_density(M, a, b):
    def rho(R, z):
        zb = np.sqrt(z * z + b * b); s = a + zb
        return (b * b * M / (4 * math.pi)) * (a * R * R + (a + 3 * zb) * s ** 2) / ((R * R + s ** 2) ** 2.5 * zb ** 3)
    return rho


def mn_phi(M, a, b):
    return lambda R, z: -G * M / np.sqrt(R * R + (a + np.sqrt(z * z + b * b)) ** 2)


def mn_gR(M, a, b, R):
    return G * M * R / (R * R + (a + b) ** 2) ** 1.5
