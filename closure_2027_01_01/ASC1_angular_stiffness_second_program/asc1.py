"""ASC1, the second program. The angular stiffness of the cold field, solved from the equation alone.

    lap psi = div d,   d = (1 - mu(|grad w|/a0)) grad w,   w = Phi_b + (1 - lambda K) psi,
    K = -(angular Laplacian),   mu(x) = x/(1+x) - 0.003 min(1, (x/0.08)^2),
    all potentials zero on one outer sphere; a star feels -grad(Phi_b + psi).

Method (this program's own): finite volumes on cells in (r, cos theta); two unknown fields, psi and
chi = K psi, so that no fourth difference is ever taken; Newton's method with the full Jacobian and
a sparse direct solve; the ordinary matter summed over the cells by Gauss-Legendre points; the
ordinary potential from the same discrete Laplacian.

Units: kpc, km/s, Msun. Axisymmetric. half=True: mirror symmetry in the plane (cos theta in [0, 1]).
"""
import math
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spl
from scipy.interpolate import RectBivariateSpline

G = 4.30091e-6
KPC_M = 3.0856775814913673e19
A0_SI = dict(canonical=9.3603e-11, alt=1.1312e-10)
A0 = {k: v*KPC_M/1e6 for k, v in A0_SI.items()}
EPS, XB = 0.003, 0.08


def mu(x):
    return x/(1+x)-EPS*np.minimum(1., (x/XB)**2)


def dmu(x):
    return 1/(1+x)**2-np.where(x < XB, 2*EPS*x/XB**2, 0.)


def law(gb, a0):
    """g with mu(g/a0) g = gb (the round body's law with its continuation)."""
    n = np.asarray(gb, float)/a0
    y = (n+np.sqrt(n*n+4*n))/2+1e-300
    for _ in range(60):
        y = y-(y*mu(y)-n)/(mu(y)+y*dmu(y))
    return y*a0


def march(lo, hi, h):
    f = [lo]
    while f[-1] < hi:
        f.append(f[-1]+h(f[-1]))
    if hi-f[-2] < 0.5*(f[-1]-f[-2]):
        f.pop()
    f[-1] = hi
    return np.array(f)


def radial_faces(r1=0.05, a=0.03, rout=3000., fine=None):
    """0, r1, then steps of a*r (or the smaller fine(r))."""
    h = (lambda r: a*r) if fine is None else (lambda r: min(a*r, fine(r)))
    return np.r_[0., march(r1, rout, h)]


def latitude_faces(a=0.04, e=0.02, hmax=0.05, pole=None):
    """Latitude faces from 0 to pi/2, fine at the plane; pole=(a, e) makes them fine at the axis too."""
    def h(p):
        s = min(a*(p+e), hmax)
        if pole is not None:
            s = min(s, pole[0]*(math.pi/2-p+pole[1]))
        return s
    return march(0., math.pi/2, h)


class Solver:
    def __init__(self, rf, lat, half=True):
        """rf: radial faces from 0; lat: latitude faces from 0 to pi/2 (mirrored to the south if not half)."""
        self.half = half
        if not half:
            lat = np.r_[-lat[:0:-1], lat]
        self.rf, self.lat = rf, lat
        xf = np.sin(lat)
        xf[-1] = 1.
        if not half:
            xf[0] = -1.
        self.xf = xf
        self.latc = 0.5*(lat[1:]+lat[:-1])
        xc = self.xc = np.sin(self.latc)
        rc = self.rc = 0.5*(rf[1:]+rf[:-1])
        nr, nt = self.nr, self.nt = len(rc), len(xc)
        self.n = nr*nt
        dxc = self.dxc = np.diff(xf)
        drc = self.drc = np.diff(rf)
        sf = np.sqrt(np.clip(1-xf[1:-1]**2, 0, None))
        sc = np.sqrt(np.clip(1-xc**2, 0, None))
        rfo = rf[1:]
        I = sp.identity
        # radial faces k = 0 .. nr-1 at rf[k+1]; the last is the outer sphere, where every potential is zero
        dr = np.r_[np.diff(rc), rf[-1]-rc[-1]]
        Dr = sp.diags([-1/dr, 1/dr[:-1]], [0, 1], shape=(nr, nr))
        Avr = sp.diags([0.5*np.ones(nr), 0.5*np.ones(nr-1)], [0, 1], shape=(nr, nr))
        Er = sp.diags([np.ones(nr), -np.ones(nr-1)], [0, -1], shape=(nr, nr))
        # angular faces m = 0 .. nt-2 at xf[m+1]; no flux through the plane (or the south axis) and the axis
        dx = np.diff(xc)
        Dx = sp.diags([-1/dx, 1/dx], [0, 1], shape=(nt-1, nt))
        Avx = sp.diags([0.5*np.ones(nt-1), 0.5*np.ones(nt-1)], [0, 1], shape=(nt-1, nt))
        Et = sp.diags([np.ones(nt-1), -np.ones(nt-1)], [0, -1], shape=(nt, nt-1))
        # derivatives at cell centres: the face differences, taken where they sit, carried to the centre
        mr = np.r_[0.5*(rc[1:]+rc[:-1]), 0.5*(rc[-1]+rf[-1])]
        wr = np.r_[1., (rc[1:]-mr[:-1])/(mr[1:]-mr[:-1])]
        Wr = sp.diags([wr, 1-wr[1:]], [0, -1], shape=(nr, nr))
        mx = 0.5*(xc[1:]+xc[:-1])
        wx = np.zeros((nt, nt-1))
        wx[0, 0] = xc[0]/mx[0] if half else 1.
        for j in range(1, nt-1):
            t = (xc[j]-mx[j-1])/(mx[j]-mx[j-1])
            wx[j, j], wx[j, j-1] = t, 1-t
        wx[nt-1, nt-2] = 1.
        Cr, Cx = Wr@Dr, sp.csr_matrix(wx)@Dx
        self.GrR = sp.kron(Dr, I(nt), format='csr')
        self.TtR = sp.kron(sp.diags(1/rfo)@Avr, sp.diags(-sc)@Cx, format='csr')
        self.GtT = sp.kron(sp.diags(1/rc), sp.diags(-sf)@Dx, format='csr')
        self.TrT = sp.kron(Cr, Avx, format='csr')
        self.DivR = sp.kron(Er, I(nt), format='csr')
        self.DivT = sp.kron(I(nr), Et, format='csr')
        self.AR = np.outer(rfo**2, dxc).ravel()
        self.AT = np.outer(rc*drc, sf).ravel()
        self.L = (self.DivR@sp.diags(self.AR)@self.GrR-self.DivT@sp.diags(self.AT)@self.GtT).tocsr()
        self.K = sp.kron(I(nr), -sp.diags(1/dxc)@Et@sp.diags(sf**2)@Dx, format='csr')
        self.vol = np.outer(np.diff(rf**3)/3, dxc)
        self.Llu = None
        self.whole = 2*math.pi*(2 if half else 1)

    # ---- ordinary matter
    def cells(self, rho, ng=4):
        """The integral of rho r^2 dr dcos(theta) over each cell; rho(R, z) in Msun/kpc^3."""
        t, w = np.polynomial.legendre.leggauss(ng)
        rf, xf = self.rf, self.xf
        r = 0.5*(rf[1:]+rf[:-1])[:, None]+0.5*np.diff(rf)[:, None]*t
        wr = 0.5*np.diff(rf)[:, None]*w*r**2
        x = 0.5*(xf[1:]+xf[:-1])[:, None]+0.5*np.diff(xf)[:, None]*t
        wx = 0.5*np.diff(xf)[:, None]*w
        s = np.sqrt(np.clip(1-x**2, 0, None))
        out = np.zeros((self.nr, self.nt))
        for a in range(ng):                       # by radial point, to keep the arrays small
            R = r[:, a][:, None, None]*s[None]
            Z = r[:, a][:, None, None]*x[None]
            out += wr[:, a][:, None]*np.einsum('ijb,jb->ij', rho(R, Z), wx)
        return out

    def mass_inside(self, m):
        return self.whole*np.cumsum(m.sum(1))

    def ordinary(self, m):
        if self.Llu is None:
            self.Llu = spl.splu(self.L.tocsc())
        return self.Llu.solve(4*math.pi*G*m.ravel())

    # ---- the field
    def flux(self, w, a0, const=None, jac=True):
        out = []
        for Gn, Gt, A, sgn in ((self.GrR, self.TtR, self.AR, 1.), (self.GtT, self.TrT, self.AT, -1.)):
            gn, gt = Gn@w, Gt@w
            q = np.sqrt(gn*gn+gt*gt)+1e-300
            if const is None:
                b, db = 1-mu(q/a0), -dmu(q/a0)/a0
            else:
                b, db = const+0*q, 0*q
            f = sgn*A*b*gn
            J = None
            if jac:
                J = sp.diags(sgn*A*(b+db*gn*gn/q))@Gn+sp.diags(sgn*A*db*gn*gt/q)@Gt
            out.append((f, J))
        N = self.DivR@out[0][0]+self.DivT@out[1][0]
        JN = (self.DivR@out[0][1]+self.DivT@out[1][1]) if jac else None
        return N, JN

    def solve(self, m, a0, lam, const=None, tol=1e-10, floor=1e-6, itmax=60, say=None):
        """Returns dict: phib, psi, chi (cell arrays), iterations, residual."""
        n, nr, nt = self.n, self.nr, self.nt
        phib = self.ordinary(m)
        s1 = np.abs(4*math.pi*G*m).max()
        if const is None:                         # start: the round body's law on the mass inside
            gb = G*self.mass_inside(m)/self.rf[1:]**2
            dg = law(gb, a0)-gb
            dr = np.r_[np.diff(self.rc), self.rf[-1]-self.rc[-1]]
            p1 = -np.cumsum((dg*dr)[::-1])[::-1]
            psi = np.repeat(p1, nt)
        else:
            psi = np.zeros(n)
        chi = self.K@psi
        s2 = max(np.abs(psi).max(), np.abs(phib).max())

        def res(psi, chi, jac):
            N, JN = self.flux(phib+psi-lam*chi, a0, const, jac)
            return self.L@psi-N, chi-self.K@psi, JN

        def size(F1, F2):
            return max(np.abs(F1).max()/s1, np.abs(F2).max()/s2*1e-3)
        F1, F2, JN = res(psi, chi, True)
        e = size(F1, F2)
        it = 0
        while e > tol and it < itmax:
            J = sp.bmat([[self.L-JN, lam*JN], [-self.K, sp.identity(n)]], format='csc')
            du = spl.splu(J).solve(-np.r_[F1, F2])
            step = 1.
            while True:
                p, c = psi+step*du[:n], chi+step*du[n:]
                G1, G2, _ = res(p, c, False)
                e2 = size(G1, G2)
                if e2 < e or step < 1e-3:
                    break
                step /= 2
            if e2 >= e:                           # rounding floor reached: keep what we have
                break
            psi, chi = p, c
            F1, F2, JN = res(psi, chi, True)
            gain, e = e/e2, e2
            it += 1
            if say:
                say("  newton %2d  step %.3g  residual %.3e" % (it, step, e))
            if gain < 1.5 and e < floor:          # no longer converging, and already at rounding size
                break
        sh = (nr, nt)
        return dict(phib=phib.reshape(sh), psi=psi.reshape(sh), chi=chi.reshape(sh), iterations=it,
                    residual=e, cold=(self.L@psi).reshape(sh)/(4*math.pi*G*self.vol))

    # ---- reading a cell array at (R, z)
    def reader(self, f):
        s, p = np.log(self.rc), self.latc
        if self.half:
            k = 6
            p = np.r_[-p[k-1::-1], p]
            f = np.concatenate([f[:, k-1::-1], f], axis=1)
        return Reader(RectBivariateSpline(s, p, f, kx=3, ky=3))


class Reader:
    def __init__(self, spl_):
        self.s = spl_

    def _sp(self, R, z):
        R, z = np.broadcast_arrays(np.asarray(R, float), np.asarray(z, float))
        return R, z, np.hypot(R, z), np.arctan2(z, R)

    def __call__(self, R, z):
        R, z, r, p = self._sp(R, z)
        return self.s.ev(np.log(r), p)

    def grad(self, R, z):
        """(d/dR, d/dz)."""
        R, z, r, p = self._sp(R, z)
        fs, fp = self.s.ev(np.log(r), p, dx=1), self.s.ev(np.log(r), p, dy=1)
        return R/r**2*fs-z/r**2*fp, z/r**2*fs+R/r**2*fp
