"""a_layer.py : reviewer A, blind. One-dimensional layered field, second variation of the law's energy
E = Int 2 W_Q(|D K phi|) dx, K = exp((1/2) D l^2(X) D), X = |D C phi| (pull in units of a0, lengths in pc).
In one dimension D K phi = exp((1/2) D^2 l^2) u = v, with u = phi' the unfiltered pull.
2 lambda Int b^2 = Int W''(v) dv^2 + Int W'(v) ddv,   b = a' the unfiltered wave (dv, ddv: first, second change of v).
Key frozen: dv = exp(B) b, ddv = 0.
W'' is infinite but integrable where v = 0: on every cell it is replaced by its exact mean for v linear in the cell,
[W'(v+) - W'(v-)]/(v+ - v-).  exp(B) is a contour sum of resolvents (z - B)^-1 (Talbot parabola, 32 nodes);
first and second derivatives with respect to the field were written out by hand and are checked against differences of E."""
import numpy as np
from scipy.sparse import diags, identity, csc_matrix
from scipy.sparse.linalg import eigsh, LinearOperator, splu
from scipy.special import erf

def Wp(y): return np.sqrt(y*y + 4*y) - y
def Wpp(y): return (y + 2)/np.sqrt(y*y + 4*y) - 1
def W(y): return 0.5*(y + 2)*np.sqrt(y*y + 4*y) - 2*np.arccosh(1 + y/2) - y*y/2
def P(v): return np.sign(v)*Wp(np.abs(v))
NQ = 32
th = (-np.pi + (np.arange(NQ) + 0.5)*2*np.pi/NQ); th = th[th > 0]
ZK = NQ*(0.1309 - 0.1194*th**2 + 0.2500j*th); ZP = NQ*(-0.2388*th + 0.2500j)
CK = 2*(-1j/NQ)*np.exp(ZK)*ZP                       # factor 2: take the real part of the half sum

class Layer:
    def __init__(s, u, L=6000., llo=0.0338, lhi=30., Xc=0.12, Lc=1000.):
        s.N = len(u); s.dx = L/s.N; s.u = np.array(u, float); s.L = L
        s.a, s.b2, s.Xc = llo**2, lhi**2 - llo**2, Xc
        s.Ck = np.exp(-0.5*(Lc*2*np.pi*np.fft.rfftfreq(s.N, s.dx))**2)
        e = np.ones(s.N); D = diags([e[1:], -2*e, e[1:]], [-1, 0, 1], format='lil'); D[0, -1] = 1; D[-1, 0] = 1
        s.D2 = csc_matrix(D)/(2*s.dx**2)            # one half of the second derivative
    def C(s, q): return np.fft.irfft(np.fft.rfft(q)*s.Ck, n=s.N)
    def F(s, U): return s.a + s.b2*np.exp(-(U/s.Xc)**2)
    def lus(s, l2):
        I = identity(s.N, format='csc'); B = s.D2@diags(l2)
        return [splu(csc_matrix(z*I - B)) for z in ZK]
    def v(s, u, l2=None):
        if l2 is None: l2 = s.F(s.C(u))
        return sum((c*M.solve(u.astype(complex))) for c, M in zip(CK, s.lus(l2))).real
    def energy(s, u, l2=None):                      # v linear between points, 8-point Gauss in every cell
        v = s.v(u, l2); w = np.roll(v, -1); x, g = np.polynomial.legendre.leggauss(8); x = 0.5*(x + 1); g = g/2
        return 2*s.dx*(g[:, None]*W(np.abs(v[None]*(1 - x[:, None]) + w[None]*x[:, None]))).sum()
    def prepare(s):
        U = s.C(s.u); ex = s.b2*np.exp(-(U/s.Xc)**2); l2 = s.a + ex; s.l = np.sqrt(l2); s.U = U
        s.F1 = -2*U/s.Xc**2*ex; s.F2 = ex*(4*U**2/s.Xc**4 - 2/s.Xc**2)
        s.LU = s.lus(l2); s.q = [M.solve(s.u.astype(complex)) for M in s.LU]
        s.v0 = sum(c*q for c, q in zip(CK, s.q)).real
        vp = 0.5*(s.v0 + np.roll(s.v0, -1)); vm = np.roll(vp, 1); d = vp - vm
        sm = np.abs(d) < 1e-9*(1e-6 + np.abs(s.v0))
        s.m = np.where(sm, Wpp(np.maximum(np.abs(s.v0), 1e-14)), (P(vp) - P(vm))/np.where(sm, 1, d))
        c = P(s.v0).astype(complex); s.h = [s.D2@M.solve(c, 'T') for M in s.LU]
        s.diag2 = sum(ck*h*q for ck, h, q in zip(CK, s.h, s.q)).real*s.F2
        s.J0 = sum(ck*h*q for ck, h, q in zip(CK, s.h, s.q)).real
    def Hop(s, b, live=True):                       # b -> (1/2)[J' W'' J + H2] b, so that lambda = b.Hop(b)/b.b
        b = np.asarray(b, float).reshape(-1)
        if not live:
            dv = sum(c*M.solve(b.astype(complex)) for c, M in zip(CK, s.LU)).real
            y = (s.m*dv).astype(complex)
            return 0.5*sum(c*M.solve(y, 'T') for c, M in zip(CK, s.LU)).real
        Cb = s.C(b); dl = s.F1*Cb
        z = [M.solve(b + s.D2@(dl*q)) for M, q in zip(s.LU, s.q)]
        dv = sum(c*x for c, x in zip(CK, z)).real; y = s.m*dv
        o1 = np.zeros(s.N, complex); o2 = np.zeros(s.N, complex)
        for c, M, q, h, x in zip(CK, s.LU, s.q, s.h, z):
            t = M.solve(y + h*dl, 'T'); o1 += c*t; o2 += c*(q*(s.D2@t) + h*x)
        return 0.5*(o1.real + s.C(s.F1*o2.real + s.diag2*Cb))
    def eig(s, live=True, which='LA', k=1, zero_mean=True, tol=1e-6, hp=None):
        def f(b):
            b0 = np.asarray(b, float).reshape(-1); b = b0 - b0.mean() if zero_mean else b0
            if hp is not None: b = hp(b)
            o = s.Hop(b, live)
            if hp is not None: o = hp(o)
            return b0 + (o - o.mean() if zero_mean else o)      # shifted by one: absolute tolerance
        w, V = eigsh(LinearOperator((s.N, s.N), matvec=f, dtype=float), k=k, which=which, tol=tol, ncv=max(30, 4*k), maxiter=3000)
        i = np.argsort(w); i = i[::-1] if which == 'LA' else i
        return w[i] - 1, V[:, i]

def grid(N, L=6000.): return (np.arange(N) + 0.5)*L/N
def per(x, L=6000.): return (x + L/2) % L - L/2
def bump(x, x0, sig, A, L=6000.): return A*np.exp(-per(x - x0, L)**2/(2*sig**2))              # a bump in the pull
def sheet(x, x0, sig, A, L=6000.):                  # a mass sheet: the pull steps by A across it, on an even background
    d = per(x - x0, L); return A*(0.5*erf(d/(np.sqrt(2)*sig)) - d/L)
def make(case, N, g0=0.12, seed=1, L=6000., n=20):
    x = grid(N, L)
    if case == 'i':  return g0 + bump(x, L/2, 30., 1.0, L)
    if case == 'iM': return g0 + sheet(x, L/2, 30., 1.0, L)
    rng = np.random.default_rng(seed); x0 = rng.uniform(0, L, n); sg = rng.choice([-1., 1.], n)
    f = bump if case == 'ii' else sheet
    u = g0*np.ones(N)
    for a, b in zip(x0, sg): u = u + f(x, a, 15., b, L)
    return u
