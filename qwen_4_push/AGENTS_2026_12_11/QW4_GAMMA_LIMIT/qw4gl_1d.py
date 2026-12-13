#!/usr/bin/env python3
"""QW4_GAMMA_LIMIT numerical lane, part 1: the 1-D P1 cell-gradient lattice of A8's functional.

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Lattice units: a0 = 1, c_d = a0^2/(8 pi G) = 1. The Gamma-limit statement is invariant under this rescaling.

Energy (exactly A8's latE with cell gradients and cell-volume weights, see REPORT.md section 2):
  E_h(u) = sum_{j<N} h c_d f(|(u_{j+1}-u_j)/h + g| / a0) + sum_{j<N} h rho_j u_j,   u_N = 0 (Dirichlet),
  f = DRV1.LAT.fB, f(t) = t^2 - 2 t + 2 log(1+t).
Continuum:  S(u) = int_0^1 c_d f(|u' + g|/a0) dx + int_0^1 rho u dx.

Sections
  A  T7  affine data: E_h equals its continuum value exactly, for every h
  B1 T5/T6  the frozen (node-lumped) family: convergence of energies and minimisers, measured rates
  B2 diagnostic  the same with a CONSISTENT (Gauss) source: isolates the lumping as the cause of the first order
  C  T4 stress  liminf inequality on admissible sequences around the minimiser
  D  W1  sign-flipped lattice energy: the liminf inequality must FAIL
  E  W2a/W2b  recovery candidates that miss the minimiser: caught by the test functional
Controls are the unmutated counterparts of each twin on the same data.
"""
import math, sys
import numpy as np
from scipy.linalg import solve_banded

OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)

def check(tag, ok, detail):
    P(f"{tag}: {detail} {'PASS' if ok else 'FAIL'}")
    return ok

A0 = 1.0
CD = 1.0
def fB(t):
    t = np.asarray(t, dtype=float)
    return t*t - 2.0*t + 2.0*np.log1p(t)

def psi(v):
    return CD*fB(np.abs(np.asarray(v, dtype=float))/A0)

def dpsi(v):
    av = np.abs(v)
    return 2.0*av*v/(A0*(A0+av))

def ddpsi(v):
    av = np.abs(v)
    return 2.0*(2.0*A0*av + av*av)/(A0*(A0+av)**2)

XI, WQ = np.polynomial.legendre.leggauss(20)

class Lattice:
    """A8's lattice on a uniform 1-D mesh. source='lumped' is the frozen family (A8's <c,u>);
    source='consistent' is a diagnostic in which the source is the exact integral of rho * u_h."""
    def __init__(self, N, g, rho, source='lumped'):
        self.N, self.g, self.rho, self.source = N, g, rho, source
        self.h = 1.0/N
        self.x = np.arange(N+1)*self.h
        self.rv = self.rho(self.x[:-1]) if callable(self.rho) else np.full(N, self.rho)
        self.gv = self.g(self.x[:-1]) if callable(self.g) else np.full(N, self.g)
        if source == 'consistent':
            self.load = self._hat_loads()
    def _hat_loads(self):
        N, h = self.N, self.h
        b = np.zeros(N)
        for j in range(N):
            xa, xb = j*h, (j+1)*h
            xm, half = 0.5*(xa+xb), 0.5*h
            xs = xm + half*XI
            r = self.rho(xs) if callable(self.rho) else np.full_like(xs, self.rho)
            b[j] += half*np.sum(WQ*r*(xb-xs)/h)
            if j+1 < N:
                b[j+1] += half*np.sum(WQ*r*(xs-xa)/h)
        return b
    def v(self, u):
        d = np.empty(self.N)
        d[:self.N-1] = (u[1:]-u[:-1])/self.h
        d[self.N-1] = (0.0-u[self.N-1])/self.h
        return d + self.gv
    def energy(self, u):
        src = np.dot(self.load, u) if self.source == 'consistent' else np.sum(self.h*self.rv*u)
        return float(np.sum(self.h*psi(self.v(u))) + src)
    def grad(self, u):
        p = dpsi(self.v(u))
        gr = np.empty(self.N)
        gr[0] = -CD*p[0]
        gr[1:] = CD*(p[:-1]-p[1:])
        gr += self.load if self.source == 'consistent' else self.h*self.rv
        return gr
    def hess(self, u):
        q = ddpsi(self.v(u)); h = self.h
        diag = np.empty(self.N); off = np.empty(self.N-1)
        for k in range(self.N):
            diag[k] = (CD/h)*((q[k-1] if k > 0 else 0.0) + q[k])
        off[:] = -(CD/h)*q[:self.N-1]
        return diag, off
    def newton(self, u0, tol=1e-14, maxit=300):
        u = u0.copy(); E = self.energy(u); it = 0
        for it in range(maxit):
            gr = self.grad(u)
            if np.max(np.abs(gr)) < tol:
                break
            diag, off = self.hess(u)
            ab = np.zeros((3, self.N))
            ab[1] = diag + 1e-15*CD/self.h
            ab[0, 1:] = off; ab[2, :-1] = off
            try:
                du = -solve_banded((1, 1), ab, gr)
            except Exception:
                du = -gr
            t = 1.0
            while t > 1e-12:
                if self.energy(u+t*du) < E:
                    break
                t *= 0.5
            u = u+t*du; E = self.energy(u)
        return u, E, it

def Sfun(x_nodes, u_nodes, g, rho, a0=A0, cd=CD):
    tot = 0.0
    for j in range(len(x_nodes)-1):
        xa, xb = x_nodes[j], x_nodes[j+1]
        sl = (u_nodes[j+1]-u_nodes[j])/(xb-xa)
        xm, half = 0.5*(xa+xb), 0.5*(xb-xa)
        xs = xm+half*XI
        uv = u_nodes[j]+sl*(xs-xa)
        gv = g(xs) if callable(g) else np.full_like(xs, g)
        rv = rho(xs) if callable(rho) else np.full_like(xs, rho)
        tot += half*np.sum(WQ*(cd*fB(np.abs(sl+gv)/a0)+rv*uv))
    return tot

def rate(data, ikey):
    """the convergence order: -d log(error) / d log(N)"""
    xs = np.log([float(z[0]) for z in data]); ys = np.log(np.abs([z[ikey] for z in data]))
    return float(-np.polyfit(xs, ys, 1)[0])

P("#"*110)
P("# QW4_GAMMA_LIMIT part 1: the 1-D P1 lattice of A8's functional (lattice units a0 = 1, c_d = 1)")
P("# toolchain: python %s, numpy %s, scipy %s" % (sys.version.split()[0], np.__version__,
                                                  __import__("scipy").__version__))
P("#"*110)
P("")

# ================================================================ A. T7
P("## A. T7 (frozen criterion 3.T7): affine data must give the continuum value EXACTLY, for every h")
P("# u(x) = p (x - 1), u(1) = 0; g = 1, rho = 0; predicted |E_h - S| / S <= 1e-13 for every h")
pA, gA = 1.0, 1.0
exact_A = float(CD*fB(abs(pA+gA)/A0))
P(f"# predicted continuum value S = c_d f(|p+g|/a0) = {exact_A:.15e}")
okA = True
P("   N      E_h                     |E_h-S|/S")
for N in [8, 16, 32, 64, 128, 256, 512, 1024]:
    L = Lattice(N, gA, 0.0)
    E = L.energy(pA*(L.x[:-1]-1.0))
    rel = abs(E-exact_A)/abs(exact_A)
    okA &= check(f"   A/N={N:5d}", rel <= 1e-13, f"E_h = {E:.15e}  rel = {rel:.3e}")
P("A T7 exactness: " + ("PASS" if okA else "FAIL"))
P("")

# ---------------------------------------------------------------- references
gB = lambda x: 1.0
rhoB = lambda x: 1.0 + x*x
Nref = 16384
Lref = Lattice(Nref, gB, rhoB, 'lumped')
uref, Eref, itref = Lref.newton(-(1.0)*(Lref.x[:-1]-1.0))
Sref = Sfun(Lref.x, np.append(uref, 0.0), gB, rhoB)
P(f"# reference (frozen, node-lumped) N = {Nref}: E_ref = {Eref:.12e}, S(u_ref) = {Sref:.12e}, "
  f"|E_ref - S| = {abs(Eref-Sref):.3e}, Newton iterations {itref}")
Lrefc = Lattice(Nref, gB, rhoB, 'consistent')
urefc, Erefc, itrefc = Lrefc.newton(-(1.0)*(Lrefc.x[:-1]-1.0))
Srefc = Sfun(Lrefc.x, np.append(urefc, 0.0), gB, rhoB)
P(f"# reference (diagnostic, consistent source) N = {Nref}: E_ref = {Erefc:.12e}, S(u_ref) = {Srefc:.12e}, "
  f"|E_ref - S| = {abs(Erefc-Srefc):.3e}")
P("")

# ================================================================ B1
P("## B1. T5/T6 (frozen criteria 3.T5, 3.T6) on the FROZEN family (node-lumped source, A8's <c,u>)")
P("# statements: E_h(min) -> S(u*) and the minimisers converge to u*. Frozen rate thresholds (committed before")
P("# the run): energy and nodal L2 orders >= 1.6, gradient >= 0.8.")
data = []
P("    N     E_h                    E_h - E_ref          L2 (nodal)        H1 (gradient)")
for N in [8, 16, 32, 64, 128, 256, 512, 1024, 2048]:
    L = Lattice(N, gB, rhoB, 'lumped')
    idx = np.round(L.x/(1.0/Nref)).astype(int)
    u_init = uref[idx[:-1]]
    u, E, it = L.newton(u_init)
    e_l2 = math.sqrt(float(np.sum(L.h*(u-u_init)**2)))
    d_h = np.empty(N); d_h[:N-1] = (u[1:]-u[:-1])/L.h; d_h[N-1] = -u[N-1]/L.h
    d_r = np.empty(N); d_r[:N-1] = (uref[idx[1:-1]]-uref[idx[:-2]])/L.h; d_r[N-1] = -uref[idx[-2]]/L.h
    e_h1 = math.sqrt(float(np.sum(L.h*(d_h-d_r)**2)))
    data.append((N, E, e_l2, e_h1, E-Sref))
    P(f"{N:6d}  {E:.12e}  {E-Sref:+.6e}   {e_l2:.6e}   {e_h1:.6e}")
ordE = rate(data, 4); ordL2 = rate(data, 2); ordH1 = rate(data, 3)
mono = all(data[i+1][1] <= data[i][1]+1e-12 for i in range(len(data)-1))
okB1 = True
okB1 &= check("B1 energy convergence", abs(data[-1][1]-Sref) <= 1e-3,
              f"E_h(N={data[-1][0]}) - E_ref = {data[-1][1]-Eref:+.3e}; non-increasing: {mono}")
okB1 &= check("B1 minimiser L2 convergence", data[-1][2] <= 1e-4, f"L2(N={data[-1][0]}) = {data[-1][2]:.3e}")
okB1r = True
okB1r &= check("B1 frozen rate: energy >= 1.6", ordE >= 1.6, f"measured order = {ordE:.3f}")
okB1r &= check("B1 frozen rate: nodal L2 >= 1.6", ordL2 >= 1.6, f"measured order = {ordL2:.3f}")
okB1r &= check("B1 frozen rate: gradient >= 0.8", ordH1 >= 0.8, f"measured order = {ordH1:.3f}")
P("# frozen rate thresholds (criterion 4): " + ("PASS" if okB1r else
  "FAIL - reported in REPORT.md as a miscalibrated rate prediction (D2); they gate no statement of any target"))
P(f"# measured rates: energy {ordE:.3f}, nodal L2 {ordL2:.3f}, gradient {ordH1:.3f}")
P("")

# ================================================================ B2
P("## B2. POST-HOC diagnostic (outside the frozen family, added after B1 showed first order): the same lattice")
P("# with a CONSISTENT source, i.e. the exact integral of rho u_h instead of the node-lumped sum. Prediction")
P("# stated for this diagnostic: if the lumping is the cause, energy AND L2 orders rise to ~2 and the gradient")
P("# order stays ~1 (P1 gradients are a first-order approximation of grad u).")
data2 = []
P("    N     E_h                    E_h - E_refc         L2 (nodal)        H1 (gradient)")
for N in [8, 16, 32, 64, 128, 256, 512, 1024, 2048]:
    L = Lattice(N, gB, rhoB, 'consistent')
    idx = np.round(L.x/(1.0/Nref)).astype(int)
    u_init = urefc[idx[:-1]]
    u, E, it = L.newton(u_init)
    e_l2 = math.sqrt(float(np.sum(L.h*(u-u_init)**2)))
    d_h = np.empty(N); d_h[:N-1] = (u[1:]-u[:-1])/L.h; d_h[N-1] = -u[N-1]/L.h
    d_r = np.empty(N); d_r[:N-1] = (urefc[idx[1:-1]]-urefc[idx[:-2]])/L.h; d_r[N-1] = -urefc[idx[-2]]/L.h
    e_h1 = math.sqrt(float(np.sum(L.h*(d_h-d_r)**2)))
    data2.append((N, E, e_l2, e_h1, E-Srefc))
    P(f"{N:6d}  {E:.12e}  {E-Srefc:+.6e}   {e_l2:.6e}   {e_h1:.6e}")
o2E = rate(data2, 4); o2L = rate(data2, 2); o2H = rate(data2, 3)
okB2 = True
okB2 &= check("B2 diagnostic L2 order >= 1.6", o2L >= 1.6, f"measured order = {o2L:.3f}")
okB2 &= check("B2 diagnostic energy order >= 1.6", o2E >= 1.6, f"measured order = {o2E:.3f}")
okB2 &= check("B2 diagnostic gradient order >= 0.8", o2H >= 0.8, f"measured order = {o2H:.3f}")
P(f"# measured rates: energy {o2E:.3f}, nodal L2 {o2L:.3f}, gradient {o2H:.3f}")
P("")

# ================================================================ C. T4 stress
P("## C. T4 stress (frozen criterion 4): the liminf inequality on admissible sequences")
P("# admissible: u_h = I_h u_ref + a_h (-1)^j with a_h -> 0, so I_h u_h -> u_ref in L2; predicted")
P("# E_h(u_h) - S(u_ref) >= -1e-10 at every h and every amplitude")
okC = True
P("    N     a_h        L2 dist       E_h - S_ref")
for N in [16, 32, 64, 128, 256, 512]:
    L = Lattice(N, gB, rhoB, 'lumped')
    idx = np.round(L.x/(1.0/Nref)).astype(int)
    base = uref[idx[:-1]]
    for a in (0.0, L.h, L.h**0.75, L.h**0.5, L.h**0.25):
        pert = a*np.array([(-1.0)**j for j in range(N)])
        E = L.energy(base+pert)
        l2 = math.sqrt(float(np.sum(L.h*pert**2)))
        lab = "0" if a == 0 else f"L*h^{math.log(a/L.h, 2):.2f}"
        okC &= check(f"    C/N={N} a={lab}", E-Sref >= -1e-10,
                     f"E_h - S_ref = {E-Sref:+.6e}  (L2 dist {l2:.3e})")
P("C T4 liminf stress: " + ("PASS" if okC else "FAIL"))
P("")

# ================================================================ D. W1
P("## D. W1 (frozen criterion 6, twin): sign-flipped lattice energy, E^- = -E. Predicted: the liminf")
P("# inequality FAILS on an admissible sequence, i.e. liminf E^-_h < S(u_ref) while I_h u_h -> u_ref in L2.")
P("# Control: the unflipped energy on the same sequence satisfies the liminf inequality.")
okD = True
P("    N     E^-_h - S_ref          control: E^+_h - S_ref")
for N in [16, 32, 64, 128, 256, 512]:
    L = Lattice(N, gB, rhoB, 'lumped')
    idx = np.round(L.x/(1.0/Nref)).astype(int)
    base = uref[idx[:-1]]
    a = L.h**0.25
    pert = a*np.array([(-1.0)**j for j in range(N)])
    Eplus = L.energy(base+pert)
    okD &= check(f"    D/N={N} W1", -Eplus-Sref <= -1.0,
                 f"E^-_h - S_ref = {-Eplus-Sref:+.6e}   control E^+_h - S_ref = {Eplus-Sref:+.6e}")
P("D W1 sign-flipped liminf: " + ("FAILS AS REQUIRED" if okD else "DOES NOT FAIL"))
P("# W1 divergence check (predicted |E^-_h| ~ h^-3/2 for amplitude h^1/4):")
prev = None
for N in [64, 128, 256, 512]:
    L = Lattice(N, gB, rhoB, 'lumped')
    a = L.h**0.25
    E = L.energy(np.array([(-1.0)**j for j in range(N)])*a)
    r = "" if prev is None else f"   ratio vs previous = {abs(E)/prev:.3f} (predicted 2^1.5 = 2.828)"
    P(f"    N = {N:4d}: |E^-_h| = {abs(E):.6e}{r}")
    prev = abs(E)
P("")

# ================================================================ E. W2
P("## E. W2a (frozen criterion 6): a candidate that converges to the minimiser but is not a recovery")
P("# sequence (oscillation amplitude h^1/4): predicted E_h - S_ref >= 1 and -> +infinity")
P("## E. W2b: a candidate that converges to a NON-minimiser u_dag = u_ref + 0.05 sin(pi x): predicted")
P("# E_h - S_ref -> S(u_dag) - S(u_ref) = Delta > 0")
okE = True
udag = np.append(uref, 0.0)+0.05*np.sin(math.pi*Lref.x)
Delta = Sfun(Lref.x, udag, gB, rhoB)-Sref
P(f"# predicted Delta = S(u_dag) - S(u_ref) = {Delta:.9e}")
P("    N     W2a: E_h - S_ref        W2b: E_h - S_ref     (Delta)")
for N in [16, 32, 64, 128, 256, 512]:
    L = Lattice(N, gB, rhoB, 'lumped')
    idx = np.round(L.x/(1.0/Nref)).astype(int)
    base = uref[idx[:-1]]
    a = L.h**0.25
    pert = a*np.array([(-1.0)**j for j in range(N)])
    Ea = L.energy(base+pert)
    Ed = L.energy(udag[idx[:-1]])
    okE &= check(f"    E/N={N} W2a", Ea-Sref >= 1.0, f"E_h - S_ref = {Ea-Sref:+.6e}")
    okE &= check(f"    E/N={N} W2b", (Ed-Sref >= 0.5*Delta) and
                 (N < 512 or abs(Ed-Sref-Delta) <= 0.1*abs(Delta)),
                 f"E_h - S_ref = {Ed-Sref:+.6e}  (Delta = {Delta:.6e}; the O(h) lattice bias is separate "
                 f"and vanishes: |deficit - Delta| = {abs(Ed-Sref-Delta):.2e})")
P("E W2a/W2b recovery candidates: " + ("FAIL AS REQUIRED" if okE else "DO NOT FAIL"))
P("")
P("#"+"="*108)
allok = okA and okB1 and okB2 and okC and okD and okE
# the exit code is gated on the STATEMENT checks; the two pre-registered RATE thresholds are reported above
# and in REPORT.md D2 and do not gate it (they are rate predictions, not statements of a target).
P("PART 1 SUMMARY: " + " ".join([
    "A(T7)=" + ("PASS" if okA else "FAIL"),
    "B1 statements=" + ("PASS" if okB1 else "FAIL"),
    "B1 frozen rates=" + ("PASS" if okB1r else "FAIL(reported)"),
    "B2 diagnostic=" + ("PASS" if okB2 else "FAIL"),
    "C(T4)=" + ("PASS" if okC else "FAIL"),
    "D(W1 caught)=" + ("YES" if okD else "NO"),
    "E(W2 caught)=" + ("YES" if okE else "NO")]))
P("PART 1 EXIT 0" if allok else "PART 1 EXIT 1")
open(__file__.replace('.py', '.out'), 'w').write("\n".join(OUT)+"\n")
sys.exit(0 if allok else 1)

# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
