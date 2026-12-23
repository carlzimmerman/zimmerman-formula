# Q3 blind (b): the SHARP step, two round halos on the axis, full law Psi(s)=s-ln(1+s).
# The rim itself is the unknown (free boundary): one joined zone, body z=zc-L cos(tau), radius(z)=h(tau).
# For each trial rim xi is solved inside (xi=0 on it; convex, unique); then J(rim) is minimised.
# Units: rim of the unit halo's charge a=5.88, Q=5.4012, a0=1. J in units with 4 pi divided out per steradian*... (2 pi weights kept).
import sys, warnings; warnings.filterwarnings("ignore")
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.optimize import minimize, brentq
p = lambda E: E*E/(1+E)-E+np.log1p(E)
Q0 = 5.4012; A0 = 5.88


class Zone:
    def __init__(s, beta, m2, nt=60, nr=16, nc=14, sym=True):
        s.beta = beta; s.m2 = m2; s.nt = nt; s.nr = nr; s.nc = nc; s.sym = sym
        s.E = brentq(lambda x: p(x)-beta, 1e-6, 9)
        s.R1 = np.sqrt(Q0*(1+s.E)/s.E); s.R2 = s.R1*np.sqrt(m2)
        s.tau = np.linspace(0, np.pi, nt+1); s.eta = np.linspace(0, 1, nr+1)
        idx = lambda i, j: i*(nr+1)+j
        T = []
        for i in range(nt):
            for j in range(nr):
                a, b, c, d = idx(i, j), idx(i+1, j), idx(i, j+1), idx(i+1, j+1)
                if (i < nt//2):
                    T += [(a, b, d), (a, d, c)]
                else:
                    T += [(a, b, c), (b, d, c)]
        T = [t for t in T if sum(k//(nr+1) == 0 for k in t) < 2 and sum(k//(nr+1) == nt for k in t) < 2]
        s.T = np.array(T); s.N = (nt+1)*(nr+1)
        s.free = np.array([idx(i, j) for i in range(1, nt) for j in range(nr)])
        s.u = None

    def shape(s, q, D):
        # q: log-lengths end offsets and cosine coefficients of h/sin
        c = q[2:]
        zl, zr = q[0], q[1]
        L = (zr-zl)/2; zc = (zr+zl)/2
        x = np.cos(s.tau)
        # map nodes: tau grid; z = zc - L cos tau
        H = np.polynomial.chebyshev.chebval(x, c)
        return zc-L*x, np.sin(s.tau)*H

    def mesh(s, q, D):
        z, h = s.shape(q, D)
        Z = np.repeat(z[:, None], s.nr+1, 1); W = h[:, None]*s.eta[None, :]
        return Z.ravel(), W.ravel()

    def rho(s, Z, W, D):
        # smooth ball (1-r^2/a^2)^2, total charge Q: 4 pi rho; density k(1-x)^2, Q=k a^3*(8/105)
        o = np.zeros_like(Z); oz = np.zeros_like(Z); ow = np.zeros_like(Z)
        for M, z0 in ((1.0, 0.0), (s.m2, D)):
            a = A0*np.sqrt(M); k = Q0*M/(a**3*8/105)
            x = ((Z-z0)**2+W**2)/a**2; ins = x < 1
            o += np.where(ins, k*(1-x)**2, 0)
            t = np.where(ins, -4*k*(1-x)/a**2, 0)
            oz += t*(Z-z0); ow += t*W
        return o, oz, ow

    def J(s, q, D, grad=True):
        Z, W = s.mesh(q, D); T = s.T
        if np.any(W.reshape(s.nt+1, -1)[1:-1, -1] <= 0) or q[1] <= q[0]:
            return (1e9, np.zeros_like(q)) if grad else 1e9
        z = Z[T]; w = W[T]
        # gradients of hat functions
        dz = np.stack([z[:, 2]-z[:, 1], z[:, 0]-z[:, 2], z[:, 1]-z[:, 0]], 1)
        dw = np.stack([w[:, 2]-w[:, 1], w[:, 0]-w[:, 2], w[:, 1]-w[:, 0]], 1)
        A2 = (z[:, 1]-z[:, 0])*(w[:, 2]-w[:, 0])-(z[:, 2]-z[:, 0])*(w[:, 1]-w[:, 0])
        sg = np.sign(A2); A = np.abs(A2)/2+1e-300
        bz = -dw/A2[:, None]; bw = dz/A2[:, None]
        wc = w.mean(1); vol = A*wc
        # 3-point edge-mid quadrature for charge
        mid = ((0, 1), (1, 2), (2, 0)); fn = np.zeros_like(z); ql = []
        for i, j in mid:
            zz = .5*(z[:, i]+z[:, j]); ww = .5*(w[:, i]+w[:, j]); r, rz, rw = s.rho(zz, ww, D)
            fn[:, i] += A*ww*r/6; fn[:, j] += A*ww*r/6; ql.append((r, rz, rw, ww))
        f = np.bincount(T.ravel(), fn.ravel(), s.N)
        u = s.u.copy() if s.u is not None else np.zeros(s.N)
        nb = np.setdiff1d(np.arange(s.N), s.free); u[nb] = 0
        ii = np.repeat(T, 3, 1).ravel(); jj = np.tile(T, (1, 3)).ravel()

        def en(u):
            uz = (bz*u[T]).sum(1); uw = (bw*u[T]).sum(1); S = np.hypot(uz, uw)
            return np.sum(vol*(S-np.log1p(S)))+f@u, uz, uw, S
        e0, uz, uw, S = en(u)
        for it in range(40):
            c1 = vol/(1+S)
            g = f+np.bincount(T.ravel(), (c1[:, None]*(bz*uz[:, None]+bw*uw[:, None])).ravel(), s.N)
            c2 = -vol/(1+S)**2/np.maximum(S, 1e-12)
            pr = bz*uz[:, None]+bw*uw[:, None]
            Ke = c1[:, None, None]*(bz[:, :, None]*bz[:, None, :]+bw[:, :, None]*bw[:, None, :])+c2[:, None, None]*pr[:, :, None]*pr[:, None, :]
            K = sp.csc_matrix((Ke.ravel(), (ii, jj)), (s.N, s.N))[s.free][:, s.free]
            du = np.zeros(s.N); du[s.free] = -splu(K.tocsc()).solve(g[s.free])
            t = 1.0
            while True:
                e1, uz1, uw1, S1 = en(u+t*du)
                if e1 <= e0+1e-13*abs(e0) or t < 1e-4: break
                t *= .5
            u = u+t*du; e0, uz, uw, S = e1, uz1, uw1, S1
            if np.max(np.abs(du)) < 1e-9: break
        s.u = u; s.S = S
        Jv = e0+s.beta*vol.sum()
        if not grad: return Jv
        # exact derivative of the discrete J with node places (xi held: it is stationary)
        dens = S-np.log1p(S)+s.beta; c1 = 1/(1+S)
        # div V = sum b_i.V_i ; dJ = vol*dens*(divV)+A*dens*dwc - vol*c1*(grad u . gradV . grad u)
        ug = u[T]
        Gz = (vol*dens)[:, None]*bz - (vol*c1*uz)[:, None]*(bz*uz[:, None]+bw*uw[:, None])
        Gw = (vol*dens)[:, None]*bw+(A*dens/3)[:, None] - (vol*c1*uw)[:, None]*(bz*uz[:, None]+bw*uw[:, None])
        # charge term: sum over mids A/3*ww*r*um
        tot = np.zeros(len(A))
        for (i, j), (r, rz, rw, ww) in zip(mid, ql):
            um = .5*(ug[:, i]+ug[:, j]); tot += ww*r*um/3
            for v in (i, j):
                Gz[:, v] += .5*A/3*ww*rz*um
                Gw[:, v] += .5*A/3*um*(r+ww*rw)
        Gz += (A*tot)[:, None]*bz; Gw += (A*tot)[:, None]*bw
        gz = np.bincount(T.ravel(), Gz.ravel(), s.N).reshape(s.nt+1, -1).sum(1)
        gw = (np.bincount(T.ravel(), Gw.ravel(), s.N).reshape(s.nt+1, -1)*s.eta).sum(1)
        x = np.cos(s.tau); g = np.zeros_like(q)
        g[0] = np.sum(gz*(1+x)/2); g[1] = np.sum(gz*(1-x)/2)
        V = np.polynomial.chebyshev.chebvander(x, len(q)-3)
        g[2:] = (gw*np.sin(s.tau))@V
        return Jv, g

    def start(s, D, fill=.75):
        zl, zr = -s.R1, D+s.R2; x = np.cos(s.tau); z = (zl+zr)/2-(zr-zl)/2*x
        b1 = np.sqrt(np.maximum(s.R1**2-z**2, 0)); b2 = np.sqrt(np.maximum(s.R2**2-(z-D)**2, 0))
        h = np.maximum(b1, b2); n = fill*s.R2
        btw = (z > 0) & (z < D); h = np.where(btw, np.maximum(h, n), h)
        k = slice(2, -2); c = np.polynomial.chebyshev.chebfit(x[k], h[k]/np.sin(s.tau[k]), s.nc-1)
        return np.concatenate([[zl, zr], c])

    def solve(s, D, q):
        r = minimize(s.J, q, args=(D,), jac=True, method='BFGS', options=dict(gtol=1e-6, maxiter=400), )
        return r

    def neck(s, q, D):
        z, h = s.shape(q, D); k = (z > .3*D) & (z < min(D, s.R1+(D-s.R1)*.9)); return h[k].min()

    def single(s, M):
        # exact J of one round zone, same charge, by radial quadrature (weights 2 pi dropped: int dz w dw = 2 int r^2 dr)
        a = A0*np.sqrt(M); k = Q0*M/(a**3*8/105); R = s.R1*np.sqrt(M)
        r = np.linspace(0, R, 200001); x = np.minimum(r/a, 1); q = k*a**3*(x**3/3-2*x**5/5+x**7/7)
        fl = q[1:]/r[1:]**2; S = np.concatenate([[0], fl/(1-fl)])
        K = np.trapz((s.beta-p(S))*r*r, r)
        return 2*K


if __name__ == '__main__':
    beta = float(sys.argv[1]); m2 = float(sys.argv[2]); nt = int(sys.argv[3]); nr = int(sys.argv[4]); nc = int(sys.argv[5])
    Z = Zone(beta, m2, nt, nr, nc); R12 = Z.R1+Z.R2
    if len(sys.argv) > 6:   # derivative check
        q = Z.start(1.05*R12); Z.J(q, 1.05*R12); J0, g = Z.J(q, 1.05*R12)
        for i in (0, 1, 2, 5):
            d = np.zeros_like(q); d[i] = 1e-4; print(i, g[i], (Z.J(q+d, 1.05*R12, False)-Z.J(q-d, 1.05*R12, False))/2e-4)
        sys.exit()
    # mesh bias: one round zone on the same kind of mesh
    print("beta %.3e mass ratio %.3f mesh %d %d %d R1 %.4f R2 %.4f" % (beta, m2, nt, nr, nc, Z.R1, Z.R2), flush=True)
    J2 = Z.single(1)+Z.single(m2); q = Z.start(1.0*R12)
    ds = float(__import__("os").environ.get("DS0","1.0")); step = .03; last = None
    while step > .0024 and ds < 1.8:
        D = ds*R12; q0 = q.copy()
        if last is not None: q0[1] += D-last;
        r = Z.solve(D, q0); nk = Z.neck(r.x, D)
        ok = r.fun < 1e8 and nk > .12*Z.R2 and np.max(np.abs(r.jac)) < 3e-3
        print("  D/(R1+R2) %.4f J-2sep %.5f (sep %.5f) neck/R2 %.3f |g| %.1e it %d %s" % (ds, r.fun-J2, J2, nk/Z.R2, np.max(np.abs(r.jac)), r.nit, "joined" if ok else "LOST"), flush=True)
        if ok: q = r.x; last = D; ds += step
        else: ds -= step/2; step /= 2; Z.u = None
        if not ok and last is None: break
