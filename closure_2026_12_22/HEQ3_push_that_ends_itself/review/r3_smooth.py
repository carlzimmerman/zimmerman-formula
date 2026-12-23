# Q3 blind (c): does a smoothed step hide the jump? Two equal halos, half box, plain finite volumes on (z,w).
# J = sum Psi(|grad xi|)+beta xi^2/(xi^2+e^2)+4 pi rho xi. Every pass lowers J: both Psi and K are concave in (.)^2,
# so each is replaced by its tangent in (.)^2 (a straight linear solve). Then Newton to finish.
import sys, warnings; warnings.filterwarnings("ignore")
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.optimize import brentq
beta = float(sys.argv[1]); h = float(sys.argv[2]); es = [float(x) for x in sys.argv[3].split(',')]; ds = [float(x) for x in sys.argv[4].split(',')]
p = lambda E: E*E/(1+E)-E+np.log1p(E)
Q0 = 5.4012; a = 5.88; E = brentq(lambda x: p(x)-beta, 1e-6, 9); R1 = np.sqrt(Q0*(1+E)/E)
print("beta %.3e h %.3f R1 %.3f layer width e/E: " % (beta, h, R1), [round(e/E, 3) for e in es])


def setup(D):
    nz = int((D/2+R1*1.45)/h); nw = int(R1*1.45/h)
    z = (np.arange(nz)+.5)*h; w = (np.arange(nw)+.5)*h
    Z, W = np.meshgrid(z, w, indexing='ij'); k = Q0/(a**3*8/105)
    x = ((Z-D/2)**2+W**2)/a**2; rho = np.where(x < 1, k*(1-x)**2, 0); V = W*h*h
    rho *= 2*Q0/np.sum(rho*V)   # int w dz dw rho*2pi = 4 pi Q -> sum = 2Q
    n = nz*nw; id = np.arange(n).reshape(nz, nw)
    # corner-cell energy: gradient from the 4 cells round each corner, plus walls (mirror at z=0, axis natural, xi=0 outside)
    c = np.stack([id[:-1, :-1], id[1:, :-1], id[:-1, 1:], id[1:, 1:]], -1).reshape(-1, 4)
    wv = np.repeat((w[:-1]+h/2)[None, :], nz-1, 0).ravel()*h*h
    # axis strip and mirror strip: one-direction differences, half width
    return z, w, Z, W, rho, V, id, c, wv, nz, nw


def solve(D, e, start, x=None):
    z, w, Z, W, rho, V, id, c, wv, nz, nw = setup(D); n = nz*nw
    # difference operators per corner (two triangles averaged keeps checkerboard out): use both diagonal triangles
    T = np.concatenate([c[:, [0, 1, 2]], c[:, [3, 2, 1]]]); sg = np.concatenate([np.ones(len(c)), -np.ones(len(c))])/h
    vt = np.concatenate([wv, wv])/2
    m = len(T); r = np.arange(m)
    Gz = sp.csr_matrix((np.concatenate([-sg, sg]), (np.concatenate([r, r]), np.concatenate([T[:, 0], T[:, 1]]))), (m, n))
    Gw = sp.csr_matrix((np.concatenate([-sg, sg]), (np.concatenate([r, r]), np.concatenate([T[:, 0], T[:, 2]]))), (m, n))
    b = (rho*V).ravel(); VV = V.ravel()
    if x is None:
        rr = np.linspace(0, R1, 4001); xq = np.minimum(rr/a, 1); q = Q0*105/8*(xq**3/3-2*xq**5/5+xq**7/7)
        f = np.concatenate([[0], q[1:]/rr[1:]**2]); s = f/(1-f)
        pot = -(np.sum(s)-np.cumsum(s))*(rr[1]-rr[0])
        d1 = np.hypot(Z-D/2, W); d2 = np.hypot(Z+D/2, W)
        x = np.interp(d1, rr, pot, right=0)
        if start == 'joined':   # filled: add both and dig
            x = x+np.interp(d2, rr, pot, right=0); inside = (W < R1) & (Z < D/2)
            x = np.where(inside, np.minimum(x, -.35), x)
        x = x.ravel()
    wall = np.zeros((nz, nw)); wall[-1, :] = 1; wall[:, -1] = 1; free = np.where(wall.ravel() == 0)[0]; x[wall.ravel() == 1] = 0

    def en(x):
        s = np.hypot(Gz@x, Gw@x); return np.sum(vt*(s-np.log1p(s)))+beta*np.sum(VV*x*x/(x*x+e*e))+b@x
    J0 = en(x)
    for it in range(1500):
        gz, gw = Gz@x, Gw@x; s = np.hypot(gz, gw); A = sp.diags(vt/(1+s))
        K = (Gz.T@A@Gz+Gw.T@A@Gw+sp.diags(2*beta*e*e*VV/(x*x+e*e)**2)).tocsc()
        y = np.zeros(n); y[free] = splu(K[free][:, free]).solve(-b[free])
        # stretch the step while J keeps falling
        d = y-x; t = 1.0; Jb = en(y);
        while t < 60:
            J2 = en(x+2*t*d)
            if J2 < Jb: t *= 2; Jb = J2
            else: break
        x = x+t*d; ch = np.max(np.abs(t*d));
        if ch < 1e-6 and J0-Jb < 1e-10: J0 = Jb; break
        J0 = Jb
    X = x.reshape(nz, nw)
    return J0, X, it, X[0, 0], x


for e in es:
    print(" e %.4f (layer e/E = %.3f, over R1 %.4f)" % (e, e/E, e/E/R1))
    for st, seq in (('joined', ds), ('separate', ds[::-1])):
        for d in seq:
            J, X, it, mid, x = solve(d*2*R1, e, st)
            print("   %-8s D/(R1+R2) %.3f  2J %.5f  xi(midpoint) %.4f  neck %.2f R1  passes %d" % (st, d, 2*J, mid, h*np.sum(X[0] < -e)/R1, it), flush=True)
