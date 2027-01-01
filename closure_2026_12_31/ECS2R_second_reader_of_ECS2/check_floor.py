"""ECS2R check C: the floor of Step 4 in a weak field that only obeys (F4). Field: g = eta + A r^(-1/2) P(t/r, x/r) with a random
smooth P, even in t, so that the slice t = 0 is even (as S_0 must be) while the later slices t = const are not. No field equation is used.
The bending of the slice t = T w(r/T) - c is found from the metric by numbers (high-precision differences) at many points and directions;
the page says: T times bending = mu s^(-2-k) + O(T^(-1/2)) s^(-2-k), for every s >= 2 and every shift c with the slice still at t >= 0."""
import numpy as np, mpmath as mp
mp.mp.dps = 40
rng = np.random.default_rng(7)
k, mu = mp.mpf('0.4'), mp.mpf('0.02')
def wp(s,C0): C = C0 + mu*s**(1-k)/(1-k); return C/mp.sqrt(s**4+C**2)
def winf(C0): return mp.quad(lambda s: wp(s,C0),[2,4,10,100,1e4,mp.inf])
C0 = mp.findroot(lambda c: winf(c)-mp.mpf('0.95'), (1.5,2.5), solver='anderson', tol=1e-18)
def w(s): return mp.quad(lambda z: wp(z,C0),[2,s]) if s < 50 else mp.mpf('0.95') - mp.quad(lambda z: wp(z,C0),[s,10*s,100*s,mp.inf])
print("C_0 = %s ; w(4) = %s ; largest w(s)/s = %.4f" % (mp.nstr(C0,8), mp.nstr(w(mp.mpf(4)),6), max(float(w(mp.mpf(s))/s) for s in (2.2,2.5,3,3.5,4,5,7,10))))
A = [[mp.mpf(float(z)) for z in row] for row in rng.normal(size=(10,5))]
idx = [(i,j) for i in range(4) for j in range(i,4)]
def metric(t,x):
    r = mp.sqrt(sum(c*c for c in x)); n = [c/r for c in x]; z = (t/r)**2
    G = mp.matrix(4,4); G[0,0] = -1
    for i in range(1,4): G[i,i] = 1
    for (i,j),c in zip(idx,A):
        v = mp.mpf('0.3')*(c[0] + c[1]*n[0] + c[2]*n[1]*n[2] + c[3]*z + c[4]*z*n[2])/mp.sqrt(r)
        if i==0 and j>0: v *= t/r                      # even under t -> -t as a whole: K = 0 on t = 0
        G[i,j] += v
        if i!=j: G[j,i] += v
    return G
def bending(T,x,c):
    """div of the unit normal of t = T w(r/T) - c, by central differences of sqrt|g| n^a"""
    def flux(t,xx):
        r = mp.sqrt(sum(q*q for q in xx)); d = wp(r/T,C0); cov = [mp.mpf(1)] + [-d*q/r for q in xx]      # d(t - W)
        G = metric(t,xx); Gi = G**-1; up = [sum(Gi[a,b]*cov[b] for b in range(4)) for a in range(4)]
        nn = mp.sqrt(-sum(up[a]*cov[a] for a in range(4))); sg = mp.sqrt(-mp.det(G)); return [-sg*u/nn for u in up], sg
    r = mp.sqrt(sum(q*q for q in x)); t = T*w(r/T) - c; e = r*mp.mpf(10)**-12; tot = mp.mpf(0)
    for a in range(4):
        p = [t]+list(x); m = [t]+list(x); p[a] += e; m[a] -= e
        tot += (flux(p[0],p[1:])[0][a]-flux(m[0],m[1:])[0][a])/(2*e)
    return tot/flux(t,x)[1]
dirs = [[mp.mpf(float(q)) for q in v/np.linalg.norm(v)] for v in rng.normal(size=(6,3))]
for T in (mp.mpf(10)**4, mp.mpf(10)**6, mp.mpf(10)**8):
    lo, dev = mp.inf, mp.mpf(0)
    for s in (2.001,2.05,2.2,2.6,3.2,4,6,10,30,300):
        s = mp.mpf(s); base = mu*s**(-2-k)
        for d in dirs:
            for c in (mp.mpf(0), T*w(s)/2, T*w(s)*mp.mpf('0.999')):
                v = T*bending(T,[T*s*q for q in d],c)/s**(-2-k); lo = min(lo,v); dev = max(dev,abs(v-mu))
    print("T = %.0e: least T*bending/s^(-2.4) = %+.5f (flat %.2f); largest departure %.5f ; times sqrt(T): %.3f" % (T, lo, mu, dev, dev*mp.sqrt(T)))
