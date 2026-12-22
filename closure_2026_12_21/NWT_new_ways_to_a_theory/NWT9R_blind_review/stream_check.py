"""Streaming growth at 60 digits, to test the lane's double-precision numbers at 1.5 x the clock's speed."""
import mpmath as mp
mp.mp.dps = 60
def rate(l, w, pb, pc, k, vb, vc):
    c = 2 + 3*l
    def det(s):
        B, D = s + 1j*k*vb, s + 1j*k*vc
        return mp.det(mp.matrix([[6*c*s*s + 4*k*k, -2*c*k*s, 4*k*k, 0, 0, 0, 0], [2*c*k*s, -2*l*k*k + pb + pc, 0, 0, 0, pb*B, pc*D],
            [4*k*k, 0, 0, 4*k*k, 0, pb*k, pc*k], [0, 0, 4*k*k, -4*k*k, -4*k*k, 0, -pc*k], [0, 0, 0, -4*k*k, 4*w*k*k, 0, 0],
            [0, -pb*B, pb*k, 0, 0, -pb*B*B, 0], [0, -pc*D, pc*k, -pc*k, 0, 0, -pc*D*D]]))
    n = 6; X = [mp.mpf(j - 3)*k*mp.sqrt(l) for j in range(n + 1)]; V = mp.matrix(n + 1, n + 1)
    for i in range(n + 1):
        for j in range(n + 1): V[i, j] = X[i]**j
    co = mp.lu_solve(V, mp.matrix([det(x) for x in X])); co = [co[j] for j in range(n, -1, -1)]
    return max(mp.re(r) for r in mp.polyroots(co, maxsteps=500, extraprec=400))
fb = mp.mpf(1)/mp.mpf('6.41'); l = mp.mpf('1e-3')
for w in (1, 10):
    v = mp.sqrt(l/(w*(2 + 3*l))); b = mp.sqrt(1 + w*fb)/2
    for nm in ('baryons', 'cold'):
        print(w, nm, [[mp.nstr(rate(l, w, fb, 1 - fb, mp.mpf(k), x*v*(nm == 'baryons'), x*v*(nm == 'cold'))/b, 4) for k in (1e3, 1e4, 1e5)] for x in (0, mp.mpf('.5'), 1, mp.mpf('1.5'))])
