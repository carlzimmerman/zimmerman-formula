"""the whole thing played through: N weak pairs left after a sharp picture and as many strong ones, drawn with Newton (0) or the law (1), fitted from B=0.5 with templates from other made-up pairs.
mock.py can|alt seed truth N [ql: the hidden stars' weights in the drawn sky, not told to the fit]"""
from wps1 import *
Bt, N = float(sys.argv[3]), int(sys.argv[4]); ql = float(sys.argv[5]) if len(sys.argv) > 5 else 0.; ex = len(sys.argv) > 6; n = 300000 if ex else 150000   # a 6th word: no draw, the expected counts themselves, for the bias alone
T = [make(k, n, 14, 200) for k in (weak, strong)]; S = [make(k, n, 14, 200, ql) for k in (weak, strong)]; pic = lambda D: sees_ir(D['H']['ang'], D['dG']); fT, fS = [pic(D) for D in T], [pic(D) for D in S]
P = lambda t: [templ(T[0], fT[0], t[0], t[1]+t[2], t[3], t[4], .45)[0], templ(T[1], fT[1], t[0], t[1], t[3], t[4], .45)[0]]
true = [templ(S[k], fS[k], Bt, 1.15 if k == 0 else 1., 1.3, 1.01, .45)[0] for k in (0, 1)]; st = np.array([.25, .15, .15, .2, .03]); pri = np.array([0, 0, .3**-2, .5**-2, 0]); mid = np.array([0, 0, 0, 1., 0]); R = []
for m in range(1 if ex else 10):
    c = [N*p for p in true] if ex else [rng.multinomial(N, p) for p in true]; t = np.array([.5, 1., 0, 1., 1.])
    for it in range(5):
        p = P(t); J = [(a, b) for a, b in ((P(t+np.eye(5)[i]*st), P(t-np.eye(5)[i]*st)) for i in range(5))]; F = np.diag(pri); g = pri*(mid-t)
        for k in (0, 1): j = np.array([(a[k]-b[k])/(2*st[i]) for i, (a, b) in enumerate(J)]); F = F+N*np.einsum('ic,jc,c->ij', j, j, 1/p[k]); g = g+(j*(c[k]-N*p[k])/p[k]).sum(1)
        t = t+np.clip(np.linalg.solve(F, g), -.6, .6)*(1, 1, 1, 1, 1)
        t[1] = max(t[1], .1); t[3] = np.clip(t[3], .02, 4)
    R.append((t[0], np.sqrt(np.linalg.inv(F)[0, 0])))
R = np.array(R)
if ex: print(f'expected counts: {foot} truth {Bt} N {N} ql {ql} seed {sys.argv[2]}: read {R[0, 0]:+.3f}'); sys.exit()
print(f'{foot} truth {Bt} N {N} ql {ql} seed {sys.argv[2]}: read {R[:, 0].mean():+.3f} +- {R[:, 0].std(ddof=1)/len(R)**.5:.3f}, scatter {R[:, 0].std(ddof=1):.3f}, own error {R[:, 1].mean():.3f}')
