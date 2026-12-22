"""HFL3 blind repeat, FLAT-A and ROUND. usage: v_predict.py HFL1_BLIND_DIR WANGPAGE.png OUT.json
The l=2 signal is linear in the outer factor, so each case is solved for factor 1 and for a ramp to 0, and joined exactly:
f(F) = f(ramp to 0) + F (f(1) - f(ramp to 0)). v_checks.py tests that against direct solves."""
import sys, json, os, numpy as np
D, IMG, OUT = sys.argv[1:4]; sys.path.insert(0, D)
FJ = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'F.json')))
sys.argv = ['b_predict.py', D+'/b_read.json', D+'/b_fit.json', IMG, OUT]
import b_law as L, b_predict as P
_old = L.light
RH = {id(t[1]): t[2] for t in P.W21}                     # the Wang profiles are tabulated in kpc, not in half-light radii
MUT = [False]
def ramp(x, F, a, b): return 1+(F-1)*np.clip(np.log(x/a)/np.log(b/a), 0, 1)
def light(kind, out=1.0, gas=0., gl=2.):
    if not isinstance(out, tuple): return _old(kind, out, gas, gl)
    r0, r2 = _old(kind, 1., gas, gl); w = ramp(L.x/RH.get(id(kind), 1.), *out)
    return (r0*w if MUT[0] else r0), r2*w
L.light = light
COL = ['10.0-10.5', '10.5-11.0', '11.0-11.5']; CELL = [(i, j) for i in range(3) for j in range(3)]
W = np.array([[P.FIT[f'red|{i}|{j}']['ep']**-2 for j in range(3)] for i in range(3)]); FO = np.array([[P.FIT[f'red|{i}|{j}']['fp'] for j in range(3)] for i in range(3)])
F0, FL, FH = [np.array([FJ[c][k] for c in COL]) for k in ('F', 'lo', 'hi')]
R1, R2 = (0., 1.5, 6.), (0., 1., 4.)
VAR = dict(mass=[dict(sm=1.7), dict(sm=.8)], light=[dict(n=6), dict(n='W'), dict(n=2.5)], size=[dict(ds=.1), dict(sz='V'), dict(ds=-.1)], q=[dict(qm=.6), dict(qm=.75)], bin=[dict(dm=.1), dict(dm=-.1)])
def cells(law, foot, **k): return np.array([[P.fval('red', i, j, law, foot, **k) for j in range(3)] for i in range(3)])
def word(o, e, f, lo, hi):
    a, b = (o-hi)/e, (lo-o)/e
    return 'ON THE NUMBER' if abs(o-f) < 2*e else 'SHORT' if a >= 3 else 'SHORT, FRAGILE' if a >= 2 else 'TOO FLAT' if b >= 3 else 'TOO FLAT, FRAGILE' if b >= 2 else 'WITHIN THE BRACKETS'
def main():
    RAW, RES = {}, {}
    for law in 'AR':
        for foot in P.A0:
            if law == 'R' and foot == 'alt': continue            # no a0 in it
            r = {'base': [cells(law, foot, out=o) for o in (1., R1, R2)]}
            for nm, ks in VAR.items():
                for k in ks: r[nm+str(k)] = [cells(law, foot, out=o, **k) for o in (1., R1)]
            RAW[law+foot] = {k: [a.tolist() for a in v] for k, v in r.items()}
            print('solved', law, foot, flush=True)
    json.dump(RAW, open(OUT, 'w'))
    for l, r in RAW.items(): report(l, r)
def join(v, F, m=1): a = [np.array(q) for q in v]; return a[m]+F*(a[0]-a[m])
def score(r, sel, F=F0, lo_=FL, hi_=FH, skip=(), drop=()):
    w = W.copy()
    for c in drop: w[c] = 0
    w = w[:, sel]; mean = lambda a: (w*a[:, sel]).sum()/w.sum(); o, e = mean(FO), w.sum()**-.5
    f = mean(join(r['base'], F)); g = {'F': [mean(join(r['base'], hi_)), mean(join(r['base'], lo_))], 'ramp': [mean(join(r['base'], F, 2))]}
    for nm in VAR: g[nm] = [mean(join(v, F)) for k, v in r.items() if k.startswith(nm+'{')]
    u = d = 0; det = []
    for nm, v in g.items():
        l = np.log(np.array(v)/f)
        if nm not in skip: u += max(l.max(), 0)**2; d += min(l.min(), 0)**2
        det.append(nm+' '+'/'.join('%.2f' % np.exp(t) for t in l))
    hi, lo = f*np.exp(u**.5), f*np.exp(-d**.5)
    return dict(o=o, e=e, f=f, lo=lo, hi=hi, mid=(o-f)/e, edge=(o-hi)/e, word=word(o, e, f, lo, hi), det='; '.join(det), one=mean(np.array(r['base'][0])))
SEL = [(COL[0], [0]), (COL[1], [1]), (COL[2], [2]), ('all red', [0, 1, 2])]
def show(l, lab, s, det=True): print(f"{l:11s} {lab:9s} obs {s['o']:.3f}+-{s['e']:.3f} f {s['f']:.4f} [{s['lo']:.4f}, {s['hi']:.4f}] mid {s['mid']:+.2f} edge {s['edge']:+.2f} {s['word']}"+(f" (F=1: {s['one']:.4f}) | {s['det']}" if det else ''))
def report(l, r):
    for lab, sel in SEL: show(l, lab, score(r, sel))
if __name__ == '__main__': main()
