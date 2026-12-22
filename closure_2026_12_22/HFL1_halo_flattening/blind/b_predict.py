"""Predictions, brackets, words, P2. usage: b_predict.py read.json fit.json WANGPAGE.png OUT.json"""
import sys, json, numpy as np, b_law as L
from PIL import Image
from scipy.interpolate import RectBivariateSpline, PchipInterpolator
from b_nfw import Z
H = json.load(open(sys.argv[1]))['hist']; FIT = json.load(open(sys.argv[2])); h = .67
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
GMK = 6.6743e-11*1.98841e30/(3.0856776e19)**2        # G Msun/kpc^2 in m/s^2
X = np.exp(np.linspace(np.log(.4), np.log(1500), 60)); ET = np.linspace(np.log(1e-3), np.log(3e4), 24)
_t = {}
def table(kind, law, ext=0., out=1., gas=0., gl=2., name=None):
    k = (name or kind, law, ext, out, gas, gl)
    if k not in _t:
        r0, r2 = L.light(kind, out, gas, gl); a, b = [], []
        for e in ET:
            p, q = (r0, r2) if law == 'R' else L.solve(r0, r2, np.exp(e), law, ext)
            q = L.project(p, q, X); a.append(q[2]*X**2); b.append(q[1]*X)
            if law == 'R': a, b = a*len(ET), b*len(ET); break
        _t[k] = [RectBivariateSpline(ET, np.log(X), np.array(v)) for v in (a, b)]
    return _t[k]
def ev(tb, M, Rc, a0, R):                              # A and DeltaSigma in Msun/pc^2 per unit eps, R physical kpc
    e = np.log(GMK*M/Rc**2/a0); lx = np.log(R/Rc); u = M/Rc**2/1e6
    return tb[0](e, lx, grid=False)/np.exp(2*lx)*u, tb[1](e, lx, grid=False)/np.exp(lx)*u
K21 = {'red': [(.14, .63, 2.1, 10.2, .15), (.10, .63, 1.9, 10.3, .17), (.10, .67, 2.0, 10.5, .19)],
       'blue': [(.17, .62, 5.4, 10.6, .17), (.18, .39, 5.3, 10.6, .17), (.16, .27, 4.9, 10.7, .17)]}
def size(col, i, lm, which):
    if which == 'K':
        a, b, rp, mp, sg = K21[col][i]; m = 10**(lm-mp); return np.log10(rp*m**a*(.5*(1+m**6))**((b-a)/6)), sg
    w = (Z[i]-.25)/.5; c = [(.60, .75, .10), (.42, .71, .11)] if col == 'red' else [(.86, .25, .16), (.78, .22, .16)]
    a, b, sg = [(1-w)*p+w*q for p, q in zip(*c)]; return a+b*(lm-np.log10(5e10)), sg
def shapes(col, mean=.68):
    if col == 'red': q = np.linspace(.03, .999, 60); w = np.exp(-.5*((q-mean)/.18)**2)
    else: ci = (np.arange(60)+.5)/60; q = np.sqrt(ci**2+.04*(1-ci**2)); w = np.ones(60)
    if col == 'blue' and mean != .68: return None
    e = (1-q)/(1+q); k = (e >= .05) & (e <= .95); q, e, w = q[k], e[k], w[k]/w[k].sum()
    j = np.array([[q[a:a+6], e[a:a+6], w[a:a+6]] for a in range(0, len(q), 6)], dtype=object)
    Q = np.array([(np.array(a, float)*np.array(c, float)).sum()/np.array(c, float).sum() for a, b, c in j]); W = np.array([np.array(c, float).sum() for a, b, c in j])
    E = (1-Q)/(1+Q); lin = np.interp(E, [0, .0526, .19, .4286, .67], [1, 1, .982, .872, .74])   # step beyond linear, b_full2d.py
    return Q, W, E/(1-E**2)*lin*E, (W*E*E).sum()
# Wang et al. 2021 Fig. 4, red solid curves
im = np.array(Image.open(sys.argv[3]).convert('RGB')).astype(int); f = im.shape[1]/1688.
rd = (im[..., 0] > 200) & (im[..., 1] < 90) & (im[..., 2] < 90)
W21 = []
for x0, up, r2, lo in ((298, 1, 758.0, 11.4), (626, 1, 459.08, 11.1), (954, 1, 288.16, 10.8), (298, 0, 214.8, 10.5), (626, 0, 173.18, 10.2), (954, 0, 121.1, 9.0)):
    ax = lambda c: 10**((c/f-(x0+328))/121.3)*r2
    ya, yb = (384, 577) if (up and x0 == 298) else (270, 577) if up else (582, 886)
    pr = []
    for c in range(int((x0+4)*f), int((x0+324)*f)):
        if up and x0 == 298 and c/f < 428: ya = 272
        elif up and x0 == 298: ya = 384
        yr = np.where(rd[int(ya*f):int(yb*f), c])[0]
        if len(yr) and np.ptp(yr) < 25: y = (yr.mean()+int(ya*f))/f; pr.append((ax(c), 10-(y-268)/52.2 if up else 9-(y-590)/56.6))
    pr = np.array(pr); p = PchipInterpolator(np.log(pr[::6, 0]), pr[::6, 1]*np.log(10)); a, b = np.log(pr[0, 0]), np.log(pr[::6, 0][-1])
    g = np.exp(np.linspace(np.log(1e-3), b, 4000)); Sg = np.exp(p(np.clip(np.log(g), a, b))); cm = np.concatenate([[0], np.cumsum(np.diff(g)*np.pi*(g[1:]*Sg[1:]+g[:-1]*Sg[:-1]))])
    dp = p.derivative()
    def mdS(R, p=p, dp=dp, a=a, b=b): l = np.log(R); return np.where((l > a) & (l < b), -np.exp(p(np.clip(l, a, b)))*dp(np.clip(l, a, b))/R, 0)
    W21.append((lo, mdS, np.interp(cm[-1]/2, cm, g))); print(f'Wang21 bin {lo}: half-mass radius {W21[-1][2]:.1f} kpc, reaches {np.exp(b):.0f} kpc, log mass {np.log10(cm[-1]):.2f}')
W21 = W21[::-1]
GAS = [1.3, .65, .33]
def profile(col, i, j, law, foot, sm=1., n=None, ds=0., sz='K', out=1., qm=.68, dm=0., ext=0., gl=2., gas=None):
    """r (f - f45) DeltaSigma of the law in the units of the plot, and its round DeltaSigma in h Msun/pc^2, at the fit radii"""
    v = FIT[f'{col}|{i}|{j}']; R = np.array(v['r'])/h; lo = {'red': 10, 'blue': 9.5}[col]+.5*j
    hh = H[f'{col}|{i}']; e = np.array(hh['edges']); w = np.array([nn*max(0, min(b, lo+.5)-max(a, lo)) for nn, a, b in zip(hh['n'], e[:-1], e[1:])])
    cen = np.array([(min(b, lo+.5)+max(a, lo))/2 for a, b in zip(e[:-1], e[1:])]); k = w > 0; w = w[k]/w[k].sum(); cen = cen[k]
    Q, Wq, Eq, e2 = shapes(col, qm); a0 = A0[foot]; P = 0; D = 0
    gs = (GAS[j] if gas is None else gas) if col == 'blue' else 0.; kind = n or (4 if col == 'red' else 1)
    for wm, lm in zip(w, cen):
        M = 10**(lm+dm)*sm
        if kind == 'W':
            lo_, fn, rh = [t for t in W21 if t[0] <= lm][-1]; tb = table(fn, law, ext, out, name='W%.1f' % lo_)
            a, d = ev(tb, M, 1., a0, R); P = P+wm*a*(Wq*Eq).sum()/e2/4; D = D+wm*d; continue
        tb = table(kind, law, ext, out, gs, gl); lr, sg = size(col, i, lm, sz)
        for t, wt in zip((-1.7320508, 0, 1.7320508), (1/6, 2/3, 1/6)):
            for q, wq, eq in zip(Q, Wq, Eq):
                a, d = ev(tb, M, 10**(lr+ds+t*sg)*np.sqrt(q), a0, R); P = P+wm*wt*wq*a*eq/e2/4; D = D+wm*wt*wq*d
    return P*R/1000, D/h
def fval(col, i, j, law, foot, **k):
    t = np.array(FIT[f'{col}|{i}|{j}']['t']); return (t*profile(col, i, j, law, foot, **k)[0]).sum()/(t*t).sum()
def brackets(col):
    b = [('mass', [dict(sm=1.7)], [dict(sm=.8)])]
    b.append(('light', [dict(n=6), dict(n='W')], [dict(n=2.5)]) if col == 'red' else ('gas', [dict(gl=3.)], [dict(gas=0.)]))
    b += [('size', [dict(ds=.1), dict(sz='V')], [dict(ds=-.1)]), ('outer', [dict(out=1.5)], [dict(out=.7)])]
    if col == 'red': b.append(('q', [dict(qm=.60)], [dict(qm=.75)]))
    b += [('bin', [dict(dm=.1)], [dict(dm=-.1)]), ('ext', [], [dict(ext=.03)])]
    return b
def main():
    out = {}; LAB = {'red': ['10.0-10.5', '10.5-11.0', '11.0-11.5'], 'blue': ['9.5-10.0', '10.0-10.5', '10.5-11.0']}
    for col in ('red', 'blue'):
        groups = [(LAB[col][j], [(i, j) for i in range(3)]) for j in range(3)]+[('all', [(i, j) for i in range(3) for j in range(3)])]
        if col == 'blue': groups.append(('z>=0.4', [(i, j) for i in (1, 2) for j in range(3)]))
        for law in 'AQR':
            for foot in A0:
                if law == 'R' and foot == 'alt': continue      # baryons only: no a0 in it
                g = lambda **k: np.array([[fval(col, i, j, law, foot, **k) for j in range(3)] for i in range(3)])
                base = g(); var = {}
                for nm, up, dn in brackets(col):
                    if law == 'R' and nm == 'ext': continue
                    var[nm] = ([(str(k), g(**k)) for k in up], [(str(k), g(**k)) for k in dn])
                for lab, cells in groups:
                    w = np.array([FIT[f'{col}|{i}|{j}']['ep']**-2 for i, j in cells]); fo = np.array([FIT[f'{col}|{i}|{j}']['fp'] for i, j in cells])
                    mean = lambda a: (w*np.array([a[c] for c in cells])).sum()/w.sum()
                    o, e = (w*fo).sum()/w.sum(), w.sum()**-.5; b = mean(base); u2 = d2 = 0; det = []
                    for nm, (up, dn) in var.items():
                        ups = [np.log10(mean(a)/b) for _, a in up]; dns = [np.log10(mean(a)/b) for _, a in dn]; al = ups+dns
                        u, d = max(al+[0]), min(al+[0]); u2 += u*u; d2 += d*d; det.append(nm+' '+'/'.join('%.2f' % 10**a for a in al))
                    hi, lo = b*10**np.sqrt(u2), b*10**-np.sqrt(d2)
                    n = (o-hi)/e; m = (lo-o)/e
                    wd = 'SHORT' if n >= 3 else 'SHORT, FRAGILE' if n > 2 else 'TOO FLAT' if m >= 3 else 'TOO FLAT, FRAGILE' if m > 2 else 'ENOUGH'
                    out[f'{col}|{lab}|{law}|{foot}'] = dict(obs=o, e=e, f=b, lo=lo, hi=hi, word=wd, n=n)
                    print(f"{col:4s} {lab:9s} {dict(A='FLAT-A',Q='FLAT-Q',R='ROUND')[law]} {foot if law!='R' else 'either':9s} obs {o:+.3f}+-{e:.3f} law {b:.4f} [{lo:.4f}, {hi:.4f}]  (obs-hi)/e {n:+.1f}  {wd}   | "+'; '.join(det), flush=True)
    # shape with radius, and P2
    for j in range(3):
        for law in 'AQ':
            for foot in A0:
                c = {}
                for nm in ('law', 'T'):
                    a = [];
                    for i in range(3):
                        v = FIT[f'red|{i}|{j}']; k = np.array([y is not None for y in v['y']]); y = np.array([y for y in v['y'] if y is not None])
                        m = (profile('red', i, j, law, foot)[0] if nm == 'law' else np.array(v['t']))[k]; a.append((m/v['e'], y/v['e']))
                    m = np.concatenate([p for p, _ in a]); y = np.concatenate([p for _, p in a]); s = (m*y).sum()/(m*m).sum(); c[nm] = (((y-s*m)**2).sum(), s)
                dc = c['T'][0]-c['law'][0]; print(f"shape {LAB['red'][j]} FLAT-{law} {foot}: chi2 law {c['law'][0]:.1f} (height x{c['law'][1]:.2f}) template {c['T'][0]:.1f}: ", 'FALLS LIKE THE LAW' if dc >= 4 else 'FLATTER IN RADIUS THAN THE LAW' if dc <= -4 else 'NOT SETTLED')
    for j in range(3):
        for law in 'AQR':
            for foot in A0:
                for sm in (1., 1.7):
                    F, E, note = [], [], []
                    for i in range(3):
                        v = FIT[f'red|{i}|{j}']; r = np.array(v['r']); pl, _ = profile('red', i, j, law, foot, sm=sm); _, D = profile('red', i, j, 'Q' if law == 'R' else law, foot, sm=sm)
                        k = np.isin(np.round(v['rall'], 3), np.round(r, 3)); rest = np.array(v['Dall'])[k]-D
                        note.append((rest/np.array(v['Dall'])[k]).mean())
                        if (rest <= 0).any(): F.append(np.nan); E.append(np.inf); continue
                        gam = -np.polyfit(np.log(r), np.log(rest), 1)[0]; amp = np.exp(np.polyval(np.polyfit(np.log(r), np.log(rest), 1), np.log(r)))
                        tx = amp*(4+gam-12/(4-gam))/4*r/1000; t = np.array(v['t'])
                        full = all(y is not None for y in v['y'])
                        y = np.array(v['y'], float) if full else v['fp']*t           # bin with markers off the plot: use the printed ratio
                        F.append((tx*(y-pl)).sum()/(tx*tx).sum()); E.append(v['e']/np.sqrt((tx*tx).sum()))
                    F, E = np.array(F), np.array(E); w = E**-2.
                    if not w.sum(): print('P2', LAB['red'][j], law, foot, sm, 'nothing left'); continue
                    fx = np.nansum(w*np.nan_to_num(F))/w.sum(); ex = w.sum()**-.5
                    wd = 'TOO FLAT' if fx-1 >= 3*ex else 'ROUND' if .3-fx >= 3*ex else 'SATELLITE-LIKE' if (.3-2*ex <= fx <= 1+2*ex) else 'NOT SETTLED'
                    out[f'P2|{j}|{law}|{foot}|{sm}'] = dict(fx=fx, ex=ex, word=wd)
                    print(f"P2 {LAB['red'][j]} {dict(A='FLAT-A',Q='FLAT-Q',R='ROUND')[law]} {foot:9s} stars x{sm}: f_x {fx:+.3f} +- {ex:.3f} {wd}  per z {np.round(F,2)} rest share {np.round(note,2)}", flush=True)
    json.dump(out, open(sys.argv[4], 'w'))
if __name__ == '__main__': main()
