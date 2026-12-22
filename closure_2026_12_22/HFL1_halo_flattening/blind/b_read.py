"""Blind repeat: read the points of Figs. 6 and 7 and the histograms of Fig. B.1 from the images.
usage: b_read.py FIGDIR OUT.json"""
import sys, json, numpy as np
from PIL import Image
D, OUT = sys.argv[1:3]
load = lambda f: np.array(Image.open(f'{D}/{f}').convert('RGB')).astype(int)
XF = [161, 936, 1711]                     # left frames; panel width 775
YF = [53, 775, 1498]; YM = [370, 1092, 1815]; YB = [687, 1409, 2132]
X100 = [439, 1214, 1989]; DX = 461.0      # pixels per decade in r
Y0 = [528, 1251, 1973]; DY = 317.0        # lower panel, pixels per unit
yy, xx = np.mgrid[-10:11, -10:11]
def tmpl(kind):
    d = np.hypot(xx, yy) if kind == 'o' else np.maximum(abs(xx), abs(yy))
    t = np.zeros(d.shape); t[(d <= 8) & (d >= 5.5)] = 1; t[(d < 4.2)] = -1; t[(d > 9.5)] = -0.35
    t[:, 7:14] = 0                        # bar columns carry no information
    return t
def cens(mask, t, y0, y1, x):
    best = (-1e9, 0, 0)
    for xc in range(x-3, x+4):
        for y in range(y0, y1):
            p = mask[y-10:y+11, xc-10:xc+11]
            if p.shape != (21, 21): continue
            s = (p*t).sum()
            if s > best[0]: best = (s, y, xc)
    s, y, xc = best                       # sub-pixel: score weighted mean around the best
    v = np.array([(mask[y+k-10:y+k+11, xc-10:xc+11]*t).sum() for k in (-1, 0, 1)])
    c = v[0]-2*v[1]+v[2]; return y + (0.5*(v[0]-v[2])/c if c else 0), xc, s
out = {}
for col, f, C, FT, kind, labs in (('red', 'fig-000.png', (214, 82, 68), None, 'o', ['10.0', '10.5', '11.0']),
                              ('blue', 'fig-002.png', (89, 119, 227), None, 's', ['9.5', '10.0', '10.5'])):
    im = load(f); t = tmpl(kind)
    mask = (abs(im-np.array(C)).max(2) < 30).astype(float)
    # pale points: every coloured pixel, used only for the round signal outside the fit range
    sat = im.max(2)-im.min(2); pale = (sat > 40).astype(float)
    for i in range(3):
        for j in range(3):
            # right edge of the grey zone
            row = im[YB[i]-14, XF[j]+20:XF[j]+770].sum(1)
            g = im[YB[i]-14, XF[j]+20:XF[j]+770]; g = np.where((abs(g-242).max(1) < 2))[0]; g = XF[j]+20+g.max()
            r200 = 10**(2+(g+1-X100[j])/DX)
            pts = []
            for k in range(26):
                r = 20*10**(0.0740896*(k+0.5)); x = int(round(X100[j]+DX*np.log10(r/100)))
                if x < XF[j]+12 or x > XF[j]+765: continue
                infit = (r > 40) and (r < r200)
                m = mask if infit else pale
                yu, xu, su = cens(m, t, YF[i]+6, YM[i]-6, x)
                if col == 'red': ds = 10**(2-(yu-(100+[0, 723, 1446][i]))/158.6)
                else: ds = 10**(1-(yu-(190+[0, 723, 1446][i]))/138.0)*1.0
                q = dict(r=r, dS=ds, su=su, infit=bool(infit), xpix=xu)
                if infit:
                    yl, xl, sl = cens(mask, t, YM[i]-8, YB[i]+8, x)
                    # caps: rows coloured at +-4..6 and not at +-10..12
                    lo, hi = YM[i]+3, YB[i]-3
                    cap = [y for y in range(lo, hi) if abs(y-yl) > 9
                           and mask[y, xl-7:xl+8].mean() > .92 and mask[y, xl-12:xl-9].sum() == 0 and mask[y, xl+10:xl+13].sum() == 0]
                    up = [y for y in cap if y < yl]; dn = [y for y in cap if y > yl]
                    u = yl-np.mean(up) if up else None; d = np.mean(dn)-yl if dn else None
                    if sl < 40:           # marker outside the frame: use a lower cap if one is visible
                        yl = None
                        cap = [y for y in range(lo, hi) if mask[y, x-7:x+8].mean() > .9 and mask[y, x-12:x-9].sum() == 0 and mask[y, x+10:x+13].sum() == 0]
                        q.update(y=None, capy=(Y0[i]-np.mean(cap))/DY if cap else None, sl=sl); pts.append(q); continue
                    q.update(y=(Y0[i]-yl)/DY, eu=u and u/DY, ed=d and d/DY, sl=sl)
                pts.append(q)
            es = [e for p in pts if p['infit'] and p['y'] is not None for e in (p['eu'], p['ed']) if e]
            out[f'{col}|{i}|{labs[j]}'] = dict(r200=r200, err=float(np.median(es)), pts=pts)
            for p in pts:
                if p['infit'] and p['y'] is None and p['capy'] is not None: p['y'] = p['capy']+float(np.median(es)); p['eu'] = p['ed'] = None
            print(f"{col} z{i} {labs[j]} r200={r200:.1f} err(median)={np.median(es):.4f}")
            for p in pts:
                if p['infit']: print('   r=%.1f dS=%.2f (%.0f) y=%s +%s -%s (score %.0f)' % (p['r'], p['dS'], p['su'], *[('%.3f' % v if v is not None else 'cut') for v in (p['y'], p.get('eu'), p.get('ed'))], p['sl']))
# histograms
im = load('b1-000.png'); H = {}
for i, x0 in enumerate((131, 906, 1681)):
    for col, C in (('red', (214, 82, 68)), ('blue', (89, 119, 227))):
        m = abs(im-np.array(C)).max(2) < 40
        if col == 'blue' and i == 0:      # legend box is laid over the bars
            h = im[..., 2]-im[..., 0]; m = m | ((h > 12) & (h < 60) & (im[..., 0] > 200))
        xs = np.arange(x0+3, x0+773); top = []
        for x in xs:
            c = m[597:913, x]
            ys = np.where(c)[0]; top.append(597+ys.min() if len(ys) else 915)
        top = np.array(top)
        st = 775/34.; e = x0-1.0+st*np.arange(35); c = e[:-1]+st/2     # bins read off the strokes
        n = np.array([(912.5-np.median(top[(xs > a-5) & (xs < a+5)]))/8.2 for a in c]).clip(0)*1e4
        ed = 8.5+3.5*(e-x0)/775; H[f'{col}|{i}'] = dict(edges=ed.tolist(), n=n.tolist())
        tot = lambda a, b: sum(nn*max(0, min(b, hi)-max(a, lo))/(hi-lo) for nn, lo, hi in zip(n, ed[:-1], ed[1:]))
        print(col, i, 'counts', [int(tot(a, a+.5)) for a in ((10, 10.5, 11) if col == 'red' else (9.5, 10, 10.5))])
json.dump(dict(panels=out, hist=H), open(OUT, 'w'))
