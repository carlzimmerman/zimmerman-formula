"""rows on the first table: kind of picture, strong pairs per weak pair, how freely orbit shapes may change, how many hidden stars, fainter and farther pairs. run2.py can|alt seed G n dmax"""
import sys; G, DM = int(sys.argv[3]), int(sys.argv[5]); a_ = sys.argv; sys.argv = [a_[0], a_[1], a_[2]]
from wps1 import *
import wps1; sys.argv = a_
n = int(sys.argv[4])
sharp = wps1.sees_ir
def speckle(ang, dG): return .8*dG < np.interp(ang, [.05, .1, .2, .5, 1.2], [1., 3., 4.5, 5.5, 6.])*(ang > .05)*(ang < 1.2)   # red light, 4 to 8 m telescope
def blunt(ang, dG): return .5*dG < np.interp(ang, [.15, .3, .6, 1., 2.], [1., 3., 5., 6., 7.])*(ang > .15)                  # infrared, small telescope with adaptive optics
def need(e): N = np.unique(np.geomspace(30, 30000, 200).astype(int)); t = np.array([e(k) for k in N]); return [int(N[t < x][0]) for x in (1/3, .2)]
print(f'{foot}: weak pairs LEFT AFTER CLEANING needed for an error of 0.33 / 0.20 (other companions than told not added here)')
for _ in (0,):
    Dw, Ds = make(weak, n, G, DM), make(strong, n, G, DM); nw, ns = [(q & (faint < G) & (C['d'] < DM)).sum() for q in (weak, strong)]
    for name, pic, rv in (('Gaia alone', None, None), ('sharp picture', sharp, None), ('speckle', speckle, None), ('blunt picture', blunt, None), ('sharp + 5 visits/3 yr, 10 m/s', sharp, (.01, 5, 3)), ('all found', 'all', None)):
        def fol(D):
            if pic == 'all': return np.ones(n, bool)
            f = np.zeros(n, bool) if pic is None else pic(D['H']['ang'], D['dG'])
            return f | follow(D, *rv, 0) if rv else f
        fw, fs = fol(Dw), fol(Ds); T = lambda fr, x: templ(Dw, x, 0, 1, 1, 1, fr)[1]; r = {}
        for k, kw in (('main', {}), ('3 strong a weak', dict(ratio=3)), ('shapes free', dict(sdal=1.)), ('shapes same', dict(sdal=.05)), ('hidden 0.30', dict(fr=.3)), ('hidden 0.60', dict(fr=.6))): r[k] = need(forecast(Dw, Ds, fw, fs, None, None, **kw)[0])
        h0, h1 = T(.45, np.zeros(n, bool)), T(.45, fw); lost = 1-(1-h0)/(1-h1)
        print(f'G<{G} d<{DM} ({nw} weak, {ns} strong on the list) {name:30s} hidden left {h1:.3f}, pairs lost to cleaning {lost:.2f} | '+'; '.join(f'{k} {v[0]}/{v[1]}' for k, v in r.items()), flush=True)
