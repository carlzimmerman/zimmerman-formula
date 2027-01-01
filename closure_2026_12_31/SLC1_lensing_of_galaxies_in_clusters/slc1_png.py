#!/usr/bin/env python3
"""SLC1: the measured points of Wang et al. 2024 (DECaLS, arXiv:2305.13694, figure 2 and the figure of the light and heavy halves in the appendix), read from the published pictures (720 x 540 dots); there is no table of them.
Each point is a black disc on an upright bar with caps: the bar's ends give value and error. Also the points of Li et al. 2016 (arXiv:1507.01464, figure 2) and Niemiec et al. 2017 (arXiv:1703.03348, figure 6) from the drawn lines of their pdf figures.
python3 -I slc1_png.py     adds C, L, N to points.json
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os
import numpy as np, fitz
import matplotlib.image as mi
HERE = os.path.dirname(os.path.abspath(__file__)); SRC = os.path.join(HERE, "..", "..", "_external_data", "slc1", "papers")
def grp(v):
    g = [[v[0]]]
    for q in v[1:]:
        if q-g[-1][-1] <= 1: g[-1].append(q)
        else: g.append([q])
    return [float(np.mean(q)) for q in g]
def picture(f, dx):
    """dx: value between two long ticks of the lower axis. Returns [R, DS, error, distance of the disc's middle from the bar's middle in units of DS]"""
    a = mi.imread(os.path.join(SRC, "2305.13694/src/pngs", f))[..., :3]; d = a.max(2) < .35; H, W = d.shape; fx = [i for i in range(W) if d[:, i].sum() > .6*H]; fy = [i for i in range(H) if d[i].sum() > .6*W]; x0, y0, y1 = fx[0], fy[0], fy[-1]
    tx = grp([i for i in range(W) if d[y1+3:y1+8, i].all()]); ty = grp([i for i in range(H) if d[i, x0-7:x0-2].all()]); px = np.polyfit(tx, np.arange(len(tx))*dx, 1); py = np.polyfit(ty, 100-25.*np.arange(len(ty)), 1)
    assert abs(np.polyval(px, tx)-np.arange(len(tx))*dx).max() < .002 and abs(np.polyval(py, ty)-(100-25.*np.arange(len(ty)))).max() < .3
    # match a drawn point (bar 4 dots wide, caps 16 wide, disc of 8.5 dots) at each place; coloured dots of the curves drawn over it are left out of the count
    sat = a.max(2)-a.min(2) > .22; v = np.where(d, 1., np.where(sat, 0., -2.)); v[:y0+2] = v[y1-1:] = 0; v[:, :fx[1]+2] = v[:, fx[-2]-1:] = 0; yy, xx = np.mgrid[0:H, 0:W]; P = []
    R0, dR = (.045, .0297) if dx < .3 else (.049, .0857)
    _d.clear()
    for k in range(int((.62 if dx > .3 else .30)/dR)):
        xe = (R0+k*dR-px[1])/px[0]; best = None
        for x in np.arange(round(xe)-3, round(xe)+3.5, .5):
            bar = v[:, int(round(x-1.5)):int(round(x-1.5))+4]; col = np.r_[0, np.cumsum(bar.sum(1))]; cap = np.r_[0, np.cumsum(v[:, int(round(x-7.5)):int(round(x-7.5))+16].sum(1))]
            for half in np.arange(4, 110, .5):
                for y in DISC(v, x, y0, y1):
                    t, u = y-half, y+half; t0, u0 = int(round(t)), int(round(u))
                    if t0 < y0+2 or u0 > y1-2: continue
                    S = (col[u0]-col[t0])+(cap[t0+1]-cap[t0-1])+(cap[u0+1]-cap[u0-1])-1.5*max(col[t0-2]-col[t0-6], 0)-1.5*max(col[u0+6]-col[u0+2], 0)
                    if best is None or S > best[0]: best = (S, x, y, half)
        S, x, y, half = best; P.append([float(np.polyval(px, x)), float(np.polyval(py, y)), float(abs(py[0])*half), float(S)])
    return P
_d = {}
def DISC(v, x, y0, y1):
    """rows where a dark disc of radius 8.5 sits at column x, best few"""
    k = (id(v), x)
    if k not in _d:
        o = []; n = 9; q = np.mgrid[-n:n+1, -n:n+1]; M = (q[0]**2+q[1]**2) <= 72; xi = int(round(x))
        for y in range(y0+n+1, y1-n-1): w = v[y-n:y+n+1, xi-n:xi+n+1]; o.append((float((w*M).sum()), y))
        o.sort(reverse=True); _d[k] = [y for s, y in o[:3]]
    return _d[k]
RED, BLACK = (1., 0., 0.), (0., 0., 0.)
def page(f): d = fitz.open(os.path.join(SRC, f)); return d[0].get_drawings()
def li():
    """Li et al. 2016, figure 2: three frames one above the other; R in Mpc/h, DS in h Msun/pc^2, both as at the galaxy. Upright red lines are the errors"""
    D = page("1507.01464/src/fig2.pdf"); near = lambda c, z: c is not None and max(abs(a-b) for a, b in zip(c, z)) < .02; bars = [q["rect"] for q in D if near(q["color"], RED) and q["fill"] is None and len(q["items"]) == 1 and abs(q["rect"].width) < .01 and q["rect"].height > 1]
    tk = [q["rect"] for q in D if near(q["color"], BLACK) and q["fill"] is not None and len(q["items"]) == 1]; fr = sorted({(round(q["rect"].x0, 1), round(q["rect"].y0, 1), round(q["rect"].x1, 1), round(q["rect"].y1, 1)) for q in D if q["fill"] is not None and near(q["fill"], (1., 1., 1.)) and q["rect"].height > 100 and q["rect"].width > 100 and q["rect"].height < 300}, key=lambda r: r[1]); out = {}
    for name, r in zip(("0.1-0.3", "0.3-0.6", "0.6-0.9"), fr):
        X = sorted({round(q.x0, 1) for q in tk if abs(q.width) < .01 and abs(q.height-4) < .1 and (abs(q.y1-r[3]) < .6) and q.x0 > r[0]+2 and q.x0 < r[2]+.5}); Y = sorted({round(q.y0, 1) for q in tk if abs(q.height) < .01 and abs(q.width-4) < .1 and abs(q.x0-r[0]) < .6 and r[1]-.6 < q.y0 < r[3]+.6}, reverse=True)
        n = len(X); first = 1.4-.2*(n-1); a = np.polyfit(X, first+.2*np.arange(n), 1); b = np.polyfit(Y, -40+20.*np.arange(len(Y)), 1); assert len(Y) == 8 and abs(np.polyval(a, X)-first-.2*np.arange(n)).max() < .003, (X, Y)
        out[name] = sorted([float(np.polyval(a, q.x0)), float(np.polyval(b, (q.y0+q.y1)/2)), float(abs(b[0])*q.height/2)] for q in bars if r[1]-3 < (q.y0+q.y1)/2 < r[3]+3)
    return out
def niemiec():
    """Niemiec et al. 2017, figure 6: two rows (0.1 to 0.55 and 0.55 to 1 Mpc/h) of three frames (star mass); comoving Mpc/h, h Msun/pc^2. Each frame runs from 0 to 1.7 and from -20 to 80 (checked on the long ticks)"""
    D = page("1703.03348/src/all_dsigs_NEW_withcontours_nodetails.pdf"); out = {}; X = [48.96, 190.944, 332.928]; Y = [22.68, 152.28]; w, t = 141.984, 129.6
    lx = sorted({round(q["rect"].x0, 1) for q in D if q["fill"] is not None and len(q["items"]) == 1 and q["rect"].width < .01 and abs(q["rect"].height-6) < .01}); ly = sorted({round(q["rect"].y0, 1) for q in D if q["fill"] is not None and q["color"] is not None and len(q["items"]) == 1 and q["rect"].height < .01 and abs(q["rect"].width-6) < .01 and abs(q["rect"].x0-X[0]) < .1})
    assert all(min(abs(a-(x0+v/1.7*w)) for x0 in X for v in (.2, .6, 1., 1.4)) < .1 for a in lx) and all(min(abs(a-(y0+(80-v)/100*t)) for y0 in Y for v in (-20, 0, 20, 40, 60, 80)) < .1 for a in ly), (lx, ly)
    bars = [q["rect"] for q in D if q["color"] is not None and max(q["color"]) < .01 and q["fill"] is None and len(q["items"]) == 1 and q["rect"].width < .01 and abs(q["width"]-1.4) < .01]
    for i, r in enumerate(("near", "far")):
        for j, m in enumerate(("10.31", "10.73", "11.17")): out[f"{r} {m}"] = sorted(z for z in ([(b.x0-X[j])/w*1.7, 80-((b.y0+b.y1)/2-Y[i])/t*100, b.height/2/t*100] for b in bars if X[j]+2 < b.x0 < X[j]+w-1 and (Y[i]-40 < (b.y0+b.y1)/2 < Y[i]+t+(0 if i == 0 else 60)) and (i == 0) == ((b.y0+b.y1)/2 < Y[1])) if abs((z[0]-.0788)/.1377-round((z[0]-.0788)/.1377)) < .03)   # the places of the 13 bins; leaves out the legend and the last point of the frame to the left
    return out
if __name__ == "__main__":
    J = json.load(open(os.path.join(HERE, "points.json"))); C = {}
    for b, dx in (("0.1_0.25", .2), ("0.25_0.47", .2), ("0.47_0.7", .2), ("0.7_0.8", .5), ("0.8_1.0", .5), ("1.0_2.0", .5)): C[b.replace("_", "-")] = picture(f"Rp_photoz_{b}_new.h5_bestfit.png", dx)
    for b in ("0.1_0.25", "0.25_0.47", "0.47_0.7"):
        for t, n in (("high", "heavy"), ("low", "light")): C[f"{b.replace('_', '-')} {n}"] = picture(f"Rp_photoz_{b}_new_{t}M.h5_bestfit.png", .2)
    for k, v in C.items(): print("C", k, len(v), "points:", " ".join(f"{z[0]:.3f}:{z[1]:.1f}+-{z[2]:.1f}({z[3]:+.1f})" for z in v[:9]))
    L = li()
    for k, v in L.items(): print("L", k, len(v), "points:", " ".join(f"{z[0]:.3f}:{z[1]:.1f}+-{z[2]:.1f}" for z in v[:9]))
    N = niemiec()
    for k, v in N.items(): print("N", k, len(v), "points:", " ".join(f"{z[0]:.3f}:{z[1]:.1f}+-{z[2]:.1f}" for z in v[:7]))
    J["L"] = L; J["N"] = N
    J["C"] = {k: [z[:3] for z in v] for k, v in C.items()}; json.dump(J, open(os.path.join(HERE, "points.json"), "w"), indent=0)
