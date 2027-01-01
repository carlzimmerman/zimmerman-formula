#!/usr/bin/env python3
"""SLC1: read the measured points out of the published vector figures (positions on the page, mapped by the axis ticks). No number is typed in by hand but the tick labels.
A: Kumar, More, Rana 2022, figure 8 in the order of the arXiv source (the frozen page says 4, a slip; file images/medinan_model_mc_relation_mass_disruption.pdf): cluster galaxies (green) and field galaxies (red), four bins. R in comoving Mpc/h, DS in h Msun/pc^2 (comoving).
B: Kumar, More 2024, figure 3 (images/medinan_model_luminosity_bins.pdf): cluster galaxies, three bins of light, near and far.
D: UNIONS 2026, figure 4 (final_fit_rayleigh200m.pdf): three bins. R in Mpc, DS in Msun/pc^2.
python3 -I slc1_points.py      writes points.json
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os
import fitz
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); P = os.path.join(HERE, "..", "..", "_external_data", "slc1", "papers")
GREEN, RED, BLACK = (0.0, 0.5, 0.0), (1.0, 0.0, 0.0), (0.0, 0.0, 0.0)
col = lambda c: None if c is None else tuple(round(float(z), 2) for z in c)
def page(f):
    d = [dict(q, color=col(q.get("color")), fill=col(q.get("fill"))) for q in fitz.open(os.path.join(P, f))[0].get_drawings()]
    return d
def frames(d, lo=60):
    f = [q["rect"] for q in d if q["fill"] == (1.0, 1.0, 1.0) and q["color"] is None and q["rect"].width > lo]
    f = [r for r in f if not any(r.contains(s) and r != s and s.width > lo and s.height > lo*.9 for s in f)] if len(f) > 1 else f
    return f
def axis(d, r, xs, ys, logx=True, xl=7.0, yl=3.5):
    """r: frame. xs, ys: values of the long ticks, in order"""
    t = [q["rect"] for q in d if q["color"] == BLACK and len(q["items"]) == 1]
    X = sorted({round(q.x0, 3) for q in t if abs(q.width) < .01 and abs(q.height-xl) < .05 and abs(q.y0-r.y1) < .6 and r.x0-1 < q.x0 < r.x1+1})
    Y = sorted({round(q.y0, 3) for q in t if abs(q.height) < .01 and abs(q.width-yl) < .05 and abs(q.x1-r.x0) < .6 and r.y0-1 < q.y0 < r.y1+1}, reverse=True)
    assert len(X) == len(xs) and len(Y) == len(ys), (X, Y)
    a = np.polyfit(X, np.log10(xs) if logx else xs, 1); b = np.polyfit(Y, ys, 1)
    assert np.abs(np.polyval(b, Y)-ys).max() < .05 and np.abs(np.polyval(a, X)-(np.log10(xs) if logx else xs)).max() < 2e-3
    return (lambda x: 10**np.polyval(a, x)) if logx else (lambda x: np.polyval(a, x)), lambda y: np.polyval(b, y)
def read(f, panels, xs, ys, kinds, logx=True, xl=7.0, yl=3.5):
    """markers: filled shapes of colour c with n lines; error bars: upright lines of that colour at the same place, the longer half where one is cut by the frame"""
    d = page(f); fr = sorted([q for q in frames(d)], key=lambda r: (round(r.y0), r.x0)); out = {}; leg = [q["rect"] for q in d if q["fill"] == (1.0, 1.0, 1.0) and q["color"] is not None]
    for name, r in zip(panels, fr):
        fx, fy = axis(d, r, xs, ys, logx, xl, yl)
        for kind, c, n in kinds:
            o = []; m = [q["rect"] for q in d if q["color"] == c and q["fill"] == c and len(q["items"]) == n]
            bars = [q["rect"] for q in d if q["color"] == c and len(q["items"]) == 1 and abs(q["rect"].width) < .01 and q["rect"].height > 1]
            for q in m:
                x, y = (q.x0+q.x1)/2, (q.y0+q.y1)/2
                if not (r.x0 < x < r.x1) or any(g.contains(fitz.Point(x, y)) for g in leg): continue
                b = [z for z in bars if abs(z.x0-x) < .15 and z.y0-.5 <= y <= z.y1+.5 and z.y0 < r.y1+1 and z.y1 > r.y0-1]
                if not b: continue
                z = max(b, key=lambda s: s.height); e = max(y-z.y0, z.y1-y)
                o.append([float(fx(x)), float(fy(y)), float(abs(fy(y+e)-fy(y))), not r.y0 <= y <= r.y1])
            far = {round(z[0], 4) for z in o if not z[3]}; o = [z[:3] for z in o if not (z[3] and round(z[0], 4) in far)]   # a point above the frame below is not one of this frame
            out[f"{name} {kind}"] = sorted(o)
    return out
def unions(f="2607.14207/src/final_fit_rayleigh200m.pdf"):
    """upright black lines in the three tall frames are the error bars, their middles the points; the long ticks under the lowest frame are 0.25, 0.5 ... 2 Mpc"""
    d = page(f); tall = sorted([r for r in frames(d) if 100 < r.height < 400], key=lambda r: r.y0); t = [q["rect"] for q in d if q["color"] == BLACK and len(q["items"]) == 1]; out = {}
    X = sorted({round(q.x0, 2) for q in t if abs(q.width) < .01 and abs(q.height-3.5) < .05}); assert len(X) == 8, X
    a = np.polyfit(X, np.arange(1, 9)*.25, 1)
    for name, r in zip(("0.1-0.3", "0.3-0.6", "0.6-0.9"), tall):
        Y = sorted({round(q.y0, 2) for q in t if abs(q.height) < .01 and abs(q.width-3.5) < .05 and abs(q.x1-r.x0) < .6 and r.y0-1 < q.y0 < r.y1+1}, reverse=True); assert len(Y) == 4, Y
        b = np.polyfit(Y, [0, 20, 40, 60], 1); o = []
        for q in t:
            if abs(q.width) < .01 and 3.6 < q.height < 100 and r.x0+2 < q.x0 < r.x1-2 and r.y0-1 < (q.y0+q.y1)/2 < r.y1+1: o.append([float(np.polyval(a, q.x0)), float(np.polyval(b, (q.y0+q.y1)/2)), float(abs(b[0])*q.height/2)])
        out[name+" cluster"] = sorted(o)
    return out
if __name__ == "__main__":
    A = read("2205.00018/src/images/medinan_model_mc_relation_mass_disruption.pdf", ["0.1-0.3", "0.3-0.5", "0.5-0.7", "0.7-0.9"], [1e-2, 1e-1, 1.], [-50., 0, 50, 100, 150], [("cluster", GREEN, 10), ("field", RED, 5)])
    B = read("2409.05795/src/images/medinan_model_luminosity_bins.pdf", [f"{b} {l}" for b in ("near", "far") for l in ("9.2-9.8", "9.8-10.1", "10.1-11.0")], [1e-1, 1.], [-50., 0, 50, 100, 150], [("cluster", GREEN, 10)])
    D = unions()
    for n, q in (("A", A), ("B", B), ("D", D)):
        for k, v in q.items(): print(n, k, len(v), "points, R", f"{v[0][0]:.4f} to {v[-1][0]:.3f}", " ".join(f"{z[1]:.0f}+-{z[2]:.0f}" for z in v[:9]))
    json.dump({"A": A, "B": B, "D": D}, open(os.path.join(HERE, "points.json"), "w"), indent=0)
