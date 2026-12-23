"""OPR11 T3 and S1: SPARC's last points against a push that lets go at the pull y0, or that has reached only c_s (t - T0). python3 -B opr11_discs.py -> .out/.json. Mass-to-light 0.5 / 0.7. Sample as CLF3: quality 1 or 2, inclination 30 degrees or more. Information only; kappa = 1/2, 5.41 and L* FITTED."""
import os, json, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "..", "..", "real_research", "data")
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; L = []; KPC = 3.0857e19
def P(s=""): print(s, flush=True); L.append(s)
S = {}
for l in open(D + "/SPARC_Lelli2016c.mrt"):
    p = l.split()
    if len(p) == 19 and p[0] != "Title:":
        try: S[p[0]] = (float(p[5]), int(p[17]))
        except ValueError: pass
G = []
for n, (inc, Q) in S.items():
    f = f"{D}/sparc_data/{n}_rotmod.dat"
    if Q > 2 or inc < 30 or not os.path.exists(f): continue
    r, v, e, vg, vd, vb = np.array([[float(x) for x in q.split()[:6]] for q in open(f) if q.strip() and q[0] != "#"]).T
    gb = (np.abs(vg) * vg + .5 * vd ** 2 + .7 * vb ** 2) * 1e6 / (r * KPC); ok = (gb > 0) & (v > 0)
    if ok.any(): G.append((n, r[ok], gb[ok], v[ok] ** 2 * 1e6 / (r[ok] * KPC), e[ok] / v[ok]))
P(f"{len(G)} galaxies"); R = np.array([g[1][-1] for g in G]); P("last radius, kpc: median %.0f, 90 per cent %.0f, 95 per cent %.0f, largest %.0f" % (*np.percentile(R, [50, 90, 95]), R.max())); out = {"R95": float(np.percentile(R, 95))}
P("T3: share of galaxies whose last point has a law pull below y0 (line 5 per cent); and the points there: median of measured over law, over g_N + D0 (all filled up), over g_N, in dex; points with speed error below 10 per cent")
for f, a in A0.items():
    for y0 in (.01, .02, .03, .05, .08, .10, .13, .14, .15, .16, .185):
        D0 = y0 / (1 + y0); law = lambda gb: (gb + np.sqrt(gb ** 2 + 4 * a * gb)) / 2; sh = np.mean([law(g[2][-1]) < y0 * a for g in G]); x = []
        for g in G: m = (law(g[2]) < y0 * a) & (g[4] < .1); x += list(zip(g[3][m], law(g[2][m]), g[2][m] + D0 * a, g[2][m]))
        x = np.log10(np.array(x)) if len(x) > 4 else None; t = "too few points" if x is None else f"{len(x)} points: law {np.median(x[:, 0] - x[:, 1]):+.3f}, filled {np.median(x[:, 0] - x[:, 2]):+.3f}, ordinary matter alone {np.median(x[:, 0] - x[:, 3]):+.3f}"
        out[f"{f}|{y0}"] = [float(sh)] + ([] if x is None else [float(np.median(x[:, 0] - x[:, i])) for i in (1, 2, 3)]); P(f"{f:9s} y0 {y0:g}: {100 * sh:5.1f} per cent beyond | {t}")
P("S1: least c_s with at most 5 per cent of last points beyond c_s (t - T0) today (13.8 Gyr)")
for T0 in (1., 3.): c = out["R95"] / 1.0227 / (13.8 - T0); out[f"S1|{T0:g}"] = c; P(f"T0 {T0:g} Gyr: {c:.1f} km/s (reach today {c * 1.0227 * (13.8 - T0):.0f} kpc; at redshift 2, 3.3 Gyr: {max(c * 1.0227 * (3.3 - T0), 0):.0f} kpc)")
open(HERE + "/opr11_discs.out", "w").write("\n".join(L) + "\n"); json.dump(out, open(HERE + "/opr11_discs.json", "w"), indent=0)
