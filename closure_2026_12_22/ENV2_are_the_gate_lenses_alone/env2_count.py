#!/usr/bin/env python3
"""ENV2 step 6, section 4: THE FIRST LOOK at real neighbours (run only after the controls are committed). Forbidden neighbour: a bright-sample galaxy with a real redshift, more than a tenth of the lens's star mass (both masses at the real distance), within 3 Mpc across (physical) and 500 km/s.
nice -n 10 python3 -B env2_count.py -> scratch flags.npz, env2_count.out, .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from env2_stack import *
from scipy.spatial import cKDTree
P = Out("env2_count"); P(__doc__.split("\n")[0]); p = pool(); RES = {}; a = np.flatnonzero(p["ok"] & np.isfinite(p["zs"]) & np.isfinite(p["lms"]) & (p["zs"] > .04) & (p["zs"] < .51) & (p["dec"] > -15)); z, m = p["zs"][a], p["lms"][a]; U = unit(p["ra"][a], p["dec"][a]); CUTS = ((500, 1.), (1000, 1.), (300, 1.), (500, np.log10(3))); NM = ("500 km/s, a tenth", "1000 km/s, a tenth", "300 km/s, a tenth", "500 km/s, a third"); F = np.zeros((len(a), 4), bool)
for lo in np.arange(.04, .51, .01):
    i = np.flatnonzero((z >= lo) & (z < lo + .01)); j = np.flatnonzero((z >= lo - .006) & (z < lo + .016))
    if not len(i): continue
    L = cKDTree(U[j]).query_ball_point(U[i], 2 * np.sin(3 / DA(z[i]) / 2)); k = np.repeat(i, [len(x) for x in L]); n = j[np.concatenate([np.asarray(x, int) for x in L])]; s = k != n; k, n = k[s], n[s]; dv = np.abs(z[n] - z[k]) / (1 + z[k]) * CK
    for c, (V, d) in enumerate(CUTS): F[np.unique(k[(dv < V) & (m[n] > m[k] - d)]), c] = 1
flag = np.zeros((len(p["ra"]), 4), bool); flag[a] = F; have = np.zeros(len(p["ra"]), bool); have[a] = 1
zb = np.arange(.04, .52, .02); y = m + .4 * (p["r"][a] - 19.5); lim = np.array([np.percentile(y[(z >= u) & (z < u + .02)], 90) for u in zb[:-1]]); full = have & (p["lms"] - 1 > np.interp(p["zs"], zb[:-1] + .01, lim)); np.savez(os.path.join(W, "flags.npz"), flag=flag, have=have, full=full)
P("mass above which nine in ten galaxies are brighter than r 19.5, by redshift: " + ", ".join(f"{u + .01:.2f}: {v:.2f}" for u, v in list(zip(zb, lim))[1::3]))
b0 = cb(np.nan_to_num(p["lm"])); cand = have & ~p["masked"] & (p["zp"] > .1) & (b0 >= 0) & (p["zs"] > .05) & (p["zs"] < .5); cell = b0 * 10000 + np.clip(((np.nan_to_num(p["lms"], nan=9) - 7) / .1).astype(int), 0, 99) * 100 + (np.nan_to_num(p["zs"]) / .04).astype(int); cu = np.unique(cell[cand], return_inverse=True); c = np.zeros(len(cell), int); c[cand] = cu[1]; nc = len(cu[0])
def share(S, v, ref, extra=None, w0=None):
    """share per bin and over all, S weighted to ref's mass and redshift; error from the patches"""
    s = np.flatnonzero(S if extra is None else S & extra); r = ref if extra is None else ref & extra; f = np.bincount(c[r], minlength=nc) / np.maximum(np.bincount(c[s], minlength=nc), 1); w = f[c[s]]; o = []
    for q in [None, 0, 1, 2, 3]: k = np.ones(len(s), bool) if q is None else b0[s] == q; A = np.bincount(p["patch"][s][k], (w * flag[s, v])[k], NP); B = np.bincount(p["patch"][s][k], w[k], NP); o.append((A.sum() / B.sum(), half((DR @ A) / (DR @ B))))
    return o
V = cand & p["V"]; X = cand & ~p["V"]; fm = lambda o: "   ".join(f"{x:.3f} +- {e:.3f}" for x, e in o); P(f"\nlist V8 lenses here {V.sum():,}; thrown out by the photometric rule {X.sum():,} (passing share {V.sum() / cand.sum():.3f}); gate list {(cand & p['G']).sum():,}")
for v in range(4):
    P(f"\n{NM[v]}: SEEN share, all bins | bin 1 | 2 | 3 | 4")
    for nm, S in (("lenses (V8)", V), ("thrown out, matched", X), ("any galaxy, matched", cand), ("gate list, matched", cand & p["G"])): o = share(S, v, V); RES[f"{NM[v]}|{nm}"] = o; P(f"   {nm:22s} {fm(o)}")
P("\nonly lenses whose tenth-mass neighbours lie above the survey's limit"); o = [int((V & full & (b0 == q)).sum()) for q in range(4)]; P(f"   lenses left per bin {o}")
s = share(V & full, 0, V & full); P("   lenses (V8) " + fm(s[:1]) + "; any galaxy, matched " + fm(share(cand & full, 0, V & full)[:1])); RES["limit"] = s[0]
P("\nby real redshift, 500 km/s, a tenth: V8 lenses per bin 1 to 4 (all bins first)")
for u in ((.05, .1), (.1, .15), (.15, .2), (.2, .25), (.25, .3), (.3, .35), (.35, .4), (.4, .5)): k = (p["zs"] >= u[0]) & (p["zs"] < u[1]); o = [(flag[V & k & (True if q is None else b0 == q), 0]) for q in (None, 0, 1, 2, 3)]; RES[f"z{u[0]}"] = [[float(x.mean()) if len(x) > 30 else None, len(x)] for x in o]; P(f"   z {u[0]:.2f} to {u[1]:.2f}: " + "   ".join(f"{x.mean():.3f} +- {(x.mean() * (1 - x.mean()) / len(x)) ** .5:.3f} ({len(x):,})" if len(x) > 30 else "      -      " for x in o))
A = p["V"] & have & (b0 >= 0); d = (p["zp"] - p["zs"])[A] / (1 + p["zs"][A]); bad = np.abs(d) > .05; dm = (p["lms"] - p["lm"])[A]; P(f"\nphotometric less real redshift over 1+z, V8 lenses: median {np.median(d):+.4f}, scatter {1.4826 * np.median(np.abs(d - np.median(d))):.4f}; wrong by more than 0.05: {bad.mean():.4f} +- {(bad.mean() / len(bad)) ** .5:.4f} (bins {', '.join(f'{bad[b0[A] == q].mean():.3f}' for q in range(4))})")
g = bad & (d > 0); P(f"   of the wrong ones {g.sum() / bad.sum():.2f} are really nearer. Mass at the real distance less mass in the list: all, 16/50/84 per cent {np.percentile(dm, [16, 50, 84]).round(3)} dex; wrong ones, really nearer {np.median(dm[g]):+.2f}, really farther {np.median(dm[bad & (d < 0)]):+.2f}; distance real over list, wrong ones 16/50/84 {np.percentile((DA(p['zs'][A]) / DA(p['zp'][A]))[bad], [16, 50, 84]).round(2)}"); P(f"   lenses that change mass bin at the real distance: {np.mean(cb(p['lms'][A]) != b0[A]):.3f}"); RES["photoz"] = dict(median=np.median(d), wrong=bad.mean(), dm=np.percentile(dm, [16, 50, 84]))
P.save(RES)
