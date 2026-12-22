#!/usr/bin/env python3
"""CLD05 step 6: the data (PLAN.md). One cell per call; raw numbers, before the mock correction that cld05_words.py applies.
    python3 -I cld05_main.py SCRATCHDIR CELL [shift=3] [plant=0.14] [rap=0.6] [cut=0.07] [order=L500] [set=X-COP+LoCuSS+CCCP] [mass=ref]    -> runs/<tag>.json
kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cld05_lib as E, cld05_e2e as M, cld05_data as K
sc, cell = sys.argv[1:3]; kv = dict(a.split("=") for a in sys.argv[3:]); T0 = time.time(); tag = "_".join([cell.replace("|", "_")] + [a.replace("=", "") for a in sys.argv[3:]]); which = kv.get("set", "eRASS1"); rap = float(kv.get("rap", 1)); plant = float(kv.get("plant", 0))
d, cov, s, _, _ = M.sample(sc, float(kv.get("cut", 0.15)), which); p = d.p
if "shift" in kv: d = K.Data(sc, 0.2976016, shift=float(kv["shift"])); cov = d.cover(); s = s[cov["n"][s] >= 10]
sp, R = d.sig(cell), p[cell][:, 2].copy(); x = np.log10(p[cell][:, 0]) - 13.7
if kv.get("mass") == "ref":          # hydrostatic (X-COP) or lensing M500 of the source tables, h 0.7 frame
    from colossus.cosmology import cosmology; from colossus.halo import concentration, mass_defs
    cosmology.setCosmology("r", dict(flat=True, H0=70.0, Om0=0.3, Ob0=0.048, sigma8=0.81, ns=0.96))
    for i in s: z, m = p["z"][i], p["Mref"][i] * .7; a, b, _ = mass_defs.changeMassDefinition(m, concentration.concentration(m, "500c", z, model="diemer19"), z, "500c", "200c"); sp[i] = E.sig_E08(a / .7, .7 * math.sqrt(.3 * (1 + z) ** 3 + .7)); R[i] = b / .7 / 1e3 * p[cell][i, 5]
sp, R = sp * 10 ** (-plant * E.ALPHA), R * 10 ** (-plant / 3)
it = d.items(cell, s, cov, rap=rap, sp=sp, R=R); xs = x[s]
if kv.get("order") == "L500": L = np.log10(p["L5"][s]); A = np.c_[np.ones(len(s)), L, p["z"][s]]; xs = A @ np.linalg.lstsq(A, xs, rcond=None)[0]
S = E.Set(it); xo = xs[S.i]; pt = which != "eRASS1"; c, b = E.boot(S, xo, n=100, slope=not pt); m = S.C.max((0, 2)); ev = m + np.log((np.exp(S.C[c["kap"]] - m[:, None]) * E.ker(E.ALPHA * (c["lev"] + c["b"] * xo), max(c["tau"], .012))).sum(1) + 1e-300)
B = np.array([it[i][3] for i in S.i]); o = dict(cell=cell, opts=kv, clusters=len(s), used=len(S.i), galaxies=int(S.n.sum()), background=float(E.KAPS[c["kap"]] * B.sum()), lev=c["lev"], b=c["b"], tau=c["tau"], kap=float(E.KAPS[c["kap"]]), e_lev=float(np.std(b[:, 0], ddof=1)), e_b=float(np.std(b[:, 1], ddof=1)), rho=float(np.corrcoef(b[:, 0], b[:, 1])[0, 1]) if not pt else 0.0, evid=float(ev.mean()), boot=b[:, :2].round(5).tolist())
if "shift" not in kv: r = E.route2(it, xs); o["route2"] = r; g = np.random.default_rng(9); q = [E.route2([it[i] for i in w], xs[w]) for w in (g.integers(0, len(it), len(it)) for _ in range(60))]; o["e_route2"] = [float(np.std([a[k] for a in q])) for k in (0, 1)]
if not pt:
    o["bins"] = []
    for a, e in ((-2, -.9), (-.9, -.6), (-.6, -.3), (-.3, 0), (0, 1)):
        q = np.where((xo > a) & (xo <= e))[0]
        if len(q) > 5: Z = E.Set.__new__(E.Set); Z.C = S.C[:, q]; Z.i = S.i[q]; f, bb = E.boot(Z, np.zeros(len(q)), n=60, slope=False, tau=c["tau"]) if len(q) > 5 else (None, None); o["bins"].append([float(13.7 + xo[q].mean()), len(q), int(S.n[q].sum()), f["lev"], float(np.std(bb[:, 0]))])
os.makedirs(os.path.join(HERE, "runs"), exist_ok=True); json.dump(o, open(os.path.join(HERE, "runs", tag + ".json"), "w"))
print(f"{tag}: {o['clusters']} clusters, {o['used']} with 2 or more galaxies, {o['galaxies']} galaxies (background {o['background']:.0f}); RAW level {o['lev']:+.3f} +- {o['e_lev']:.3f}, slope {o['b']:+.3f} +- {o['e_b']:.3f}, scatter {o['tau']:.3f}, ln evidence per cluster {o['evid']:.2f}; route 2 {o.get('route2')} +- {o.get('e_route2')} [{time.time() - T0:.0f} s]")
if not pt: print("   raw bins (lg M_b, clusters, galaxies, level, error):", [[round(t, 3) for t in q] for q in o["bins"]])
