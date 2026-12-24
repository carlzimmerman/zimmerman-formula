"""DHC1: mass inside the half-light radius, galaxies inside clusters against lone ones of the same light, size and colour (FROZEN_CRITERIA.md sections 3 to 5). python3 -B dhc1_read.py plant | sabotage | real
Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled; "cold" means cold dark energy, never a particle."""
import json, os, sys, numpy as np; from astropy.io import fits; from scipy.spatial import cKDTree
import dhc1_forecast as F; from dhc1_sky import da, ME, X
f = fits.open(os.path.join(X, "lam1_dynpop_2026_11_03", "SDSSDR17_MaNGA_JAM_v2.fits")); a = f[1].data; K = np.load(os.path.join(X, "dhc1", "sky.npz")); FLOOR = .02; FOOT = tuple(F.A0); z = a["z"].astype(float); ABS = a["nsa_elpetro_absmag"].astype(float)
def table(own_z=False, mass=2, speed=False):      # distances: the cluster's for those inside
    zd = np.where(K["inside"] & ~own_z, K["zc"], z); t = np.log10(np.where(zd > .001, da(np.where(zd > .001, zd, .01)), np.nan) / a["DA"]); lre = np.log10(a["Re_arcsec_MGE"] * a["DA"] / 206.265) + t; lum = a["Lum_tot_MGE"] + 2 * t
    y = 2 * np.log10(np.where(a["Sigma_Re"] > 0, a["Sigma_Re"], np.nan)) if speed else f[mass].data["log_Mt_Re"] + t; ok = K["use"] & np.isfinite(y + lre + lum + ABS.sum(1)) & (a["nsa_sersic_n"] > 0) & (a["Eps_MGE"] >= 0) & (abs(ABS[:, 3] - ABS[:, 4] - .7) < .7)
    return dict(y=np.asarray(y, float), L=lum, R=lre, c=ABS[:, 3] - ABS[:, 4], n=np.where(a["nsa_sersic_n"] > 0, a["nsa_sersic_n"], 1.).astype(float), e=1 - a["Eps_MGE"].astype(float), z=np.log10(np.maximum(z, .001)), ok=ok)
def design(T, i, colour=True):
    l, r, c = T["L"][i] - 10.4, T["R"][i] - .6, T["c"][i] - .7; A = [np.ones(len(i)), l, r, l * l, r * r, l * r, T["n"][i] - 3, T["e"][i] - .65, T["z"][i] + 1.4]; A += [c, c * c, c * l, c * r] if colour else []; return np.column_stack(A)
def fit(T, i, w=None, colour=True):      # least squares with 3-spread clipping
    A = design(T, i, colour); y = T["y"][i]; w = np.ones(len(i)) if w is None else w; k = w > 0
    for _ in range(12): q = np.sqrt(w[k]); b = np.linalg.lstsq(A[k] * q[:, None], y[k] * q, rcond=None)[0]; d = y - A @ b; s = np.sqrt(np.average(d[k]**2, weights=w[k])); k2 = (w > 0) & (abs(d) < 3 * s); same = (k2 == k).all(); k = k2; 
    return b, s
WIDE = True      # DEPARTURES.md D8: only galaxies more than a factor of ten off are left out; False = the page's own clipping at 3 spreads of the lone galaxies
def cmean(d, s, w=None):
    w = np.ones(len(d)) if w is None else w; m = np.median(d)
    if WIDE: k = abs(d) < 1; return np.average(d[k], weights=w[k])
    for _ in range(30): k = abs(d - m) < 3 * s; m2 = np.average(d[k], weights=w[k]) if w[k].sum() > 0 else m; done = abs(m2 - m) < 1e-6; m = m2; 
    return m
def delta(T, ins, lone, J=None, nb=300, colour=True, seed=5, knn=False):
    ins, lone = np.flatnonzero(ins & T["ok"]), np.flatnonzero(lone & T["ok"]); rng = np.random.default_rng(seed)
    if knn:
        Q = lambda i: np.column_stack([T["L"][i] / .12, T["R"][i] / .08, T["c"][i] / .06]); nn = cKDTree(Q(lone)).query(Q(ins), k=20)[1]; d = T["y"][ins] - np.median(T["y"][lone][nn], 1); s = 1.4826 * np.median(abs(d - np.median(d))); D = cmean(d, s); g = J[ins]; u = np.unique(g); m = []
        for _ in range(nb): c = np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u)); w = c[np.searchsorted(u, g)]; m.append(cmean(d, s, w.astype(float)))
        return D, float(np.hypot(np.std(m), s * 1.25 / np.sqrt(20 * len(ins)) * 2)), s, len(ins), ins
    b, s = fit(T, lone, None, colour); d = T["y"][ins] - design(T, ins, colour) @ b; D = cmean(d, s); m = []; g = J[ins] if J is not None else np.arange(len(ins)); u = np.unique(g)
    for _ in range(nb): c = np.bincount(rng.integers(0, len(u), len(u)), minlength=len(u)); w = c[np.searchsorted(u, g)].astype(float); w2 = np.bincount(rng.integers(0, len(lone), len(lone)), minlength=len(lone)).astype(float); b2, s2 = fit(T, lone, w2, colour); m.append(cmean(T["y"][ins] - design(T, ins, colour) @ b2, s2, w))
    return D, float(np.std(m)), s, len(ins), ins
def forecast(T, i, lone, foot, kind, n=4., speed=False):      # each galaxy's own forecast; x from the mass a lone galaxy of its light, size and colour has
    TM = table() if speed else T; l = np.flatnonzero(lone & TM["ok"]); b, _ = fit(TM, l); M = 10**(design(TM, i) @ b); R = 10**T["R"][i]; A = F.A0[foot] * F.U; m = np.logspace(8.5, 12.7, 1500); lM = np.zeros(len(i))
    q = .4156 if n == 4 else .3398
    for k in range(len(i)): gN = F.G * q * m / R[k]**2; g = (gN + np.sqrt(gN**2 + 4 * gN * A)) / 2; lM[k] = np.interp(M[k], g * R[k]**2 / F.G, np.log10(m))      # stars (all ordinary mass) from the law; eps left out
    x = np.log10(R) - .5 * np.log10(F.G * 10**lM / A); return F.IN[kind] * F.load(foot, kind, n, 1 if speed else 0)(lM, x), lM, x
def word(D, e, Fm, Fk):
    t = np.hypot(e, FLOOR); lm, lk = (Fm - D) / t, (Fk - D) / t
    return ("RULED OUT" if lm >= 5 and lk >= 3 else "STRAINED" if lm >= 3 else "SEEN" if D / t >= 3 and lk < 3 else "CANNOT TELL"), lm, lk, D / t
def matched(T, ins, lone, rng):      # lone galaxies drawn to look like those inside in light, size, colour and redshift, without repeats
    i, l = np.flatnonzero(ins & T["ok"]), np.flatnonzero(lone & T["ok"]); Q = lambda j: np.column_stack([T["L"][j] / .15, T["R"][j] / .1, T["c"][j] / .08, T["z"][j] / .15]); nn = cKDTree(Q(l)).query(Q(i), k=30)[1]; got = []; taken = set()
    for r in rng.permutation(len(i)):
        for c in nn[r][rng.permutation(30)][:30]:
            if c not in taken: taken.add(c); got.append(l[c]); break
    return np.array(got)
if __name__ == "__main__":
    out = []; say = lambda s: (print(s, flush=True), out.append(s)); mode = sys.argv[1]; T = table(); ins, lone, J = K["inside"], K["lone"], K["J"]
    if mode in ("plant", "sabotage"):
        rng = np.random.default_rng(11); bad = 0; R0 = []; R1 = {(ft): [] for ft in FOOT}; wd = {ft: [] for ft in FOOT}; nl = np.flatnonzero(lone & T["ok"])
        for t in range(200):
            g = matched(T, ins, lone, rng); fake = np.zeros(len(z), bool); fake[g] = True; rest = lone & ~fake
            b, s = fit(T, np.flatnonzero(rest & T["ok"])); d0 = T["y"][g] - design(T, g) @ b
            R0.append(cmean(d0, s)); e = s / len(g)**.5
            for ft in FOOT:
                Fm = forecast(T, g, rest, ft, "main")[0]; Fk = forecast(T, g, rest, ft, "kind")[0]; inn = rng.random(len(g)) < F.IN["main"]; up = np.where(inn, Fm / F.IN["main"], 0)
                if mode == "sabotage": y0 = T["y"][g].copy(); T["y"][g] += up; b2, s2 = fit(T, g); T["y"][g] = y0; h = np.flatnonzero(rest & T["ok"]); D = cmean(T["y"][h] - design(T, h) @ b2, s2)      # labels swapped: the fit is made on the planted ones, the others are read
                else: D = cmean(d0 + up, s)
                R1[ft].append(D - Fm.mean()); wd[ft].append(word(D, e, Fm.mean(), Fk.mean())[0])
        ok = abs(np.mean(R0)) < .01; bad += not ok; say(f"{'PASS' if ok else 'FAIL'} known answer 4, nothing planted: mean Delta {np.mean(R0):+.4f}, spread {np.std(R0):.4f} ({len(g)} galaxies a time)")
        for ft in FOOT: ok = abs(np.mean(R1[ft])) < .01 and wd[ft].count("SEEN") >= 190; bad += not ok; say(f"{'PASS' if ok else 'FAIL'} known answer 4, {ft}: main forecast planted comes back within {np.mean(R1[ft]):+.4f} (spread {np.std(R1[ft]):.4f}); words " + ", ".join(f"{w} {wd[ft].count(w)}" for w in sorted(set(wd[ft]))))
        say("known answer 4: " + ("PASS" if not bad else "FAIL")); open(os.path.join(ME, f"dhc1_{mode}.out"), "w").write("\n".join(out) + "\n"); raise SystemExit(int(bad > 0))
    if mode == "real":
        RES = {}
        def row(lab, T=T, ins=ins, lone=lone, colour=True, knn=False, n=4., speed=False, vote=True):
            D, e, s, N, i = delta(T, ins, lone, J, colour=colour, knn=knn); line = f"{lab}: {N} inside, Delta {D:+.4f} +- {e:.4f} (scatter {s:.3f})"
            for ft in FOOT: Fm, Fk = (forecast(T, i, lone, ft, k, n, speed)[0].mean() for k in ("main", "kind")); w, lm, lk, zz = word(D, e, Fm, Fk); v = np.hypot(e, FLOOR) < Fm / 3; line += f" | {ft}: forecast {Fm:.3f}, kind {Fk:.3f}; {lm:.1f} and {lk:.1f} errors below; {w}{'' if v else ' (no vote, too weak)'}"; RES.setdefault(lab, {})[ft] = dict(D=D, e=e, Fm=float(Fm), Fk=float(Fk), lm=float(lm), lk=float(lk), word=w, votes=bool(v and vote), N=N)
            say(line)
        row("MAIN"); WIDE = False; row("(D8) the page's clipping"); WIDE = True; row("(a) quality 2 or better", ins=ins & (a["Qual"] >= 2), lone=lone & (a["Qual"] >= 2)); row("(b) within 0.3 r200", ins=ins & (K["B"] < .3)); row("(c) sigma 700 km/s or more", ins=ins & (K["sc"] >= 700)); row("(d) no colour in the fit", colour=False); row("(e) 20 nearest lone galaxies", knn=True)
        row("(f) mass with an NFW halo", T=table(mass=4)); row("(f) mass with a free inner slope", T=table(mass=8)); red = T["c"] > .7; row("(g) red galaxies", ins=ins & red, lone=lone & red); med = np.median(T["L"][ins & T["ok"]]); row("(h) lighter half", ins=ins & (T["L"] < med)); row("(h) heavier half", ins=ins & (T["L"] >= med)); row("(i) z above 0.03", ins=ins & (z > .03), lone=lone & (z > .03)); row("(j) own redshift for distance", T=table(own_z=True)); row("(k) squared random speed", T=table(speed=True), speed=True); row("(l) stars with n = 1.5 in the forecast", n=1.5); row("(beside) bluer galaxies", ins=ins & ~red, lone=lone & ~red, vote=False)
        for ft in FOOT: m = RES["MAIN"][ft]["word"]; o = [k for k, v in RES.items() if v[ft]["votes"] and v[ft]["word"] != m]; say(f"WORD {ft}: {m}" + (" [FRAGILE: " + "; ".join(o) + "]" if o else "; no voting row changes it"))
        say("beside, no vote: Delta by distance from the nearest system of sigma 500 km/s or more (30 members), in r200, within 1.5 sigma"); C5 = K["use"] & (K["V"] < 1.5) & ~K["top"]
        for lo, hi in ((0, .15), (.15, .3), (.3, .5), (.5, .75), (.75, 1), (1, 1.5), (1.5, 2), (2, 3)): D, e, s, N, i = delta(T, C5 & (K["B"] >= lo) & (K["B"] < hi), lone, J, nb=120); say(f"   {lo} to {hi}: {N} galaxies, {D:+.3f} +- {e:.3f}")
        say("beside, no vote: Delta within 0.5 r200 and 1.5 sigma, by the system's sigma (10 or more members)"); CA = K["use"] & (K["VA"] < 1.5) & (K["BA"] < .5) & ~K["top"]
        for lo, hi in ((200, 300), (300, 400), (400, 500), (500, 650), (650, 800), (800, 1000), (1000, 1600)): D, e, s, N, i = delta(T, CA & (K["sA"] >= lo) & (K["sA"] < hi), lone, K["JA"], nb=120); say(f"   {lo} to {hi} km/s: {N} galaxies, {D:+.3f} +- {e:.3f}")
        json.dump(RES, open(os.path.join(ME, "dhc1_real.json"), "w"), indent=1); say("DHC1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(os.path.join(ME, "dhc1_real.out"), "w").write("\n".join(out) + "\n")
