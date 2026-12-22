#!/usr/bin/env python3
"""CGL1 post hoc 2 (written AFTER cgl1.out and after the blind repeat disagreed; replaces no frozen word). The two codes read the lenses alike; the empty places differ by chance. Here 40 new empty places per crowded and 20 per lonely red lens (frozen run: 3), same rule, same maps, same fits.
python3 -B cgl1_deep.py stage -> _external_data/cgl1/deep.npz (outside git); python3 -B cgl1_deep.py -> cgl1_deep.out. Adopts nothing; kappa = 1/2 FITTED; footings never pooled."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); STAGE = "stage" in sys.argv; s_ = open(os.path.join(HERE, "cgl1_grade.py")).read(); sys.argv = ["x"]; exec(compile(s_[:s_.index("if CONLY:")], "g", "exec"), globals()); from concurrent.futures import ProcessPoolExecutor
da = DA(z); LIST = [(np.flatnonzero(GRP["crowded"][0] & red), 40), (np.flatnonzero(GRP["lonely"][0] & red), 20)]
def job(a):
    i, n, seed = a; g = np.random.default_rng(seed); mm = [openmap(k) for k in MAPS]; o = np.full((len(i), 2, 2, NB), np.nan)      # lens, half of the places, map, ring
    for q, j in enumerate(i):
        A = np.zeros((2, 2, NB)); c = [0, 0]; t = 0
        while sum(c) < n and t < 8 * n:
            t += 1; s, p = g.uniform(.5, 2), g.uniform(0, 2 * np.pi); x, y = (ra[j] + s * np.cos(p) / np.cos(np.radians(de[j]))) % 360, de[j] + s * np.sin(p); v = [rings(m, x, y, da[j]) for m in mm]
            if min(v[0][1], v[1][1]) > BLANK: h = sum(c) % 2; A[h] += [v[0][0], v[1][0]]; c[h] += 1
        if min(c) > 0: o[q] = A / np.array(c)[:, None, None]
    return o
if __name__ == "__main__" and STAGE:
    out = {}
    with ProcessPoolExecutor(4) as ex:
        for b, (i, n) in enumerate(LIST): c = np.array_split(i, 64); out[f"i{b}"] = i; out[f"e{b}"] = np.concatenate(list(ex.map(job, [(x, n, [20261225, b, k]) for k, x in enumerate(c)])))
    np.savez(os.path.join(W_, "deep.npz"), **out); print({k: v.shape for k, v in out.items()}); sys.exit(0)
if __name__ == "__main__":
    X = np.load(os.path.join(W_, "deep.npz")); OLD = {k: S[k] for k in S.files}; at = lambda T, f: np.array([np.interp(f, FF, T[:, k]) for k in range(NB)]); E = {k: np.full((len(u), 2, NB), np.nan) for k in MAPS}
    for b in (0, 1):
        for c, k in enumerate(MAPS): E[k][X[f"i{b}"]] = X[f"e{b}"][:, :, c]
    def use(h): globals()["S"] = OLD if h is None else {**OLD, **{"e_" + k: E[k] if h == 2 else E[k][:, h:h + 1] for k in MAPS}}
    P("1 lens minus empty sky, 1e-8, rings 0-250, 250-500, 500-1000, 1000-2000 kpc")
    for g in GRP:
        for mp in MAPS:
            for h, nm in ((None, "3 places (frozen)"), (0, "deep, first half"), (1, "deep, second half"), (2, "deep, all")): use(h); P(f"  {g}, {mp}, {nm}: {y8(Stack(GRP[g][0], mp=mp))}")
    w = {g: matched(GRP[g][0] & red, GRP[g][0] & ~red)[0] * (GRP[g][0] & red) for g in GRP}
    for g in GRP:
        d = np.nanmean(OLD["e_clean"], 1) - np.nanmean(E["clean"], 1); ok = np.isfinite(d).all(1) & (w[g] > 0); a = np.array([np.bincount(patch[ok], (w[g][:, None] * d)[ok, i], NP) for i in range(NB)]).T; b = np.bincount(patch[ok], w[g][ok], NP); j = ((a.sum(0) - a) / (b.sum() - b)[:, None])[b > 0]; C = (len(j) - 1) / len(j) * (j - j.mean(0)).T @ (j - j.mean(0)); t = a.sum(0) / b.sum(); P(f"  the 3 frozen places less the deep ones, {g}: {np.round(t * 1e8, 1)} +- {np.round(np.sqrt(np.diag(C)) * 1e8, 1)}, p {C2.sf(t @ np.linalg.inv(C) @ t * (len(j) - NB - 2) / (len(j) - 1), NB):.2f}")
    use(2); ST = {g: Stack(sel) for g, (sel, fc) in GRP.items()}; P("2 the frozen rules on the deep empty sky (information; the frozen word stays what was printed)")
    for foot in A0:
        for g, (sel, fc) in GRP.items():
            n, lo, hi = NEED[g, foot]; wd, a, b = grade(ST[g], g, foot, fc); P(f"  [{foot}] {g}, needed {n} [{lo}, {hi}] -> {wd}"); P("     by edge, U / C, chi2 of U: " + "; ".join(f"{ed:.0f} kpc {t3(q)} / {t3(ST[g].fit(foot, fc, ed, True))}, {q['chi2']:.1f}" for ed in (250., 400., 700., 1000.) for q in [ST[g].fit(foot, fc, ed, False)]))
            P("     chi2 (4 rings) of least / needed gas: " + "; ".join(f"{ed:.0f} kpc " + " / ".join(f"{float((ST[g].d - at(T, f)) @ np.linalg.inv(ST[g].C) @ (ST[g].d - at(T, f))) * (ST[g].np - NB - 2) / (ST[g].np - 1):.1f}" for f in (lo, n)) for ed in (250., 400., 700., 1000.) for T in [ST[g].T(foot, fc, ed)])); r1 = [np.interp([ST[g].d[0] - 2 * ST[g].e[0], ST[g].d[0], ST[g].d[0] + 2 * ST[g].e[0]], ST[g].T(foot, fc, ed)[:, 0], FF) for ed in (400., 700.)]; P(f"     inner ring alone (a ceiling if neighbours only add): 400 kpc {r1[0][1]:.2f} [{r1[0][0]:.2f}, {r1[0][2]:.2f}], 700 kpc {r1[1][1]:.2f} [{r1[1][0]:.2f}, {r1[1][2]:.2f}]")
            if g == "crowded":
                ED = np.arange(250., 1001., 25.); U = np.array([ST[g].fit(foot, fc, e, False)["hi"] for e in ED]); P(f"     still allowed (upper 2-sigma end, U): the needed gas up to an edge of {ED[U >= n].max() if (U >= n).any() else 0:.0f} kpc, the least up to {ED[U >= lo].max() if (U >= lo).any() else 0:.0f}")
                P("     rows: " + "; ".join(f"{nm} {grade(Stack(sel, **kw) if kw else ST[g], g, foot, fc, **gk)[0]} (U 700 {t3((Stack(sel, **kw) if kw else ST[g]).fit(foot, fc, 700., False, **{q: v for q, v in gk.items() if q in ('beta', 'fw')}))})" for nm, kw, gk in (("standard map", dict(mp="standard"), {}), ("beta 0.43", {}, dict(beta=.43)), ("beta 0.50", {}, dict(beta=.5)), ("no X-ray hosts", dict(extra=~(hx | m1)), {}), ("no mass weights", dict(flat=True), {}), ("z below 0.3", dict(extra=z < .3), {}), ("north", dict(extra=de > -15), {}), ("south", dict(extra=de <= -15), {}))))
        fs = [np.array([fit(d, ST[g].C, ST[g].T(foot, GRP[g][1], 700.), True, ST[g].np)["f"] for d in [ST[g].d, *ST[g].J]]) for g in ("crowded", "lonely")]; D = fs[0] - fs[1]; e = np.sqrt((len(D) - 2) / (len(D) - 1) * np.sum((D[1:] - D[1:].mean()) ** 2)); P(f"  [{foot}] contrast, crowded less lonely (C, 700 kpc): {D[0]:.2f} +- {e:.2f}, needed {NEED['crowded', foot][0] - NEED['lonely', foot][0]:.2f}")
    P("3 crowded less lonely (hardest case: all of it given to the crowded galaxies' own gas)")
    for mp in MAPS:
        a, b = Stack(GRP["crowded"][0], mp=mp), Stack(GRP["lonely"][0], mp=mp); d = a.d - b.d; j = a.J - b.J; C = (len(j) - 1) / len(j) * (j - j.mean(0)).T @ (j - j.mean(0)); P(f"  {mp}: {np.round(d * 1e8, 1)} +- {np.round(np.sqrt(np.diag(C)) * 1e8, 1)}, p {C2.sf(d @ np.linalg.inv(C) @ d * (len(j) - NB - 2) / (len(j) - 1), 4):.1e}; inner ring less outermost {(d[0] - d[3]) * 1e8:.1f} +- {np.sqrt(C[0, 0] + C[3, 3] - 2 * C[0, 3]) * 1e8:.1f}; " + "; ".join(f"[{foot}] {ed:.0f} kpc U {t3(fit(d, C, a.T(foot, .89, ed), False))}, C {t3(fit(d, C, a.T(foot, .89, ed), True))}" for foot in A0 for ed in (400., 700.)))
    open(os.path.join(HERE, "cgl1_deep.out"), "w").write("\n".join(L) + "\nPost hoc: replaces no frozen word. kappa = 1/2 FITTED.\n")
