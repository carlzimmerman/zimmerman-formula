#!/usr/bin/env python3
"""CGL1 post hoc 4: the frozen rules with every empty place read so far, and with each set alone. Sets: F frozen 3 per lens; D deep 40 / 20; R distance run 30 / 12; B the blind repeat's 8 (its own code). -> cgl1_pool.out. Replaces no frozen word; kappa = 1/2 FITTED."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); q_ = open(os.path.join(HERE, "cgl1_deep.py")).read(); sys.argv = ["x"]; _m = __name__; __name__ = "lib"; exec(compile(q_, "d", "exec"), globals()); __name__ = _m
D_, R_, B_ = (np.load(os.path.join(W_, f + ".npz")) for f in ("deep", "dist", "blind_empty")); OLD = {k: S[k] for k in S.files}; pos = np.full(int(max(u.max(), B_["i"].max())) + 1, -1); pos[u] = np.arange(len(u)); kb = pos[B_["i"]]; SETS = {}
for c, k in enumerate(MAPS):
    f = lambda: np.full((len(u), NB), np.nan); F, D, R3, B = np.nanmean(OLD["e_" + k], 1), f(), f(), f(); n = np.full(len(u), np.nan); nr = n.copy()
    for b, (a1, a2) in enumerate(((40, 30), (20, 12))): i = D_[f"i{b}"]; D[i] = D_[f"e{b}"][:, :, c].mean(1); R3[i] = R_[f"e{b}"][:, :, c].mean(1); n[i] = a1; nr[i] = a2
    B[kb] = B_["e"][:, c]; n, nr = n[:, None], nr[:, None]; SETS[k] = {"F 3": F, "B 8": B, "D 40/20": D, "R 30/12": R3, "all but B": (3 * F + n * D + nr * R3) / (3 + n + nr), "ALL 81/43": (3 * F + n * D + nr * R3 + 8 * B) / (11 + n + nr)}
for nm in SETS["clean"]:
    S = {**OLD, **{"e_" + k: SETS[k][nm][:, None] for k in MAPS}}; P(f"empty places {nm} per lens")
    for g, (sel, fc) in GRP.items():
        x = Stack(sel); P(f"  {g}: {y8(x)}; standard map {y8(Stack(sel, mp='standard'))}")
        for foot in A0: w, a, b = grade(x, g, foot, fc); P(f"     [{foot}] needed {NEED[g, foot]}: U 400 {t3(a)}, U 700 {t3(x.fit(foot, fc, 700., False))}, C 700 {t3(b)}, U 1000 {t3(x.fit(foot, fc, 1000., False))} -> {w}")
a, b = (Stack(GRP[g][0]) for g in GRP); d = a.d - b.d; j = a.J - b.J; C = (len(j) - 1) / len(j) * (j - j.mean(0)).T @ (j - j.mean(0)); P(f"ALL, crowded less lonely: {np.round(d * 1e8, 1)} +- {np.round(np.sqrt(np.diag(C)) * 1e8, 1)}; inner ring less outermost {(d[0] - d[3]) * 1e8:.1f} +- {np.sqrt(C[0, 0] + C[3, 3] - 2 * C[0, 3]) * 1e8:.1f}; " + "; ".join(f"[{foot}] 700 kpc U {t3(fit(d, C, a.T(foot, .89, 700.), False))}" for foot in A0))
for foot in A0:
    n, lo, hi = NEED["crowded", foot]; ED = np.arange(250., 1001., 25.); U = np.array([a.fit(foot, .89, e, False)["hi"] for e in ED]); P(f"ALL [{foot}] crowded, still allowed: the needed {n} up to {ED[U >= n].max() if (U >= n).any() else 0:.0f} kpc, the least {lo} up to {ED[U >= lo].max() if (U >= lo).any() else 0:.0f} kpc")
    P("   rows: " + "; ".join(f"{nm} {grade(y, 'crowded', foot, .89, **gk)[0]} (U 700 {t3(y.fit(foot, .89, 700., False, **gk))})" for nm, kw, gk in (("standard map", dict(mp="standard"), {}), ("beta 0.43", {}, dict(beta=.43)), ("beta 0.50", {}, dict(beta=.5)), ("no X-ray hosts", dict(extra=~(hx | m1)), {}), ("no mass weights", dict(flat=True), {}), ("z below 0.3", dict(extra=z < .3), {}), ("north", dict(extra=de > -15), {}), ("south", dict(extra=de <= -15), {})) for y in [Stack(GRP["crowded"][0], **kw)]))
open(os.path.join(HERE, "cgl1_pool.out"), "w").write("\n".join(L) + "\nPost hoc: replaces no frozen word. kappa = 1/2 FITTED.\n")
