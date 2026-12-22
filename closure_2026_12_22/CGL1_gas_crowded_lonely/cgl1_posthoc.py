#!/usr/bin/env python3
"""CGL1 post hoc (written AFTER cgl1.out was read; sets no word). 1 What the needed gas would show ring by ring. 2 How far out it could reach and stay hidden. 3 Crowded less lonely with the full covariance. 4 The lonely reading below empty sky. -> cgl1_posthoc.out. Adopts nothing; kappa = 1/2 FITTED."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); s = open(os.path.join(HERE, "cgl1_grade.py")).read(); sys.argv = ["x"]; exec(compile(s[:s.index("if CONLY:")], "g", "exec"), globals()); from scipy.stats import norm
ST = {g: Stack(sel) for g, (sel, fc) in GRP.items()}; at = lambda T, f: np.array([np.interp(f, FF, T[:, k]) for k in range(NB)]); P("1 rings the needed gas would give, 1e-8, against the map (dust-cleaned; standard)")
for foot in A0:
    for g, (sel, fc) in GRP.items():
        n, lo, hi = NEED[g, foot]; P(f"  [{foot}] {g}: seen {y8(ST[g])}; standard {y8(Stack(sel, mp='standard'))}")
        for ed in (250., 400., 700., 1000.): T = ST[g].T(foot, fc, ed); x = [float(((ST[g].d - at(T, f)) @ np.linalg.inv(ST[g].C) @ (ST[g].d - at(T, f))) * (ST[g].np - NB - 2) / (ST[g].np - 1)) for f in (0., lo, n)]; P(f"      edge {ed:.0f} kpc: needed {n} gives {np.round(at(T, n) * 1e8, 1)}, least {lo} gives {np.round(at(T, lo) * 1e8, 1)}; chi2 (4 rings) none / least / needed {x[0]:.1f} / {x[1]:.1f} / {x[2]:.1f}")
P("2 largest edge at which the gas is still allowed (its upper 2-sigma end, fit U)")
for foot in A0:
    sel, fc = GRP["crowded"]; n, lo, hi = NEED["crowded", foot]; E = np.arange(250., 1001., 25.); U = np.array([ST["crowded"].fit(foot, fc, e, False)["hi"] for e in E]); P(f"  [{foot}] crowded: the needed {n} up to {E[U >= n].max() if (U >= n).any() else 0:.0f} kpc; the least {lo} up to {E[U >= lo].max() if (U >= lo).any() else 0:.0f} kpc")
P("3 crowded less lonely, all rings, jackknife")
for mp in MAPS:
    a, b = Stack(GRP["crowded"][0], mp=mp), Stack(GRP["lonely"][0], mp=mp); d = a.d - b.d; j = a.J - b.J; C = (len(j) - 1) / len(j) * (j - j.mean(0)).T @ (j - j.mean(0)); x = d @ np.linalg.inv(C) @ d * (len(j) - NB - 2) / (len(j) - 1); P(f"  {mp}: {np.round(d * 1e8, 1)} +- {np.round(np.sqrt(np.diag(C)) * 1e8, 1)}e-8; chi2 {x:.1f}/4, p {C2.sf(x, 4):.1e}; inner ring less outermost {(d[0] - d[3]) * 1e8:.1f} +- {np.sqrt(C[0, 0] + C[3, 3] - 2 * C[0, 3]) * 1e8:.1f}")
P("4 the lonely reading, 1e-8: whole lens sample as its own empty sky (all red and blue lenses of the mass range), and the lonely half by redshift")
for mp in MAPS: a = Stack(HM, mp=mp, flat=True); b = Stack(HM, 1, mp=mp, flat=True); P(f"  {mp}: all red {y8(a)}, all blue {y8(b)}")
for lo_, hi_ in ((.1, .25), (.25, .35), (.35, .5)): P(f"  dust-cleaned, z {lo_} to {hi_}: lonely {y8(Stack(GRP['lonely'][0], extra=(z >= lo_) & (z < hi_)))}; crowded {y8(Stack(GRP['crowded'][0], extra=(z >= lo_) & (z < hi_)))}")
P("  same, measured from the outermost ring (1 to 2 Mpc) instead of empty sky:"); [P(f"    {g}: {np.round((ST[g].d[:3] - ST[g].d[3]) * 1e8, 1)} +- {np.round(np.std(ST[g].J[:, :3] - ST[g].J[:, 3:], axis=0) * np.sqrt(ST[g].np - 1) * 1e8, 1)}") for g in ST]
P("5 hardest case for the shortfall: the lonely galaxies used as the empty sky of the crowded ones (all of the difference given to the crowded galaxies' own gas)")
for mp in MAPS:
    a, b = Stack(GRP["crowded"][0], mp=mp), Stack(GRP["lonely"][0], mp=mp); d = a.d - b.d; j = a.J - b.J; C = (len(j) - 1) / len(j) * (j - j.mean(0)).T @ (j - j.mean(0))
    for foot in A0: P(f"  {mp} [{foot}] needed {NEED['crowded', foot]}: " + "; ".join(f"edge {ed:.0f} kpc U {t3(fit(d, C, a.T(foot, .89, ed), False))}, C {t3(fit(d, C, a.T(foot, .89, ed), True))}" for ed in (400., 700., 1000.)))
open(os.path.join(HERE, "cgl1_posthoc.out"), "w").write("\n".join(L) + "\nPost hoc: sets no word. kappa = 1/2 FITTED.\n")
