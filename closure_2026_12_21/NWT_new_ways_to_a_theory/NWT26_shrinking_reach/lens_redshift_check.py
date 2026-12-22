#!/usr/bin/env python3
"""NWT26 addendum A1: the "lenses" test (90 per cent of the extra pull kept at 1 Mpc) at the redshifts and baryon masses the KiDS lenses really have.
    python3 -B lens_redshift_check.py canonical ; python3 -B lens_redshift_check.py alt      -> lens_redshift_<footing>.out ; exit 0 iff the frozen case returns NWT26R's widths
    MUTATE=1 ... : every lens moved to redshift 0; the word must change, exit 1
Post hoc. Uses NWT26R's pass_check.py functions read-only. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import functools, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); R = os.path.join(H, "..", "..", ".."); D = os.path.join(H, "..", "NWT26R_blind_review"); f = sys.argv[1]
MUT = os.environ.pop("MUTATE", "") == "1"; OUT = []
def P(s): print(s, flush=True); OUT.append(s)
s = open(os.path.join(D, "pass_check.py")).read(); G = {"__file__": os.path.join(D, "pass_check.py"), "__name__": "y"}; exec(compile(s[:s.index("LIM = {}")], "pass-part", "exec"), G)
En, ex, gas, mroot, OWN = [G[k] for k in ("En", "ex", "gas", "mroot", "OWN")]; a0 = G["A0"][f]; lim = functools.lru_cache(None)(G["lim"])
L = np.load(os.path.join(R, "real_research", "data", "lensing_rar", "lr_lenses.npz")); z, m, Mb = L["z"], L["logM"], L["Mgal"]
g = np.linspace(0, 2, 2001); E = np.sqrt(.3 * (1 + g) ** 3 + .7); chi = np.concatenate([[0], np.cumsum(.5 * (1 / E[1:] + 1 / E[:-1]) * np.diff(g))]); X = lambda q: np.interp(q, g, chi)
zs = np.linspace(.05, 1.6, 320); nz = zs ** 2 * np.exp(-(zs / (.67 / 1.412)) ** 1.5); nz /= nz.sum(); w = np.zeros_like(z)   # assumed source distribution, median 0.67; sources beyond z_lens + 0.2
for a, b in zip(zs, nz): k = a > z + .2; w[k] += b * ((X(a) - X(z[k])) / X(a)) ** 2                                        # weight of a lens in fixed physical rings
P(f"NWT26 addendum A1, {f}{' MUTATE' if MUT else ''}. All lenses: weighted mean redshift {np.average(z, weights=w):.3f}, median {np.median(z):.3f}"); B = []
for a, b in zip((8.5, 10.3, 10.6, 10.8), (10.3, 10.6, 10.8, 11.0)):
    k = (m >= a) & (m < b); B.append((0.0 if MUT else float(np.average(z[k], weights=w[k])), float(np.average(Mb[k], weights=w[k])))); P(f"  lens bin {a}-{b}: redshift {B[-1][0]:.3f}, baryons {B[-1][1]:.2e} Msun")
low = {n: max(mroot(lambda l: ex(a0, 10 ** l, n, OWN) - .02, 1, 9), mroot(lambda l: gas(a0, 10 ** l, n) - .05, -3, 9)) for n in (6, 8, 10)}; disc = {n: lim(1e10, .01, a0, .9) / En(2.5, n) for n in low}; W = {}
for tag, rows in (("frozen: 1e11 at z 0.2", [(.2, 1e11)]), ("1e11 at z 0.27", [(0.0 if MUT else .27, 1e11)]), ("bin 1", B[:1]), ("bin 2", B[1:2]), ("bin 3", B[2:3]), ("bin 4", B[3:]), ("all four bins", B)):
    for cut in (.9, .8): W[tag, cut] = {n: 100 * (min(min(lim(M, 1.0, a0, cut) / En(q, n) for q, M in rows), disc[n]) / low[n] - 1) for n in low}
    P(f"  {tag:24s} width of the window in xi, per cent, negative = shut | 90 per cent kept: " + ", ".join(f"n {n} {v:+.0f}" for n, v in W[tag, .9].items()) + " | 80 per cent kept: " + ", ".join(f"n {n} {v:+.0f}" for n, v in W[tag, .8].items()))
ref = {"canonical": {6: 10, 8: 90, 10: 190}, "alt": {6: -5, 8: 66, 10: 150}}[f]; ok = all(abs(W["frozen: 1e11 at z 0.2", .9][n] - v) < 3 for n, v in ref.items()); P(f"  control, NWT26R's widths returned: {'PASS' if ok else 'FAIL'}")
word = "SHUT" if max(W["all four bins", .9].values()) < 0 else "OPEN"; P(f"  all four bins at 90 per cent: {word}")
open(os.path.join(H, f"lens_redshift_{f}{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok and word == "SHUT" else 1)
