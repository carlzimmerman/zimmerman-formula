#!/usr/bin/env python3
"""SYN11A part 4, POST HOC (DEPARTURES D4), sets no word: the window in xi for this join (no lambda, so no share of growth from it).
    python3 -B syn11a_window.py canonical ; python3 -B syn11a_window.py alt  -> syn11a_window_<footing>.out ; exit 0 iff NWT26R's own edges return when its lambda share is put in.
    MUTATE: range term taken without its power of K in the lens limit (reach does not shrink); the control fails, exit 1.
Uses NWT26R's pass_check.py functions and NWT26 addendum A1's lens-bin recipe read-only (credit). Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import functools, os, sys
import numpy as np
sys.dont_write_bytecode = True
MUT = "MUTATE" in sys.argv[2:]; f = sys.argv[1]; H = os.path.dirname(os.path.abspath(__file__)); N = os.path.join(H, "..", "..", "NWT_new_ways_to_a_theory"); D = os.path.join(N, "NWT26R_blind_review"); OUT = []
argv = sys.argv; sys.argv = [argv[0]]
def P(s): print(s, flush=True); OUT.append(s)
s = open(os.path.join(D, "pass_check.py")).read(); G = {"__file__": os.path.join(D, "pass_check.py"), "__name__": "y"}; exec(compile(s[:s.index("LIM = {}")], "pass-part", "exec"), G)
En, ex, gas, mroot, OWN, ZERO = [G[k] for k in ("En", "ex", "gas", "mroot", "OWN", "ZERO")]; a0 = G["A0"][f]; lim = functools.lru_cache(None)(G["lim"]); Ez = (lambda z, n: 1.0) if MUT else En
a = open(os.path.join(N, "NWT26_shrinking_reach", "lens_redshift_check.py")).read(); i, j = a.index("L = np.load("), a.index("low = {n:"); g = {"np": np, "os": os, "R": os.path.join(H, "..", "..", ".."), "MUT": False, "P": P, "f": f}; exec(compile(a[i:j], "bins", "exec"), g); B = g["B"]
P(f"SYN11A window, {f}. POST HOC, unreviewed inputs (the lens redshifts are the NWT session's estimate); no word depends on it")
FRO = {"canonical": {6: 1.59e4, 8: 1.29e4, 10: 1.05e4}, "alt": {6: 1.44e4, 8: 1.17e4, 10: 9.5e3}}[f]; res = {}
gl = {n: mroot(lambda l: gas(a0, 10 ** l, n) - .05, -3, 9) for n in FRO}; gr = {n: mroot(lambda l: ex(a0, 10 ** l, n, ZERO) - .02, 1, 9) for n in FRO}; own = {n: mroot(lambda l: ex(a0, 10 ** l, n, OWN) - .02, 1, 9) for n in FRO}; disc = {n: min(lim(M, .01, a0, .9) / Ez(2.5, n) for M in (1e10, 1e11)) for n in FRO}
for n in FRO: P(f"  n {n:2d}: growth asks xi >= {gr[n]:.3g} (with NWT26R's lambda share {own[n]:.3g}); gas xi >= {gl[n]:.3g}; discs xi <= {disc[n]:.3g}; frozen xi {FRO[n]:.3g} may fall by a factor {FRO[n] / max(gr[n], gl[n]):.2f} before T4 fails ({'growth' if gr[n] > gl[n] else 'gas'} first) and rise by {disc[n] / FRO[n]:.2f} before T8 fails")
for tag, rows in (("one galaxy, 1e11 Msun at z 0.2", [(.2, 1e11)]), ("four bins together", B)):
    for cut in (.9, .8):
        o = []
        for n in FRO:
            hi, w = min((lim(M, 1.0, a0, cut) / Ez(q, n), "lenses") for q, M in rows); hi, w = min((hi, w), (disc[n], "discs")); lo = max(gr[n], gl[n]); res[tag, cut, n] = 100 * (hi / lo - 1); o.append(f"n {n}: {lo:.3g} to {hi:.3g} ({res[tag, cut, n]:+.0f}, top {w})")
        P(f"  {tag}, {100 * cut:.0f} per cent kept at 1 Mpc: " + "; ".join(o))
P("  each bin alone, 90 per cent kept, width per cent: " + "; ".join(f"bin {k + 1} (z {q:.2f}, {M:.1e}): " + ", ".join(f"n {n} {100 * (min(lim(M, 1.0, a0, .9) / Ez(q, n), disc[n]) / max(gr[n], gl[n]) - 1):+.0f}" for n in FRO) for k, (q, M) in enumerate(B)))
ref = {"canonical": {6: 10, 8: 90, 10: 190}, "alt": {6: -5, 8: 66, 10: 150}}[f]; got = {n: 100 * (min(lim(1e11, 1.0, a0, .9) / Ez(.2, n), disc[n]) / max(own[n], gl[n]) - 1) for n in FRO}; ok = all(abs(got[n] - v) < 3 for n, v in ref.items())
P(f"  control, NWT26R's widths with its lambda share: {'PASS' if ok else 'FAIL'} " + ", ".join(f"n {n} {got[n]:+.0f} ({ref[n]:+d})" for n in FRO))
open(os.path.join(H, f"syn11a_window_{f}{'_MUTATE' if MUT else ''}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if ok else 1)
