"""FWT1, after the fact, no vote: does the cold charge of a small halo really come to rest at the threshold? GWP14's program and law, read only, on a faint galaxy whose halo holds far more than 12.5 times its stars.
  python3 -W ignore -B fwt1_settle.py <foot> <stars Msun> <supply> <growth>   -> one line.   Information only; adopts nothing; footings never pooled."""
import os, sys, math, time; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_23", "GWP14_drag_and_breaking"))
import numpy as np
foot, M, X, gr = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4]); t0 = time.time()
import gwp14_lib as W; Q = W.Q; Q.RH.update({M: 8 * (M / 1e11) ** .3}); fol, gro = Q.follow, Q.grown; S = []
def grown(f, m, lim, hist, *z, **y): return gro(f, m, lim, (X, gr, (3., 4.)), *z, **y)
def follow(s, t, *z, **y): S.append(s); return fol(s, t, *z, **y)
Q.follow, Q.grown = follow, grown; o = W.galaxy(foot, M, 0, equal=1, k=75., wb=900., graze=.15); s = S[0]
G, a0 = 4.30091e-6, dict(canonical=9.3603e-11, alt=1.1312e-10)[foot] * 3.0856776e13; R = np.sort(np.maximum(s.R, 1e-6)); i = np.argsort(s.R); mc = np.cumsum(s.m[i]); re = math.sqrt(12.5 * G * M / (.08 * a0)) if 0 else math.sqrt(G * 12.5 * M / (.0741 * a0))
rr = re * np.array([.5, 1., 2., 3., 5., 7., 10.]); D = np.array([np.interp(r, R, mc) * G / r ** 2 / a0 for r in rr]); sp = np.sqrt(s.v ** 2 + np.maximum(s.L2, 0) / s.R ** 2)
print("%-9s stars %.0e, supply %5.0f, growth %.1f: the law lets go at %.3f kpc; cold pull over a0 at %s times that: %s; threshold 0.0741; share of the charge inside 5 times at rest (under a tenth of the round speed) %.2f; %d shells, %.0f s" % (foot, M, X, gr, re, " ".join("%g" % (r / re) for r in rr), " ".join("%.3f" % d for d in D), float((s.m * (sp < .1 * math.sqrt(.0741 * a0 * 5 * re)))[s.R < 5 * re].sum() / s.m[s.R < 5 * re].sum()), len(s.R), time.time() - t0))
