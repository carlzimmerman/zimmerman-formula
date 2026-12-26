"""SMD1, correction: WALLABY J130314-172514 is UGCA 320 = DDO 161, which the older ring store already holds. Q2 again without it, by each program as it was frozen. Reads only.
nice python3 -W ignore -B smd1_repeat.py first|second canonical|alt      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
import os, sys, csv
sys.dont_write_bytecode = True
who, f = sys.argv[1:3]; sys.argv = sys.argv[:1]; H = os.path.dirname(os.path.abspath(__file__)); TWICE = "WALLABY J130314-172514"
if who == "first":
    sys.path.insert(0, H); import numpy as np, smd1 as S
    Q = {r["name"]: r for r in csv.DictReader(open(os.path.join(S.REPO, "_external_data", "smd1", "speeds.csv")))}; D = S.load(); D["V"] = np.array([float(Q[n]["V"]) for n in D["name"]]); D["eV"] = np.array([float(Q[n]["eV"]) for n in D["name"]])
    E = S.cut(D, S.pick(D, hi=12.)); F = S.cut(E, E["name"] != TWICE); say = lambda t, r: print("  %-48s n %3d  slope %+.3f +- %.3f  from the law %+.1f, from the lag %+.1f  %s" % (t, r["n"], r["slope"], r["err"], r["law"], r["lag"], r["word"]), flush=True); print("[first program, %s]" % f)
    for t, e in (("Q2 as published", E), ("Q2 without the repeat", F)): say(t, S.read(e, f, np.random.default_rng(20261228 + len(E["x"])), M=1000))
    for t, (e, k, o) in S.rows(F).items():
        if k.sum() < 15 or k.sum() == len(k) and not o and e is F: continue
        say(t, S.read(S.cut(e, k), f, np.random.default_rng(3), o, M=300))
else:
    sys.path.insert(0, os.path.join(H, "second_program")); import smd1b as B
    d = B.table("Q2"); V, eV = B.speeds(d); k = d["name"] != TWICE; o = B.Reading(*B.cut(d, V, eV, k), f, seed=B.seed("Q2", f)).read(1000); print("[second program, %s]" % f); print(B.show("Q2 without the repeat", o), flush=True)
    for n, keep, kw in B.ways(d): print(B.show(n, B.Reading(*B.cut(d, V, eV, k & keep), f, seed=B.seed("Q2", f, n), **kw).read(300), o["word"]), flush=True)
