#!/usr/bin/env python3
"""MGR1 bites: every check of mgr1.py is fed one planted fault; exactly the check aimed at must turn FAIL (and all must PASS without a fault). Same check code as the run.
  python3 -B mgr1_bites.py MGR1_SB1_STARS.npz        exit 0 if every fault is caught; writes only mgr1_bites.out"""
import os, sys, time
from multiprocessing import get_context
import numpy as np
import mgr1 as G, mgr1_core as C
t0 = time.time(); G.Z, G.PUB = dict(np.load(sys.argv[1])), G.published(); S, H, FT = C.S, C.H, C.FT; LOG, OK = [], True
def say(s): print(s, flush=True); LOG.append(s)
os.environ["LFL1_MUTATE"] = "2"; L2 = C.mod("lfl1_doubled", "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py"); os.environ.pop("LFL1_MUTATE")
def one(a):                                      # one build; "two" is the official curve scored with the halo masses doubled
    if a[0] == "two": C.H = L2.Halo(S)
    x = G.t1(a)[1]; C.H = H; return a[0], x
with get_context("fork").Pool(3) as p: Q = dict(p.imap_unordered(one, [("of", None, None, None, 0), ("two", None, None, None, 0), ("sb", None, 34.5, None, 0), ("rp", dict(o=G.IO), 34.5, None, 0), ("rv", dict(o=-G.IO), 34.5, None, 0), ("far", dict(o=1 / 3.3, i=1 / 3.3), None, None, 0)], chunksize=1))
of, sb, rp, rv, two, far = (Q[k] for k in ("of", "sb", "rp", "rv", "two", "far")); d = G.rings(); full, bare = G.t3(d), G.t3(d, C_=np.diag(d["e"] ** 2)); R = G.A_(rp["file"]["curve"]["R"])
v = [float(np.interp(15., x["curve"]["R"], x["curve"]["vc"])) for x in (rv, sb, rp)]; pF, pL = {f: S.curve("RMv", f, R)[100] for f in FT}, H.curve("3", "canonical", R)[100]
def run(**k):                                    # only the half of the checks whose input changed is run again; the other half is the run without a fault
    a = [k.get(x, y) for x, y in (("o", of), ("s", sb), ("dd", d), ("nf", .03))]; b = [k.get(x, y) for x, y in (("vv", v), ("f", pF), ("l", pL), ("fu", full), ("ba", bare))]; return (G.known(*a) if not k or set(k) & {"o", "s", "dd", "nf"} else base[:5]) + (G.muts(*b, R) if not k or set(k) & {"vv", "f", "l", "fu", "ba"} else base[5:])
base = run(); say("no fault: " + ", ".join(f"{n.split()[0]} {'PASS' if k else 'FAIL'}" for n, k in base)); OK &= all(k for _, k in base)
wr = dict(d, V=d["V"] + np.where(d["ceph"], 0., .5)); swap = dict(of, curve=far["curve"])
for n, aim, q in (("density length 3.3 kpc instead of 3 in the rebuilt official curve", "KA1", run(o=swap)), ("halo masses doubled (LFL1_MUTATE=2)", "KA2", run(o=two)), ("the stray bin kept in the diagnostic", "KA3", run(s=of)), ("common error 3.1 % instead of 3 %", "KA4", run(nf=.031)), ("giants' ring speeds shifted by 0.5 km/s", "KA5", run(dd=wr)),
                  ("sign of the density slope reversed in the repair", "M1", run(vv=[v[2], v[1], v[0]])), ("the 1.38e12 halo planted in place of form B", "M2", run(f={f: pL for f in FT})), ("form B planted in place of the halo", "M3", run(l=pF["canonical"])), ("shared errors kept where they should be dropped", "M4", run(ba=full))):
    bad = [x.split()[0] for x, k in q if not k]; g = bad == [aim]; OK &= g; say(f"fault: {n:<66} aimed at {aim:<4} turned FAIL: {', '.join(bad) or 'none'}   {'CAUGHT' if g else 'NOT AS AIMED'}")
say(f"{'all faults caught' if OK else 'PROBLEM'}; {time.time() - t0:.0f} s"); open(os.path.join(C.HERE, "mgr1_bites.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(0 if OK else 1)
