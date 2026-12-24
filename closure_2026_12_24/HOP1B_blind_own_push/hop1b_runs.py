"""HOP1B, part A: voting runs and rows; every run is stored as it lands. python3 -W ignore -B hop1b_runs.py N set [set ...]; sets: vote a b c d e x60 s0 half. Information only; adopts nothing."""
import json, sys, time; from multiprocessing import Pool; from hop1b_lib import *
G4 = [(X, i) for X in (34., 20.) for i in (1, 2, 4, 5)]; HEAVY = (1e11, 3e11)
SET = dict(vote={}, a=dict(s=1.), b=dict(s=.25), c=dict(alone=1.), d=dict(seed=2), e=dict(n1=16000), x60={}, s0=dict(s=0.), half=dict(alone=1., half=1.))
def jobs(t):
    if t == "vote": return [(t, f, M, X, i) for i in (1, 4, 2, 5, 0, 3) for X in (20., 34.) for M in (3e11, 1e11, 1e10, 1e9) for f in Q.A0]
    if t == "x60": return [(t, f, M, 60., i) for M in HEAVY for i in (1, 2, 4, 5) for f in Q.A0]
    return [(t, f, M, X, i) for M in HEAVY for X, i in G4 for f in Q.A0]
def path(a): return BIG + "/gal/%s_%s_%g_%g_%d.json" % a
def job(a):
    if os.path.exists(path(a)): return a, None
    r = galaxy(*a[1:], **SET[a[0]]); q = path(a) + ".tmp"; json.dump(r, open(q, "w")); os.replace(q, path(a)); return a, r
if __name__ == "__main__":
    with Pool(int(sys.argv[1])) as p:
        for a, r in p.imap_unordered(job, sum((jobs(t) for t in sys.argv[2:]), [])):
            if r: print(*a, "on" if r["on"] else "OFF", "%+.3f at %.0f, R/2 %+.3f, R %+.3f, strangers left %.3f, free %.3f, %.0f s" % (r["worst"], r["at"], r["half"], r["edge"], r["str_in"], r["free"], r["sec"]), flush=True)
