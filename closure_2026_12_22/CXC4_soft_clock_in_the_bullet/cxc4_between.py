"""CXC4, amendment A5: the ground between the two candidates, theta 0.4 and 0.25 at 5 and 6.3 per Mpc, 300 kpc off, 2,700 km/s, from the side and from above. No vote.
  python3 -W ignore -B cxc4_between.py edges | run NPROC [side|above] | read
Collision, search, views and misfit are cxc4_wide.py's and cxc4.py's, unchanged. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, glob, shutil
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cxc4_wide as V
Q = V.Q
def spec():
    b0 = dict(kind="soft", m=.015, dx=1., fgas=.17, ml=1., vote=False, b=.3, v=2700)
    return {"soft_mu%g_th%g_%s_b300_v2700_%s" % (mu, th, f, view): dict(b0, mu=mu, th=th, foot=f, view=view) for view in ("side", "above") for th, mu in ((.25, 6.3), (.4, 5.), (.25, 5.), (.4, 6.3)) for f in Q.A0}
def go(a): Q.BIG = V.W; return V.go(a)
if __name__ == "__main__":
    A = sys.argv[1:]; LG = []; Q.BIG = V.W
    def out(x=""): print(x, flush=True); LG.append(x)
    if A[0] == "edges":
        for k, s in spec().items():
            if s["view"] == "side": (a, b), R = Q.pair(s); print("%-44s edges %.2f and %.2f Mpc" % (k, a["R"], b["R"]) if "R" in a else (k, R, sorted(a)))
    if A[0] == "run":
        have = Q.load(); todo = [(k, s) for k, s in spec().items() if k not in have and (len(A) < 3 or s["view"] == A[2])]
        from multiprocessing import Pool
        with Pool(int(A[1]), maxtasksperchild=1) as p:
            for i, t in enumerate(p.imap_unordered(go, todo, chunksize=1)): print("%d/%d %s" % (i + 1, len(todo), t), flush=True)
    if A[0] == "read":
        D = Q.load(); out("theta between the two candidates, 300 kpc off at the start, 2,700 km/s")
        for k in spec(): rr = D[k]["reads"] if k in D else []; out("  %-44s %s" % (k, "not run" if k not in D else "no scene: " + " ".join("%.2f:%.2f" % tuple(x) for x in D[k]["tried"]) if not rr else ("\n" + " " * 47).join(V.text(q) for q in rr)))
        out("CXC4 A5; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/cxc4_between.out", "w").write("\n".join(LG) + "\n")
