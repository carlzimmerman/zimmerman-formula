"""CXC4, amendment A7: the gap in the list. 6.3 per Mpc at wide passes, 7 per Mpc at all. No vote.
  python3 -W ignore -B cxc4_seven.py edges | run NPROC [part] | read
Collision, search, views and misfit are cxc4_wide.py's and cxc4.py's, unchanged. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cxc4_wide as V
Q = V.Q
def spec():
    b0 = dict(kind="soft", m=.015, dx=1., fgas=.17, ml=1., vote=False, th=.5)
    L = ((6.3, .6, 2700, "above"), (7., .3, 2700, "side"), (7., .6, 2700, "above"), (6.3, .6, 4740, "above"), (7., .3, 2700, "above"), (6.3, .45, 2700, "above"), (6.3, .45, 2700, "side"), (7., .45, 2700, "above"), (7., .45, 2700, "side"))
    return {"soft_mu%g_%s_b%d_v%d_%s" % (mu, f, 1000 * b, v, w): dict(b0, mu=mu, foot=f, b=b, v=v, view=w) for mu, b, v, w in L for f in ("canonical", "alt")}
def go(a): Q.BIG = V.W; return V.go(a)
if __name__ == "__main__":
    A = sys.argv[1:]; LG = []; Q.BIG = V.W
    def out(x=""): print(x, flush=True); LG.append(x)
    if A[0] == "edges":
        for k, s in spec().items():
            if s["b"] == .3 and s["view"] == "side" or s["mu"] == 6.3 and s["v"] == 4740: (a, b), R = Q.pair(s); print("%-40s edges %.2f and %.2f Mpc" % (k, a["R"], b["R"]) if "R" in a else (k, R, sorted(a)))
    if A[0] == "run":
        have = Q.load(); todo = [(k, s) for k, s in spec().items() if k not in have and (len(A) < 3 or A[2] in k)]
        from multiprocessing import Pool
        with Pool(int(A[1]), maxtasksperchild=1) as p:
            for i, t in enumerate(p.imap_unordered(go, todo, chunksize=1)): print("%d/%d %s" % (i + 1, len(todo), t), flush=True)
    if A[0] == "read":
        D = Q.load(); out("6.3 per Mpc at wide passes, 7 per Mpc at all; theta 0.5")
        for k in spec(): rr = D[k]["reads"] if k in D else []; out("  %-38s %s" % (k, "not run" if k not in D else "no scene: " + " ".join("%.2f:%.2f" % tuple(x) for x in D[k]["tried"]) if not rr else ("\n" + " " * 41).join(V.text(q) for q in rr)))
        out("CXC4 A7; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/cxc4_seven.out", "w").write("\n".join(LG) + "\n")
