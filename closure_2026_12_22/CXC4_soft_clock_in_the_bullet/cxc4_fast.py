"""CXC4, amendment A8: 5 per Mpc, 600 kpc off centre, seen from above, faster and slower than the one speed tried. No vote.
  python3 -W ignore -B cxc4_fast.py run NPROC [part] | read
Collision, search, views and misfit are cxc4_wide.py's and cxc4.py's, unchanged. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cxc4_wide as V
Q = V.Q
def spec():
    b0 = dict(kind="soft", m=.015, dx=1., fgas=.17, ml=1., vote=False, th=.5)
    return {"soft_mu5_%s_b600_v%d_above" % (f, v): dict(b0, mu=5., foot=f, b=.6, v=v, vf=vf, view="above") for v, vf in ((4900, 3.56), (3850, 3.03)) for f in ("canonical", "alt")}
def go(a): Q.BIG = V.W; return V.go(a)
if __name__ == "__main__":
    A = sys.argv[1:]; LG = []; Q.BIG = V.W
    def out(x=""): print(x, flush=True); LG.append(x)
    if A[0] == "run":
        have = Q.load(); todo = [(k, s) for k, s in spec().items() if k not in have and (len(A) < 3 or A[2] in k)]
        from multiprocessing import Pool
        with Pool(int(A[1]), maxtasksperchild=1) as p:
            for i, t in enumerate(p.imap_unordered(go, todo, chunksize=1)): print("%d/%d %s" % (i + 1, len(todo), t), flush=True)
    if A[0] == "read":
        D = Q.load(); out("5 per Mpc, 600 kpc off centre, from above, at three speeds; theta 0.5")
        for k in ["soft_mu5_%s_b600_v4740_above" % f for f in ("canonical", "alt")] + list(spec()): rr = D[k]["reads"] if k in D else []; out("  %-34s %s" % (k, "not run" if k not in D else "no scene: " + " ".join("%.2f:%.2f" % tuple(x) for x in D[k]["tried"]) if not rr else ("\n" + " " * 37).join(V.text(q) for q in rr)))
        out("CXC4 A8; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/cxc4_fast.out", "w").write("\n".join(LG) + "\n")
