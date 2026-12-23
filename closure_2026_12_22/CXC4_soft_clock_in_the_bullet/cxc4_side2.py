"""CXC4, amendment A2, large halos: form B's own clock (n = 1) of 0.7, 1 and 1.5 Mpc seen from the side. No vote.
  python3 -W ignore -B cxc4_side2.py run NPROC | read
Everything but the list is cxc4_side.py's. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, glob, shutil
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cxc4_side as D
V, Q = D.V, D.Q
def spec():
    b0 = dict(m=.015, dx=1., fgas=.17, ml=1., vote=False, view="side")
    return {"local_R%g_b%d_v%d_side" % (R, 1000 * b, v): dict(b0, kind="local", R=R, b=b, v=v) for R, b, v in ((1., .3, 4740), (.7, .3, 2700), (1., .3, 2700), (1.5, .3, 4740), (.7, .15, 4740), (1., .15, 4740))}
def go(a): return D.go(a)
if __name__ == "__main__":
    A = sys.argv[1:]; LG = []
    def out(x=""): print(x, flush=True); LG.append(x)
    if A[0] == "run":
        for f in glob.glob(V.BIG + "/halo_*_g0.17_m1.npz"):
            if not os.path.exists(V.W + "/" + os.path.basename(f)): shutil.copy(f, V.W)
        Q.BIG = V.W; have = Q.load(); todo = [(k, s) for k, s in spec().items() if k not in have]
        from multiprocessing import Pool
        with Pool(int(A[1]), maxtasksperchild=1) as p:
            for i, t in enumerate(p.imap_unordered(go, todo, chunksize=1)): print("%d/%d %s" % (i + 1, len(todo), t), flush=True)
    if A[0] == "read":
        Q.BIG = V.W; E = Q.load(); out("form B's own clock, n = 1, large halos, from the side")
        for k in spec():
            rr = E[k]["reads"] if k in E else []; out("  %-30s %s" % (k, "not run" if k not in E else "no scene: " + " ".join("%.2f:%.2f" % tuple(x) for x in E[k]["tried"]) if not rr else ("\n" + " " * 33).join(V.text(q) for q in rr)))
        out("CXC4 A2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/cxc4_side2.out", "w").write("\n".join(LG) + "\n")
