"""CXC4, amendment A2: the page's own offsets seen from the side. No vote.
  python3 -W ignore -B cxc4_side.py run NPROC [part] | read
Collision, search and misfit are cxc4_wide.py's and cxc4.py's, unchanged. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, glob, shutil
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cxc4_wide as V
Q = V.Q
def spec():
    r = {}; b0 = dict(m=.015, dx=1., fgas=.17, ml=1., vote=False, view="side")
    for v in (4740, 2700):
        for b in (.3, .15):
            for R in (.35, .5): r["local_R%g_b%d_v%d_side" % (R, 1000 * b, v)] = dict(b0, kind="local", R=R, b=b, v=v)
    r["local_R0.7_b300_v4740_side"] = dict(b0, kind="local", R=.7, b=.3, v=4740)
    for mu in (5., 3.5, 8., 6.3):
        for foot in Q.A0: r["soft_mu%g_%s_b300_v4740_side" % (mu, foot)] = dict(b0, kind="soft", mu=mu, th=.5, foot=foot, b=.3, v=4740)
    for v, M in ((2700, (6.3, 8., 5., 10., 3.5)), (4740, (10.,)), (2700, (5.5, 6.)), (4740, (5.5, 6.))):
        for mu in M:
            for foot in Q.A0: r["soft_mu%g_%s_b300_v%d_side" % (mu, foot, v)] = dict(b0, kind="soft", mu=mu, th=.5, foot=foot, b=.3, v=v)
    return r
def go(a):
    os.nice(3); Q.BIG = V.W; Q.one = V.one; Q.look = lambda S: V.look0(V.side(S))
    try: return Q.do(*a)
    except Exception: import traceback; return "FAILED %s: %s" % (a[0], traceback.format_exc()[-600:])
if __name__ == "__main__":
    A = sys.argv[1:]; LG = []
    def out(x=""): print(x, flush=True); LG.append(x)
    if A[0] == "run":
        for f in glob.glob(V.BIG + "/halo_*_g0.17_m1.npz"):
            if not os.path.exists(V.W + "/" + os.path.basename(f)): shutil.copy(f, V.W)
        Q.BIG = V.W; have = Q.load(); todo = [(k, s) for k, s in spec().items() if k not in have and (len(A) < 3 or A[2] in k)]
        from multiprocessing import Pool
        with Pool(int(A[1]), maxtasksperchild=1) as p:
            for i, t in enumerate(p.imap_unordered(go, todo, chunksize=1)): print("%d/%d %s" % (i + 1, len(todo), t), flush=True)
    if A[0] == "read":
        Q.BIG = V.W; D = Q.load()
        for t, f in (("the clock that is soft where it is held, canonical", "_canonical_"), ("the same, alt", "_alt_"), ("form B's own clock, n = 1", "local_")):
            out(t + ", from the side")
            for k in spec():
                if f in k: rr = D[k]["reads"] if k in D else []; out("  %-34s %s" % (k, "not run" if k not in D else "no scene: " + " ".join("%.2f:%.2f" % tuple(x) for x in D[k]["tried"]) if not rr else ("\n" + " " * 37).join(V.text(q) for q in rr)))
            al = [q for k in spec() if f in k and k in D for q in D[k]["reads"] if q["score"]["main"]]; no = [q for q in al if q["score"]["main"]["word"] != "SHUT"]
            if al: out("  %d readings, %d SHUT, least misfit %.1f%s\n" % (len(al), len(al) - len(no), min(q["score"]["main"]["c"] for q in al), "; the others pass at " + ", ".join("%.0f" % q["near"] for q in sorted(no, key=lambda q: q["near"])) + " kpc" if no else ""))
        out("CXC4 A2; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/cxc4_side.out", "w").write("\n".join(LG) + "\n")
