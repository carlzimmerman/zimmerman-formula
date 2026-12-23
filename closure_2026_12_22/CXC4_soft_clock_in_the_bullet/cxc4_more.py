"""CXC4, amendment A4: settings of KWH1's list that the Bullet had not been asked about. No vote.
  python3 -W ignore -B cxc4_more.py run NPROC [2700|4740] | read
Everything but the list is cxc4.py's. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cxc4 as Q
def spec():
    b0 = dict(kind="soft", m=.015, dx=1., fgas=.17, ml=1., vote=False, b=.3)
    return {"mu%g_th%g_%s_b300_v%d" % (mu, th, f, v): dict(b0, mu=mu, th=th, foot=f, v=v) for v in (2700, 4740) for mu, th in ((5., .95), (10., .8), (3.5, .8)) for f in Q.A0}
if __name__ == "__main__":
    A = sys.argv[1:]; LG = []
    def out(x=""): print(x, flush=True); LG.append(x)
    if A[0] == "run": Q.many({k: s for k, s in spec().items() if len(A) < 3 or s["v"] == int(A[2])}, int(A[1]))
    if A[0] == "read":
        D = Q.load(); out("300 kpc off, from above: theta 0.95 at 5 per Mpc, theta 0.8 at 10 and 3.5 per Mpc")
        for k in spec(): out("  " + (Q.line(D[k]) if k in D else "%-34s not run" % k))
        out("CXC4 A4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/cxc4_more.out", "w").write("\n".join(LG) + "\n")
