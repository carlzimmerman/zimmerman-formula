"""CXC4, amendment A3: 10 per Mpc at 150 kpc and head on, seen from above. No vote.
  python3 -W ignore -B cxc4_ten.py run NPROC | read
Everything but the list is cxc4.py's. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cxc4 as Q
def spec():
    b0 = dict(kind="soft", m=.015, dx=1., fgas=.17, ml=1., vote=False, mu=10., th=.5)
    return {"mu10_th0.5_%s_b%d_v%d" % (f, 1000 * b, v): dict(b0, foot=f, b=b, v=v) for b in (.15, 0.) for f in Q.A0 for v in (2700, 4740)}
if __name__ == "__main__":
    A = sys.argv[1:]; LG = []
    def out(x=""): print(x, flush=True); LG.append(x)
    if A[0] == "run": Q.many(spec(), int(A[1]))
    if A[0] == "read":
        D = Q.load(); out("theta 0.5, 10 per Mpc, 150 kpc off and head on, from above")
        for k in spec(): out("  " + (Q.line(D[k]) if k in D else "%-34s not run" % k))
        out("CXC4 A3; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/cxc4_ten.out", "w").write("\n".join(LG) + "\n")
