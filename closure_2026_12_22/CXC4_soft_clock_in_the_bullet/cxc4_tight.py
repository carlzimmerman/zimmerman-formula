"""CXC4, after the fact: does it matter that the hold equation was solved to 2 to 4 per cent only in some runs? The same starts once more with a solver that goes on until 0.4 per cent. No vote.
  python3 -W ignore -B cxc4_tight.py run NPROC | read
Everything but the solver's stopping rule is cxc4.py's. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, glob, shutil, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); import cxc4 as Q
P, C, f_, d_, G = Q.P, Q.C, Q.f_, Q.d_, Q.G; W = Q.BIG + "/tight"; os.makedirs(W + "/cases", exist_ok=True)
class Tight(Q.Soft):
    def force(s):
        Q.L.Sim.force(s); N = s.N; sh = s.sh; first = s.psi is None
        if first: s.psi, s.nu, s.w, s.gc = np.zeros(N, np.float32), np.ones(N, np.float32), np.ones(N, np.float32), np.empty(3 * N, np.float32)
        mu, th, a0 = s.clk; b = (4 * np.pi * G * s.rc).astype(np.float32)
        if first: s.psi[:] = b / mu ** 2 * .5
        for k in range(400 if first else 150):
            C.coefs(*sh, f_(s.dx), P(s.psi), f_(mu), f_(th), f_(a0), f_(1. if first and k == 0 else .6), P(s.nu), P(s.w)); res = C.relax(*sh, f_(s.dx), P(s.psi), P(b), P(s.nu), P(s.w), f_(mu), f_(1.45), s.q)
            if k >= (20 if first else 1) and res < (.002 if first else .004): break
        s.res = res; s.worst = max(s.worst, res); C.minusgrad(*sh, P(s.psi), f_(s.dx), P(s.g), P(s.gc))
LIST = (("mu8_th0.8_canonical_b300_v2700", 2), ("mu10_th0.5_canonical_b300_v2700", 1), ("mu8_th0.5_canonical_b300_v2700", 2), ("mu5_th0.8_canonical_b300_v2700", 2))
def pick():
    D = Q.load(); r = {}
    for k, j in LIST: s = dict(D[k]["set"]); z = [q for q in D[k]["reads"] if q["score"]["main"]]; q = z[min(j, len(z) - 1)]; s["vf"] = q["vf"]; s["v"] = q["v"]; r[k + "_tight"] = (s, q)
    return r
def go(a):
    os.nice(3); Q.BIG = W; Q.Soft = Tight
    try: return Q.do(*a)
    except Exception: import traceback; return "FAILED %s: %s" % (a[0], traceback.format_exc()[-600:])
if __name__ == "__main__":
    A = sys.argv[1:]; LG = []
    def out(x=""): print(x, flush=True); LG.append(x)
    R = pick()
    if A[0] == "run":
        for f in glob.glob(Q.BIG + "/halo_*_g0.17_m1.npz"):
            if not os.path.exists(W + "/" + os.path.basename(f)): shutil.copy(f, W)
        todo = [(k, s) for k, (s, q) in R.items() if not os.path.exists(W + "/cases/" + k + ".json")]
        from multiprocessing import Pool
        with Pool(int(A[1]), maxtasksperchild=1) as p:
            for i, t in enumerate(p.imap_unordered(go, todo, chunksize=1)): print("%d/%d %s" % (i + 1, len(todo), t), flush=True)
    if A[0] == "read":
        out("the same start with the hold equation solved to 0.4 per cent (as it ran: to 1 per cent or until 25 rounds)")
        for k, (s, q) in R.items():
            p = W + "/cases/" + k + ".json"; z = q["score"]["main"]; t = "  %-40s as it ran: %4.0f km/s, misfit %.1f (mass %.1f) %s, worst residue %.4f" % (k[:-6], q["v"], z["c"], z["mass"], z["word"], q["res"])
            if os.path.exists(p):
                u = json.load(open(p))["reads"]
                for x in u: y = x["score"]["main"]; t += "; solved better: %4.0f km/s, %s, worst residue %.4f" % (x["v"], "misfit %.1f (mass %.1f) %s" % (y["c"], y["mass"], y["word"]) if y else "no reading", x["res"])
            else: t += "; solved better: not run"
            out(t)
        out("CXC4; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/cxc4_tight.out", "w").write("\n".join(LG) + "\n")
