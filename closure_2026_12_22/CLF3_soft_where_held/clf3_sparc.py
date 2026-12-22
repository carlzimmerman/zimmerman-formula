"""CLF3 step 2: do the halos reach as far as rotation curves are measured? python3 -B clf3_sparc.py <theta>. Rules FROZEN_CRITERIA.md section 4. Needs halo_<theta>.npz (clf3_halo.py table).
(a) the frozen count: last measured point beyond the edge R(M_b) of a round point body. (b) stricter, DEPARTURES.md D3: the same definition of R with the galaxy's OWN measured pull. The halo is ended right at the last point, the choice kindest to the idea, and every measured point must have u >= u1(S)."""
import sys, os; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
from clf3_term import *
th = float(sys.argv[1]); SC = os.environ["CLF3_SCRATCH"]; D = os.path.join(REPO, "real_research", "data"); KPC = 3.0856776e19; KM = 6.6743e-11 * 1.98892e30 / KPC ** 2; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); MU = (6.3, 10, 16, 25, 40); L = []; T = {}; G = []
def P(s): L.append(s); print(s, flush=True)
for line in open(D + "/SPARC_Lelli2016c.mrt"):
    t = line.split()
    if len(t) != 19: continue
    try: v = [float(q) for q in t[1:18]]; T[t[0]] = dict(inc=v[4], L=v[6], HI=v[12], Vf=v[14], Q=v[16])
    except ValueError: pass
for n, q in T.items():
    f = f"{D}/sparc_data/{n}_rotmod.dat"
    if q["Q"] > 2 or q["inc"] < 30 or not os.path.exists(f): continue
    a = np.loadtxt(f, comments="#", ndmin=2); a = a[a[:, 1] > 0]; G.append((n, (0.5 * q["L"] + 1.33 * q["HI"]) * 1e9, a[:, 0], a[:, 1]))
M = np.array([g[1] for g in G]); Rl = np.array([g[2][-1] for g in G]); P(f"theta {th:g}: {len(G)} galaxies of quality 1 or 2 with inclination 30 degrees or more, {sum(len(g[2]) for g in G)} points; M_b {M.min():.1e} to {M.max():.1e}; last point {Rl.min():.1f} to {Rl.max():.1f} kpc"); r3 = 52.7 * (M / 1e10) ** (1 / 3); P(f"rule 6's own edge: {int((Rl > r3).sum())} galaxies ({100*np.mean(Rl > r3):.1f} per cent) have their last point beyond it")
H = np.load(f"{SC}/halo_{th:g}.npz"); lnA, x, S, u, Ph, xc, Q, Sc = family(th); ok = np.isfinite(xc); lq, lx, ls = np.log(Q[ok]), np.log(xc[ok]), np.log(Sc[ok])
for f, a0 in A0.items():
    for mu in MU:
        k = mu / 1e3; m = KM * M / a0 * k * k; R = np.interp(np.log(m), H["lnm"], H["R"]) / k; out = Rl > R; fr = out.mean(); cap = []; ptc = pt = 0
        for i, (n, Mb, r, V) in enumerate(G):
            X = r * k; U = (V * 1e3) ** 2 / (r * KPC) / a0; q = m[i] / law(m[i] / X[-1] ** 2); c, sc = np.exp(np.interp(np.log(q), lq, lx)), np.exp(np.interp(np.log(q), lq, ls))
            if X[-1] > c: S0 = sc * 1.0; beyond = True
            else: w = np.sqrt(1 + q / m[i]) + 1; kq = np.sqrt(q); S0 = sc + 0.5 * kq * (np.log(w * w * m[i] / q) - np.log((c + kq) / (c - kq))); beyond = False
            d = np.concatenate([np.cumsum((0.5 * (U[1:] + U[:-1]) * np.diff(X))[::-1])[::-1], [0]]); g = U < u1of(S0 + d, th); cap.append((beyond or g.any(), g.mean())); ptc += g.sum(); pt += len(g)
        cap = np.array(cap, float); P(f"  {f:9s} mu {mu:4g}: (a) beyond the edge {int(out.sum()):3d} ({100*fr:4.1f} per cent) {'PASS' if fr <= 0.05 else 'FAIL'}   (b) own pull: {int(cap[:,0].sum()):3d} galaxies ({100*cap[:,0].mean():4.1f} per cent) with a point the law cannot hold, {100*ptc/pt:4.1f} per cent of points, {int((cap[:,1]>0.5).sum()):3d} galaxies with more than half {'PASS' if cap[:,0].mean() <= 0.05 else 'FAIL'}")
open(f"{HERE}/clf3_sparc_{th:g}.out", "w").write("\n".join(L) + "\n")
