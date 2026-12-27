"""CLS1 test D (FROZEN_CRITERIA.md 0d1c74c1dd, section 3D): two of test B's clusters sent through each other head on. Straight lines, meetings of the set between all their charges.
  python3 -W ignore -B cls1_d.py check | run FOOTING PAIR SPEED (PAIR 0 or 1; one crossing, stored) | grade (runs what is not stored)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from cls1_lib import *
LG = []; P = lambda s="": (print(s, flush=True), LG.append(s))
def through(A, B, u, law, m, gap=3000., steps=120):
    """A, B: dict(x, v, calm, kind, rest), each about its own middle and at rest as a whole. B comes from -gap along x at speed u. Returns the speed against each other after the pass over before, over the cold part inside 300 kpc of each too, and what met"""
    n = len(A["x"]); x = np.concatenate([A["x"], B["x"]]); v = np.concatenate([A["v"], B["v"]]).astype(float); s0 = np.r_[np.zeros(n, bool), np.ones(len(B["x"]), bool)]; v[s0, 0] += u; calm = np.r_[A["calm"], B["calm"]].copy(); law.born(len(x)); law.kind[:] = np.r_[A["kind"], np.where(B["kind"] > 0, B["kind"] + A["kind"].max(), 0)]; law.rest[:] = np.r_[A["rest"], B["rest"]]; law.settled[:] = law.rest; law.up()
    r = np.r_[np.linalg.norm(A["x"], axis=1), np.linalg.norm(B["x"], axis=1)]; core = r < 300; V = lambda k: v[k & s0, 0].mean() - v[k & ~s0, 0].mean(); v0, c0, n0 = V(r >= 0), V(core), calm.sum(); dt = 2 * gap / u / steps; y = x.copy()
    for k in range(steps):
        y[s0, 0] = x[s0, 0] - gap + (k + .5) * dt * u; at = np.flatnonzero(calm)
        if len(at) < 2: break
        rho, nb = law.density(y, m, at); q = law.kx * rho * dt > 1e-6; law.meet(y, v, calm, m, at[q], rho[q], nb[q], dt, None)
    return dict(lost=1 - V(r >= 0) / v0, core=1 - V(core) / c0, calm0=n0 / len(x), calm0core=float(np.r_[A["calm"], B["calm"]][core].mean()), calm1=calm.sum() / len(x), soft=law.n["soft"], off=law.n["strange"], broke=law.n["broke"], kept=law.n["kept"])
def end(k, f, s, tag="N"):
    z = np.load(path(k, f, s, tag) + "_end.npz"); one = z["cold"] & (z["m"] < 1.5 * z["m"][z["cold"]].min()); x = z["x"][one] - z["body"][:3]; r = np.linalg.norm(x, axis=1); q = r < 2000; c = x[q & (r < 500)]; v = z["v"][one][q]; v = v - v[np.linalg.norm(x[q], axis=1) < 500].mean(0); return dict(x=x[q].astype(float), v=v - v.mean(0), calm=z["calm"][one][q], kind=z["kind"][one][q], rest=z["rest"][one][q]), float(z["m"][one][0])
def crossing(f, i, u):
    """one crossing of pair i, stored, so that it is run once and several can run side by side (D12)"""
    q = os.path.dirname(os.path.dirname(path("xcop", f, 12, "N"))) + "/d/%s_%d_%d.json" % (f, i, u)
    if os.path.exists(q): return json.load(open(q))
    (A, m), (B, _) = (end(k, f, STARTS[k][i]) for k in KD); o = {k: float(z) for k, z in through(A, B, u, Law(foot=f), m).items()}; os.makedirs(os.path.dirname(q), exist_ok=True); json.dump(o, open(q + ".part", "w")); os.replace(q + ".part", q); return o
if __name__ == "__main__":
    if sys.argv[1] == "run": print(sys.argv[2:], crossing(sys.argv[2], int(sys.argv[3]), float(sys.argv[4]))); sys.exit()
    if sys.argv[1] == "check":
        g = np.random.default_rng(2); BAD = []; ok = lambda c, s: (P(("PASS " if c else "FAIL ") + s), BAD.append(s) if not c else None); n = 60000; L = 1000.; m = 1e9; rho = n * m / (4 * L ** 3)
        for u, t in ((3000., "break"), (600., "touch")):      # B, a block 1000 long, crosses A, a slab 1000 long; A and B 2000 wide, read well inside
            mk = lambda: dict(x=(g.random((n, 3)) - .5) * [L, 2 * L, 2 * L], v=np.zeros((n, 3)), calm=np.ones(n, bool), kind=np.ones(n, np.int64), rest=np.zeros(n, bool)); A, B = mk(), mk(); law = Law(); s0 = np.r_[np.zeros(n, bool), np.ones(n, bool)]; law.born(2 * n); law.kind[:] = np.where(s0, 2, 1); law.up(); x = np.concatenate([A["x"], B["x"]]); v = np.zeros((2 * n, 3)); v[s0, 0] = u; calm = np.ones(2 * n, bool); K = 200; dt = 2.4 * L / u / K; y = x.copy()
            for k in range(K): y[s0, 0] = x[s0, 0] - 1.2 * L + (k + .5) * dt * u; at = np.flatnonzero(calm); r_, nb = law.density(y, m, at); law.meet(y, v, calm, m, at, r_, nb, dt, None)
            inn = (np.abs(x[:, 1:]) < .8 * L).all(1); o = law.kx * rho * L / u
            if t == "break": w, h = 1 - calm[inn].mean(), 1 - math.exp(-o)
            else: w, h = 1 - (v[inn & s0, 0].mean() - v[inn & ~s0, 0].mean()) / u, 1 - math.exp(-o * law.q)
            ok(abs(w / h - 1) < .03, "two clouds of %.1e Msun/kpc^3 through each other at %.0f km/s: %s %.4f, textbook %.4f (0.03)%s" % (rho, u, "share that breaks" if t == "break" else "share of the speed lost", w, h, "; speed lost %.1e" % (1 - (v[s0, 0].mean() - v[~s0, 0].mean()) / u) if t == "break" else ", they drag"))
        P("ALL PASS" if not BAD else "%d FAILED" % len(BAD)); P(END); open(HERE + "/cls1_d_check.out", "w").write("\n".join(LG) + "\n"); sys.exit(bool(BAD))
    assert "ALL PASS" in open(HERE + "/cls1_d_check.out").read(); J = {}; P("Test D. The share of the speed against each other that the cold parts lose, all inside 2 Mpc and inside 300 kpc of each middle. Line: 0.03, 0.10\n")
    for f in FT:
        got = []
        for i in (0, 1):
            s = [STARTS[k][i] for k in KD]
            if not all(os.path.exists(path(k, f, q, "N") + "_end.npz") for k, q in zip(KD, s)): P("  %s, X-COP like %d with CLASH like %d: no ends" % (f, *s)); continue
            for u in (3000., 2000., 4500.):
                o = crossing(f, i, u); P("  %-9s X-COP like %d with CLASH like %d at %.0f km/s: lost %.4f, in the middles %.4f; calm before %.3f (middles %.3f), after %.3f; touches %d, held off between halos %d, breakings %d, settled kept %d" % (f, *s, u, o["lost"], o["core"], o["calm0"], o["calm0core"], o["calm1"], o["soft"], o["off"], o["broke"], o["kept"])); got.append(o) if u == 3000. else None
        if got: z = max(max(abs(o["lost"]), abs(o["core"])) for o in got); w = "THEY PASS" if z <= .03 else "THEY DRAG" if z >= .1 else "STRAINED"; J[f] = dict(word=w, worst=z, pairs=len(got)); P("  WORD %s: %s, worst %.4f, %d of 2 pairs\n" % (f, w, z, len(got)))
        else: P("  WORD %s: NOT EVALUABLE yet\n" % f)
    P(END); open(HERE + "/cls1_d.out", "w").write("\n".join(LG) + "\n"); json.dump(J, open(HERE + "/cls1_d.json", "w"), indent=1)
