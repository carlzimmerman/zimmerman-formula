#!/usr/bin/env python3
"""TTG1 G8, H2b second half, at every epoch (DEPARTURES.md D17): the full reduced operator lambda + 2 k^2/V, V = T_eta_eta/2, on the field that is really there at that epoch.
The range term grows like E(z)^n, so 2k^2/V is LARGEST today: the scan's "positive by 1e8" is the best case. Reviewer A held the field at the shape it has without the range term and found zero modes at z 5 to 30.
For given matter the static field is the lowest point of   F[phi] = Int (4/V)(lap(phi - phi_N))^2 + 2 W_Q(|D K phi|)   (phi_N Newton's potential of ordinary matter). Both parts are >= 0 and the first is coercive, so a lowest field exists for
every matter distribution and every V > 0, and there the second variation cannot be negative. What can go wrong is two answers, with a jump between them: V is followed up and down again. (It does go wrong in one of the six; real galaxies: ttg1_two.py.)
    python3 -B ttg1_early.py case <grid> <mean X> "<kind>" <lo> <hi> <file.json>     one mixture, V = 10^lo ... 10^hi per pc^2 in decades, up and down
    TTG1_SCRATCH=... python3 -B ttg1_early.py table [MUTATE]                          -> ttg1_early.out ; exit 1 if a line fails. MUTATE = field held at the shape without the range term: must fail.
Information only; footings never pooled (V covers both; the near length used is canonical's). kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json, time, glob
sys.dont_write_bytecode = True
for v in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS"): os.environ.setdefault(v, "2")
from ttg1_static import *
XI_ = {("canonical", 8): 1.29e4, ("alt", 8): 1.17e4, ("canonical", 10): 1.05e4, ("alt", 10): 9.5e3}; H1 = 67400 / 2.99792458e8 / 1e6                                                      # 1/pc
def zof(V, foot, n): E = (V / (9 * XI_[foot, n] * H1 ** 2)) ** (1 / n); return max(((E * E - 0.685) / 0.315), 1e-9) ** (1 / 3) - 1
def grad_law(y):
    """functional derivative of Int 2 W_Q(|D K phi|), key live, at the field of y (checked against differences of the energy below)"""
    ch = y.V0.T @ (-y.D @ y.fl); chi0 = y.V0 @ (np.exp(y.w0) * ch); h = np.diff(y.tau); tw = np.zeros(len(y.tau)); tw[:-1] += h / 2; tw[1:] += h / 2; I = (tw[:, None] * y.dchi * y.g).sum(0); return 2 * (chi0 + 0.5 * y.sm(y.D @ (y.l1 * np.sign(y.G0) * I), 0))
def energy(y, phN, V): r = y.D @ (y.D @ (y.p0 - phN)); return float(((4 / V) * r * r + 2 * wq(np.maximum(abs(y.g1), 1e-12))).sum() * y.L / y.N)
def lay(p0, y, lam): return Layer(y.Xm + y.D @ p0, BOX, lam, LC, 72, sub=8)
def matrices(y, V):
    H0, H, G, w, Vv = y.forms(0.0, 1e-8); n = len(w) - (1 if abs(w[-1]) < 1e-12 else 0); B = Vv[:, :n] * np.exp(-w[:n])[None]; dx = y.L / y.N; DB = y.D @ (y.D @ B); sc = np.exp(w[:n]); return (4 * H[:n, :n] + (8 / V) * (DB.T @ DB) * dx) * sc[:, None] * sc[None], 2 * G[:n, :n] * sc[:, None] * sc[None], B, sc
def lowest(y, V): A, G, B, sc = matrices(y, V); return float(eigh(A, G, eigvals_only=True, subset_by_index=[0, 0])[0]) / 2                                                            # lambda + 2k^2/V, in units of the law's own energy per gradient
def solve(y, phN, V, lam, it=60, tol=1e-6):
    """Newton steps down the energy F"""
    F = energy(y, phN, V); dx = y.L / y.N; d4 = lambda f: y.D @ (y.D @ (y.D @ (y.D @ f)))
    for i in range(it):
        A, G, B, sc = matrices(y, V); g = B.T @ ((8 / V) * d4(y.p0 - phN) + grad_law(y)) * dx * sc; ev = float(eigh(A, G, eigvals_only=True, subset_by_index=[0, 0])[0]); d = B @ (-np.linalg.solve(A + max(0.0, -1.2 * ev + 1e-12) * G, g) * sc); d -= d.mean(); t = 1.0
        while True:
            y1 = lay(y.p0 + t * d, y, lam); F1 = energy(y1, phN, V)
            if F1 <= F + 1e-13 * abs(F) or t < 1e-3: break
            t /= 2
        ch = float(np.sqrt(np.mean((t * (y.D @ d)) ** 2))); y, F = y1, F1
        if ch < tol: break
    return y, i + 1, ch
if __name__ == "__main__" and sys.argv[1:2] == ["case"]:
    N, X, kind, lo, hi, out = int(sys.argv[2]), float(sys.argv[3]), eval(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]), sys.argv[7]; lam = Lam(LO["canonical"], HI, XC); y0 = Layer(field(kind, X, N), BOX, lam, LC, 72, sub=8); phN = y0.p0.copy(); t0 = time.time(); r = np.random.default_rng(1); d = np.cos(2 * np.pi * np.arange(N) / N + r.uniform(0, 6)) * 50; e = 1e-3; law = lambda p: float((2 * wq(np.maximum(abs(lay(p, y0, lam).g1), 1e-12))).sum() * BOX / N)
    o = dict(kind=list(kind), X=float(y0.Xm), N=N, slope_check=float((grad_law(y0) @ d * BOX / N) / ((law(phN + e * d) - law(phN - e * d)) / (2 * e)) - 1), up=[], down=[]); Vs = 10 ** np.arange(lo, hi + 0.01, 1.0); y, keep = y0, {}; rms = lambda q: float(np.sqrt(np.mean((q.D @ q.p0) ** 2)))
    for V in Vs: held = lowest(y0, V); y, it, ch = solve(y, phN, V, lam); keep[V] = y; o["up"].append(dict(V=V, held=held, solved=lowest(y, V), steps=it, last=ch, pull=rms(y), pull0=rms(y0), X=(float(y.X0.min()), float(y.X0.max())))); json.dump(o, open(out, "w"), indent=1)
    y = lay(0 * phN, y0, lam)                                                                                                                                                       # downward start: no field of ordinary matter at all
    for V in Vs[::-1]: y, it, ch = solve(y, phN, V, lam); a = keep[V]; o["down"].append(dict(V=V, solved=lowest(y, V), steps=it, last=ch, gap=float(np.sqrt(np.mean((y.D @ (y.p0 - a.p0)) ** 2))) / max(rms(a), 1e-12), dF=energy(y, phN, V) / energy(a, phN, V) - 1)); json.dump(o, open(out, "w"), indent=1)
    o["done"] = time.time() - t0; json.dump(o, open(out, "w"), indent=1); print(kind, X, f"{o['done']:.0f} s"); sys.exit(0)
if __name__ == "__main__" and sys.argv[1:2] == ["table"]:
    MUT = "MUTATE" in sys.argv; OUT, BAD = [], []
    def P(s=""): print(s, flush=True); OUT.append(str(s))
    def check(n, ok, m):
        P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
        if not ok: BAD.append(n)
    P(f"TTG1 G8, H2b second half at every epoch{' MUTATE (field held at the shape without the range term)' if MUT else ''}. Information only; kappa = 1/2 FITTED"); D = [json.load(open(f)) for f in sorted(glob.glob(os.path.join(os.environ["TTG1_SCRATCH"], "early_*.json")))]; D = [d for d in D if "done" in d]
    check("slope_of_energy", max(abs(d["slope_check"]) for d in D) < 1e-3, f"the energy's written derivative against differences: off by at most {max(abs(d['slope_check']) for d in D):.1e}"); worst = []
    for d in D:
        k = "held" if MUT else "solved"; m = min(d["up"], key=lambda q: q[k]); neg = next((q for q in d["up"] if q["held"] < 0), None); gap = max((q["gap"] for q in d["down"]), default=float("nan")); dn = min((q["solved"] for q in d["down"]), default=float("nan")); worst.append((m[k], dn, gap)); z = lambda V: f"z {zof(V, 'canonical', 8):.1f} / {zof(V, 'alt', 8):.1f} (n 8), {zof(V, 'canonical', 10):.1f} / {zof(V, 'alt', 10):.1f} (n 10)"
        P(f"{d['kind']}, mean X {d['X']:.3f}: V 1e{math.log10(d['up'][0]['V']):+.1f} to 1e{math.log10(d['up'][-1]['V']):+.1f} per pc^2; lowest value, field held {min(q['held'] for q in d['up']):+.4f}" + (f" (first below zero at V {neg['V']:.0e}, {z(neg['V'])})" if neg else "") + f", field solved {min(q['solved'] for q in d['up']):+.4f}; coming back from no field {dn:+.4f}, largest difference of the two answers {gap:.1e}; pull left at the top {d['up'][-1]['pull'] / d['up'][-1]['pull0']:.3f} of Newton's")
    check("H2b_every_epoch", min(min(a, 9 if MUT else b) for a, b, _ in worst) > 0, f"full operator, {len(D)} dense mixtures, canonical z from {zof(min(d['up'][0]['V'] for d in D), 'canonical', 10):.1f} (n 10) up: lowest value {min(a for a, _, _ in worst):+.4f} going up, {min(b for _, b, _ in worst):+.4f} coming down (line: above 0)")
    for d in D:
        for q, a in zip(d["down"], d["up"][::-1]):
            if q["gap"] > 0.01: P(f"   TWO ANSWERS, {d['kind']}, mean X {d['X']:.3f}, V {q['V']:.0e}: fields differ by {100 * q['gap']:.0f} per cent of the pull; lowest values {a['solved']:+.3f} (going up) and {q['solved']:+.3f} (coming down); energy of the second over the first {q['dF']:+.1e}")
    check("one_answer", max(g for _, _, g in worst) < 0.01, f"the two ways round give the same field in {sum(g < 0.01 for _, _, g in worst)} of {len(worst)} mixtures; largest difference {max(g for _, _, g in worst):.1e}")
    P(f"checks failed: {BAD}"); open(os.path.join(HERE, "ttg1_early" + ("_MUTATE" if MUT else "") + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
