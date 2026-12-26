"""LES1: is calm charge at rest on the law the state of least energy, round ordinary matter that is held in place? Numbers against the statement, before any proof in Lean.
Units G = a0 = 1. D0 = 0.0741, eps = 0.003 as in the action. W(|P|): dW/dp = E(D), D = 4 pi p.
 A  one place:  W(|P+Q|) - W(|P|) - w(P).Q >= 2 pi m |Q|^2, m = 1/(1 - D0 + eps), wherever the push at rest is at least the edge D0/(1-D0)
 B  round body, limited supply: the least energy found by a program that does not know the law
 C  a flat galaxy in three dimensions: charge moved about at random, gravity answering (Fourier), energy against the bound
 S  sabotages: a push weaker than the charge's own pull; places below the edge; eps above D0
  python3 -I les1_check.py -> les1_check.out.   Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ.setdefault(k, "2")
import numpy as np
from scipy.optimize import minimize
from scipy.fft import rfftn, irfftn, fftfreq, rfftfreq
PI = np.pi; LG, bad = [], []
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
class Push:
    """the push of the action on record as a table of E(D) and V(D) = int_0^D E; weak < 1 makes it weaker (sabotage)"""
    def __init__(s, D0=.0741, eps=.003, weak=None):
        s.D0, s.eps, s.weak = D0, eps, weak; s.E0 = D0 / (1 - D0); E = np.r_[0, np.linspace(1e-9, s.E0, 4000), np.geomspace(s.E0, 1e6, 60001)[1:]]; D = np.maximum(D0, E / (1 + E)) + eps * E; s.De, s.Ee = np.r_[0, D], np.r_[0, E]; s.Ve = np.r_[0, np.cumsum(.5 * (s.Ee[1:] + s.Ee[:-1]) * np.diff(s.De))]; s.m = 1 / (1 - D0 + eps)
    def E(s, D): return s.weak * D if s.weak else np.interp(D, s.De, s.Ee)
    def V(s, D):
        if s.weak: return s.weak * D * D / 2
        i = np.clip(np.searchsorted(s.De, D, side="right") - 1, 0, len(s.De) - 2); d = D - s.De[i]; sl = (s.Ee[i + 1] - s.Ee[i]) / np.maximum(s.De[i + 1] - s.De[i], 1e-300); return s.Ve[i] + s.Ee[i] * d + .5 * sl * d * d
    def W(s, p): return s.V(4 * PI * p) / (4 * PI)
    def flux(s, E): return (np.maximum(s.D0, E / (1 + E)) + s.eps * E) / (4 * PI)
def one_place(P, n=400000, seed=1, lo=1., hi=1e3):
    g = np.random.default_rng(seed); e = P.E0 * lo * np.exp(g.uniform(0, np.log(hi), n)); p = P.flux(e); u = g.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]; A = p[:, None] * u; Q = g.normal(size=(n, 3)); Q *= (p * np.exp(g.uniform(-6, 2, n)) / np.linalg.norm(Q, axis=1))[:, None]; near = g.random(n) < .3; Q[near] = -A[near] * g.uniform(.5, 1.2, near.sum())[:, None]
    gap = P.W(np.linalg.norm(A + Q, axis=1)) - P.W(p) - P.E(4 * PI * p) * (u * Q).sum(1); return gap / (2 * PI * (Q * Q).sum(1))
def rounds(P, Mb=1., Mc=3., n=90, R=6.):
    """shells out to R, where the push of the whole supply is still above the edge; C(r) = charge inside r, rising, Mc at R. Energy = push + gravity of all.
    The search is told the energy, the supply and the ordinary mass, not the law. Five different starts; the lowest end is taken"""
    r = np.geomspace(.05, R, n); h = np.gradient(r); b = r ** 3 / (r ** 3 + .3 ** 3) * Mb
    def en(C): return np.sum(h * (r * r * P.V(C / r ** 2) - (b + C) ** 2 / (2 * r * r)))
    def f(q): C = np.cumsum(q); return en(C), np.cumsum((h * (P.E(C / r ** 2) - (b + C) / r ** 2))[::-1])[::-1]
    ends = []
    for a in (.7, 1., 1.5, 2., 3.):
        q = np.diff(np.r_[0, r ** a]) / R ** a * Mc
        for _ in range(3): o = minimize(f, q, jac=True, method="SLSQP", bounds=[(0, Mc)] * n, constraints=[dict(type="eq", fun=lambda q: q.sum() - Mc, jac=lambda q: np.ones(n))], options=dict(maxiter=1500, ftol=1e-15)); q = np.maximum(o.x, 0); q *= Mc / q.sum()
        ends.append((en(np.cumsum(q)), q))
    e, q = min(ends, key=lambda x: x[0]); C = np.cumsum(q); return r, b, C, (b + C) / r ** 2, e, en, [x[0] for x in ends]
def flat(P, n=96, L=12., seed=3, trials=12, below=False):
    """pull g = -grad phi of a flattened logarithmic well; calm charge at rest in it: grad y = -grad phi, flux along it. Then Q smooth, zero far away; q = -div Q; gravity's answer chi"""
    x = (np.arange(n) - n / 2 + .5) * L / n; X = np.stack(np.meshgrid(x, x, x, indexing="ij")); h = L / n; v2, rc, fl = (.02, .5, .8) if below else (1.2, .8, .6); s2 = rc ** 2 + X[0] ** 2 + X[1] ** 2 + X[2] ** 2 / fl ** 2; phi = .5 * v2 * np.log(s2); gp = v2 * np.stack([X[0], X[1], X[2] / fl ** 2]) / s2; g = np.sqrt((gp ** 2).sum(0)); fx = P.flux(g) if not below else None
    A = -gp / g * (fx if fx is not None else 0 * g + .5 * P.D0 / (4 * PI)); k = [2 * PI * fftfreq(n, h)] * 2 + [2 * PI * rfftfreq(n, h)]; K = np.stack(np.meshgrid(*k, indexing="ij")); K2 = (K ** 2).sum(0); K2[0, 0, 0] = 1; rg = np.random.default_rng(seed); out = []; wt = np.sqrt((X ** 2).sum(0)); win = np.where(wt < 4.5, np.exp(-1 / np.maximum(1 - (wt / 4.5) ** 2, 1e-9)) * np.e, 0); core = np.exp(-(.7 / np.maximum(wt, 1e-9)) ** 4) if not below else 1.
    c = [slice(None)] * 3; rest = 0
    for t in range(trials):
        Q = np.zeros_like(X)
        for j in range(4): o = rg.uniform(-2.5, 2.5, 3); w = rg.uniform(.5, 1.5); d = rg.normal(size=3); B = np.exp(-((X - o[:, None, None, None]) ** 2).sum(0) / (2 * w * w)); Q += B * (d[:, None, None, None] if t % 2 else (X - o[:, None, None, None]) * rg.choice([-1, 1]))
        Q = Q * win * core; Q *= 10 ** rg.uniform(-2, -.3) * np.median(np.sqrt((A ** 2).sum(0))) / np.abs(Q).max(); F = np.stack([rfftn(a) for a in Q]); q = irfftn(-1j * (K * F).sum(0), s=(n,) * 3)
        own = (np.abs((K * F).sum(0)) ** 2 / K2); own[..., 1:-1] *= 2; self_ = 2 * PI * own.sum() * h ** 3 / n ** 3                              # (1/8 pi) int |grad chi|^2, chi_k = -4 pi q_k/k^2
        dE = (P.W(np.sqrt(((A + Q) ** 2).sum(0))) - P.W(np.sqrt((A ** 2).sum(0)))).sum() * h ** 3 + (q * phi).sum() * h ** 3 - self_; out.append((dE / (2 * PI * (Q ** 2).sum() * h ** 3), abs(q.sum()) * h ** 3 / (np.abs(q).sum() * h ** 3)))
    return np.array(out)
if __name__ == "__main__":
    P = Push(); say("LES1: the state of least energy, numbers before the proof. m = 1/(1 - D0 + eps) = %.5f, so a margin of m - 1 = %.4f" % (P.m, P.m - 1))
    r = one_place(P); ok("A one place, 400,000 pairs of fluxes", r.min() >= P.m * (1 - 1e-6), "least gap over 2 pi G |Q|^2: %.5f, stated %.5f" % (r.min(), P.m))
    for D0, eps in ((.0741, 1e-5), (.3, .003), (.0741, .05), (.6, .2)): q = Push(D0, eps); r = one_place(q, 100000, 2); ok("A other numbers", r.min() >= q.m * (1 - 1e-6), "D0 %.4f eps %.5f: least %.5f, stated %.5f" % (D0, eps, r.min(), q.m))
    r, b, C, g, e, en, ends = rounds(P); law = (g * g / (1 + g) - P.eps * g) / (b / r ** 2); i = (C > .02 * 3) & (C < .98 * 3); w = np.abs(law[i] - 1); ok("B round body, the search finds the law by itself", i.sum() > 20 and np.median(w) < .01 and w.max() < .05, "(g^2/(a0+g) - eps g)/g_N from 2 to 98 per cent of the charge (r %.2f to %.2f, %d shells): off by %.4f in the middle, %.4f at worst; five starts end at %s" % (r[i][0], r[i][-1], i.sum(), np.median(w), w.max(), ", ".join("%.5f" % x for x in ends)))
    rg = np.random.default_rng(5); q0 = np.diff(np.r_[0, C]) + 1e-6; low = 9e9
    for s in np.geomspace(.003, 1, 3000): q = q0 * np.exp(rg.normal(0, s) * np.sin(rg.uniform(.5, 9) * np.log(r) + rg.uniform(0, 6))); low = min(low, en(np.cumsum(q / q.sum() * 3)))
    ok("B 3,000 other spreads of the same charge", low >= e - 1e-9 * abs(e), "the lowest lies %.1e above the resting one (energy %.5f)" % (low - e, e))
    o = flat(P); ok("C a flat galaxy, 12 random moves", o[:, 0].min() >= P.m - 1 - 1e-3 and o[:, 1].max() < 1e-8, "energy gained over 2 pi G int |Q|^2: least %.4f, stated %.4f; charge kept to %.0e" % (o[:, 0].min(), P.m - 1, o[:, 1].max())); o2 = flat(P, 64); ok("C coarser grid", o2[:, 0].min() >= P.m - 1 - 1e-3, "least %.4f" % o2[:, 0].min())
    say("\nSabotages, each must break it"); w = one_place(Push(weak=.9), 100000, 3); ok("S push weaker than the charge's own pull", w.min() < 1, "least gap %.4f, under 1: gravity can win" % w.min()); w = one_place(P, 100000, 4, lo=.2, hi=1.5); ok("S places below the edge", w.min() < 1, "least gap %.4f" % w.min()); w = one_place(Push(.05, .2), 100000, 6); ok("S eps above D0", w.min() < 1, "least gap %.4f, stated %.4f" % (w.min(), Push(.05, .2).m)); w = flat(P, 64, below=True); ok("S charge below the edge clumps", w[:, 0].min() < 0, "least energy %.4f: moving it can pay" % w[:, 0].min())
    say("\n%s" % ("ALL AS STATED" if not bad else "NOT AS STATED: " + ", ".join(bad))); say("LES1; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"); open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "les1_check.out"), "w").write("\n".join(LG) + "\n")
