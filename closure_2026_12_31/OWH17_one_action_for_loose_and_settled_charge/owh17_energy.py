#!/usr/bin/env python3
"""OWH17, claims E (V6 in nature), F1 to F4, G (the helper's size) and H (weights).   nice -n 10 python3 -B owh17_energy.py   -> owh17_energy.out
Round halos are CCT1's (imported, read only). w is W over a0^2/(4 pi G); D in a0.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; sys.dont_write_bytecode = True; os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
import numpy as np, owh17_law as L; from scipy.integrate import quad; from scipy.optimize import minimize_scalar
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_24", "CCT1_can_one_term_steady_the_action")); import cct1_halo as C
LG, bad = [], []; PI, D0, EPS, BG = np.pi, L.D0, L.EPS, L.BG; ab = lambda v: np.sqrt((v ** 2).sum(-1))
def say(s=""): LG.append(s); print(s, flush=True)
def ok(n, c, s): c = bool(c); say("%s %s  %s" % ("PASS" if c else "FAIL", n, s)); (None if c else bad.append(n))
G_, C_, MS, KPC = C.G_, C.C_, C.MS, C.KPC
def pulls(r, shape, lo=1e-3, hi=5.): u = r.normal(size=shape + (3,)); return u / ab(u)[..., None] * (lo * (hi / lo) ** r.random(shape))[..., None]
def curv(V, q):
    """second slope of U(|V|) along q, times q^2: E' along V, E/|V| across"""
    a = ab(V) + 1e-300; p = (V * q).sum(-1) / a; return L.dE(a) * p ** 2 + L.E(a) / a * ((q ** 2).sum(-1) - p ** 2)


def floor():
    say("\nF1, is there a lowest energy for given amounts of charge?"); r = np.random.default_rng(171); w1 = w2 = np.inf; w3 = -np.inf; tot = kinds = 0
    while tot < 1000000:
        n = int(r.integers(1, 51)); m = 20000; A = pulls(r, (m,), 1e-3, 30.); K = pulls(r, (m, n), 1e-3, 30.); a = ab(A); e = L.E(a); left = L.U(ab(A[:, None] + K)) - L.U(a)[:, None]; right = (e / a)[:, None] * (A[:, None] * K).sum(-1); s = 1 + np.abs(left) + np.abs(right); w1 = min(w1, ((left - right) / s).min()); T = a - EPS * e; w2 = min(w2, T.min()); w3 = max(w3, (T - np.minimum(a, 1)).max()); tot += m; kinds += m * n
    ok("F1, the inequalities", w1 > -1e-12 and w2 >= 0 and w3 < 1e-12, "%d random sets of 1 to 50 halos (%d halos): U(|D_0+D_k|) - U(|D_0|) - E(D_0) n_0.D_k never below %.0e of its size; 0 <= D - eps E <= min(D, 1) to %.0e" % (tot, kinds, min(w1, 0), max(w3, 0)))
    J = lambda s: quad(lambda t: np.log(abs((t + 1) / (t - 1))) / t, s, 1, limit=200)[0] * (s < 1) + quad(lambda t: np.log((t + 1) / (t - 1)) / t, max(s, 1), np.inf, limit=200)[0]; o = minimize_scalar(lambda s: -2 * PI * s * J(s), bounds=(.3, 3), method="bounded", options=dict(xatol=1e-7)); c1 = -o.fun; k = np.sqrt(c1 / PI)
    wv = 3 ** 1.5 * quad(lambda t: 6 * t * (1 - t) * (2 / (1 + t)) ** 1.5, 0, 1)[0] / 2 ** 1.5
    say("  the one integral in it: R Int_(|x|>R) d3x/(|x|^2 |x-d|^2) is never above %.4f (at R/d = %.3f). So F >= -(%.3f/eps) M_s (G M_0 a0)^(1/2) - b a0^2/(4 pi G) x %.2f x (4 pi/3)(2 G M_k/(a0 D0))^(3/2), summed over the halos" % (c1, o.x, k, wv)); say("  (the record's LOWEST_STATE has 4 for the last number, proved there; %.2f is this lane's own way and lies below it)" % wv)
    for ft, a0 in L.FOOT.items():
        for M0, Ms in ((1e12, 1e12), (5e14, 5e13)): say("  %-9s loose %.0e, settled %.0e Msun: not below %.1e of the settled charge's own weight" % (ft, M0, Ms, k / EPS * np.sqrt(G_ * M0 * MS * a0) / C_ ** 2))
    ok("F1, a floor", np.isfinite(k) and k < 2.5 and wv <= 4, "finite, the same for any number of halos; far below what any state here reaches (owh17_slow_*.out)")


def steep():
    say("\nF2 and F3, W's second slopes: is there a direction in which W falls off to both sides?"); r = np.random.default_rng(172)
    def form(A, K, qa, qk, wall=True): n = K.shape[1]; x = curv(A[:, None] + K, qa[:, None] + qk).sum(-1) - (n - 1) * curv(A, qa); d = ab(K); p = (K * qk).sum(-1) / d; return x - (BG * (L.ddS(d) * p ** 2 + L.dS(d) / d * ((qk ** 2).sum(-1) - p ** 2))).sum(-1) if wall else x
    def w(A, K): return L.U(ab(A[:, None] + K)).sum(-1) - (K.shape[1] - 1) * L.U(ab(A)) - BG * L.S(ab(K)).sum(-1)
    A, K = pulls(r, (20000,), .2, 3.), pulls(r, (20000, 3), .2, 3.); qa, qk = r.normal(size=A.shape), r.normal(size=K.shape); h = 1e-4; far = lambda d: np.abs(d - D0) > 2e-3; good = far(ab(A)) & far(ab(A[:, None] + K)).all(-1) & far(ab(K)).all(-1); d2 = (w(A + h * qa, K + h * qk) - 2 * w(A, K) + w(A - h * qa, K - h * qk)) / h ** 2; f = form(A, K, qa, qk); e = np.abs(d2 - f) / (1 + np.abs(f)); ok("check, second slopes", np.median(e[good]) < 1e-4 and np.quantile(e[good], .99) < 1e-2, "formula against three values of W, %d states: typical miss %.0e, 99 in 100 below %.0e" % (good.sum(), np.median(e[good]), np.quantile(e[good], .99)))
    def out(d): return np.where((d > D0 / 2) & (d < D0), np.where(d > .75 * D0, D0 * 1.0001 + (d - .75 * D0), d * .5), d)              # moves a pull out of the wall
    def outside(K): d = ab(K); return K * (out(d) / d)[..., None]
    low = np.inf; m = 0
    while m < 500000: A, K = pulls(r, (20000,), 1e-3, 10.), outside(pulls(r, (20000, 1), 1e-3, 10.)); qa, qk = r.normal(size=A.shape), r.normal(size=K.shape) * 10 ** r.uniform(-2, 2, (20000, 1, 1)); x = form(A, K, qa, qk); low = min(low, (x / ((qa ** 2).sum(-1) + (qk ** 2).sum((-1, -2)))).min()); m += 20000
    lw2 = np.inf; m2 = 0
    while m2 < 500000: n = int(r.integers(2, 51)); A, K = pulls(r, (20000,), 1e-4, D0), outside(pulls(r, (20000, n), 1e-3, 10.)); qa, qk = r.normal(size=A.shape), r.normal(size=K.shape) * 10 ** r.uniform(-2, 2, (20000, 1, 1)); x = form(A, K, qa, qk); lw2 = min(lw2, (x / ((qa ** 2).sum(-1) + (qk ** 2).sum((-1, -2)))).min()); m2 += 20000
    ok("F2", low > -1e-9 and lw2 > -1e-9, "outside the walls: %d states with one halo's pull, loose pull up to 10 a0: least second slope %.1e; %d states with 2 to 50 halos and the loose pull below the threshold: %.1e" % (m, low, m2, lw2))
    say("  F3: with the pulls of two or more halos at a place and the loose charge's own pull above the threshold, out of every wall:"); any_ = False
    for n in (2, 3, 10):
        A = pulls(r, (200000,), D0 * 1.001, 2.); K = outside(pulls(r, (200000, n), .01, 2.)); u = r.normal(size=(200000, 3)); u /= ab(u)[:, None]; B = curv(A, u); T = curv(A[:, None] + K, np.broadcast_to(u[:, None], K.shape)); H0 = T.sum(-1) - (n - 1) * B; both = -(n - 1) * B; any_ |= both.min() < -1e-9
        say("    %2d halos: both kinds' charge there, q_k = -q_0: falls on all %d states, by %.2f to %.0f (middle %.1f) times gravity's own; loose charge there alone: falls on %.0f per cent of them, by up to %.0f" % (n, len(A), (-both).min(), (-both).max(), np.median(-both), 100 * (H0 < 0).mean(), (-H0).max()))
    d = np.array([D0 * 1.001, D0 + .1 * L.E0 * EPS, .0745, .1, .2, .3, .5, .8, 1., 2.]); say("    U's second slope along the pull at D = %s: %s; E/D across: %s" % (", ".join("%.4g" % x for x in d), ", ".join("%.3g" % x for x in L.dE(d)), ", ".join("%.3g" % x for x in L.E(d) / d)))
    h = lambda d: float(L.dE(np.array(d))); say("    with gravity, for a ripple along the loose pull: q_k = -q_0 falls at least at the rate [4 pi G (n-1)(h + n-1)/(1/rho_0 + Sum 1/rho_k)]^(1/2), h = that second slope, the same at every length. Equal densities, over free fall with all the charge: two halos %.2f at a loose pull of 0.1 a0, %.2f at 0.5, %.2f at 0.9, %.1f on the steep step; the fastest in the full action: owh17_patch_apart.out" % tuple(np.sqrt((h(x) + 1) / 9) for x in (.1, .5, .9, D0 + .5 * L.E0 * EPS)))
    for ft, a0 in L.FOOT.items(): say("    %-9s the loose pull passes the threshold where loose charge within r reaches %.0f Msun/pc^2 x r^2: %.1e Msun within 1 Mpc, %.1e within 100 kpc" % (ft, a0 * D0 / G_ / MS * (KPC / 1e3) ** 2, a0 * D0 / G_ / MS * (KPC * 1e3) ** 2, a0 * D0 / G_ / MS * (KPC * 1e2) ** 2))
    ok("F3, strict", not any_, "a falling direction outside the walls exists: loose charge and overlapping halos' charge draw apart where the loose charge alone is above the threshold")


def crowd():
    """added after the freeze, no vote: W's terms in D_0 are a sum over halos. what does a loose bit meet in a cluster with many galaxies?"""
    say("\nno vote, many halos. N galaxies at random in a ball of 1 Mpc, settled calm charge 5e10 to 5e12 Msun each (log-even), seen as round; loose charge alone at 4,000 random places, its own pull toward the middle set by hand. The push is W's slope with D_0")
    for ft, a0 in L.FOOT.items():
        r = np.random.default_rng(174); u = lambda m: (lambda v: v / ab(v)[:, None])(r.normal(size=(m, 3)))
        for N in (10, 100, 300):
            g = u(N) * r.random(N)[:, None] ** (1 / 3); M = 10 ** r.uniform(np.log10(5e10), np.log10(5e12), N); x = u(4000) * r.random(4000)[:, None] ** (1 / 3); d = g[None] - x[:, None]; q = ab(d); rt = np.sqrt(G_ * M * MS / a0 / D0) / KPC / 1e3; K = d / q[..., None] * (G_ * M * MS / a0 / (KPC * 1e3) ** 2 / np.maximum(q, .3 * rt) ** 2)[..., None]; n0 = -x / ab(x)[:, None]; w = u(4000); o = []
            for f in (.5, .8, .95, .99, 1 + .5 * L.E0 * EPS / D0, 1.01, 1.05, 1.2, 1.5, 2., 4.):
                A = f * D0 * n0; T = A[:, None] + K; t = ab(T); H0 = curv(T, np.broadcast_to(w[:, None], T.shape)).sum(-1) - (N - 1) * curv(A, w); rate = np.sqrt(np.maximum(1 - H0, 0)); e = L.E(t); p = ((e / t)[..., None] * T).sum(1) - (N - 1) * (L.E(f * D0) / (f * D0)) * A; out_ = (p * n0).sum(-1); o.append("%.3f: %.2f, %.1f, %+.2f" % (f, np.median(rate), np.quantile(rate, .99), np.median(out_)))
            say("  %-9s N = %3d. Loose pull over threshold: rate over free fall (middle, one in a hundred above), push outward in a0 (middle): %s" % (ft, N, "; ".join(o)))


def halo(h, n=60001): x = np.geomspace(1e-3 * h.re, 1.42 * h.rt, n); D = np.where(x < h.rt, 4 * PI * h.at(x)["P"] / h.a, h.q / h.a / x ** 2); return x, D
def integ(x, f): return float(np.sum((f[1:] * x[1:] ** 2 + f[:-1] * x[:-1] ** 2) / 2 * np.diff(x)) * 4 * PI)
def split():
    say("\nF4, no vote: does a halo gain by being several kinds? F over the calm charge's weight times (G M a0)^(1/2)/c^2, charge held in place")
    for ft in L.FOOT:
        for Mb in (1e10, 1e11, 3e11):
            h = C.Halo(Mb, ft); x, D = halo(h); u = h.q * np.sqrt(h.q * h.a); f = lambda *K: h.a ** 2 / 4 / PI * integ(x, sum(L.U(k) - BG * L.S(k) for k in K)) / u; F = {n: f(*[D / n] * n) for n in (1, 2, 3, 10, 100)}; M = D * x * x; cut = {}
            for q in (.02, .05, .1, .2, .3, .5, .7, .9): i = np.searchsorted(M, q * M[-1]); inn = np.minimum(M, M[i]) / x ** 2; cut[q] = f(inn, D - inn)
            b = min(cut, key=cut.get); y = np.concatenate([[0], np.cumsum(.5 * ((L.E(D) - BG * L.dS(D))[1:] + (L.E(D) - BG * L.dS(D))[:-1]) * np.diff(x))]) * np.sqrt(h.a / h.q); y = y[-1] - y; on = x < h.re
            up = M[on][y[on] > 0].max() / M[-1] if (y[on] > 0).any() else 0.
            say("  %-9s %.0e Msun: whole %.3f; %s equal parts %s; inner part apart from the rest: at best %.3f (inner %.0f per cent); a bit's own y from %.2f to %.2f: a bit alone gains by leaving for the innermost %.2g per cent of the charge" % (ft, Mb, F[1], ", ".join(str(n) for n in F if n > 1), ", ".join("%+.3f" % F[n] for n in F if n > 1), cut[b], 100 * b, y[on].min(), y[on].max(), 100 * up))


def one_answer():
    say("\nE, one answer in nature, by OWH15's V6: A_i = a D_i, B_i = a dw/dD_i over the kinds, q = Sum P_i.W_i - 2 W. Needed: (q0 + (A0 + 3 n0 C) B0) C^2 < 1, a = a0/c^2, C = side/2 pi")
    r = np.random.default_rng(173); c, H0 = C_, 2.27e-18; n = 10; Q = lambda d: d * L.E(d) - 2 * L.U(d); DD = lambda e: e / (1 + e) + EPS * e
    def sup(e):
        """bounds for any directions: all pushes E(|D_0|), E(|D_0+D_k|) up to e"""
        d = DD(e); A0 = np.sqrt(d ** 2 + n * (2 * d) ** 2); B0 = np.sqrt(((2 * n - 1) * e) ** 2 + n * (e + BG * 3 / D0) ** 2); q0 = (n - 1) * max(Q(np.linspace(0, d, 2001)).max(), 0) + n * BG * 3.2; return A0, B0, q0
    worst = 0
    for _ in range(50):                                                                                        # the bounds against random states
        A = pulls(r, (4000,), 1e-2, 5.5); K = pulls(r, (4000, n), 1e-2, 11.); T = A[:, None] + K; t, a, k = ab(T), ab(A), ab(K); e = np.maximum(L.E(t).max(-1), L.E(a)); g0 = -(n - 1) * (L.E(a) / a)[:, None] * A + ((L.E(t) / t)[..., None] * T).sum(1); gk = (L.E(t) / t)[..., None] * T - (BG * L.dS(k) / k)[..., None] * K; q = Q(t).sum(-1) - (n - 1) * Q(a) - BG * (k * L.dS(k) - 2 * L.S(k)).sum(-1); b = [sup(x) for x in e[:200]]
        worst = max(worst, max(max(np.sqrt(a[i] ** 2 + (k[i] ** 2).sum()) / b[i][0], np.sqrt((g0[i] ** 2).sum() + (gk[i] ** 2).sum()) / b[i][1], -q[i] / b[i][2]) for i in range(200)))
    ok("E, the bounds", worst <= 1, "on 10,000 random states with loose charge and ten halos none passes its bound; nearest %.2f of it" % worst)
    for ft, a0 in L.FOOT.items():
        R = []
        for nm, s in (("100 Mpc", 100 * 1e3 * KPC * H0 / c), ("the horizon", 1.)):
            Cb = c / H0 * s / 2 / PI; aC = a0 / c ** 2 * Cb; nu = 1.5 * .265 * (H0 / c) ** 2
            def val(e): A0, B0, q0 = sup(e); return q0 * aC ** 2 + (A0 * aC + 3 * nu * Cb * Cb) * B0 * aC
            def old(e): return (DD(e) * aC + 3 * nu * Cb * Cb) * e * aC                                     # one push alone: OWH15's own line
            lo, hi = 1e-3, 1e8
            for _ in range(200): m = (lo * hi) ** .5; lo, hi = (m, hi) if val(m) < 1 else (lo, m)
            a_, b_ = 1., 1e9
            for _ in range(200): m = (a_ * b_) ** .5; a_, b_ = (m, b_) if old(m) < 1 else (a_, m)
            R.append((nm, val(1500.), lo, a_))
        want = dict(canonical=(35526, 527), alt=(29368, 420))[ft]; ok("E, KNOWN ANSWER, OWH15's reach for one push, " + ft, all(abs(x[3] / y - 1) < .01 for x, y in zip(R, want)), "%.0f a0 in 100 Mpc and %.0f a0 in the horizon; OWH15 has %d and %d" % (R[0][3], R[1][3], *want))
        ok("E, " + ft, R[0][1] < 1, "loose charge and ten halos at one place, every push up to 1,500 a0: %.3f in a box of %s (allowed 1), which is covered up to %.0f a0; no vote, box as large as %s: covered up to %.0f a0 only" % (R[0][1], R[0][0], R[0][2], R[1][0], R[1][2]))


def sizes():
    say("\nG, size of the helper when 1 per cent of a halo's calm charge changes kind or state within a moment (OWH14's E5). Metric moved, over the pull's depth")
    for ft in L.FOOT:
        z = []
        for Mb in (1e10, 1e11, 3e11):
            h = C.Halo(Mb, ft); x = np.geomspace(2e-3 * h.re, 1.4143 * h.rt, 60001); D = np.where(x < h.rt, 4 * PI * h.at(x)["P"] / h.a, h.q / h.a / x ** 2); rho = np.where(x < h.re, h.at(x)["rho"], 0); P = h.a * D / 4 / PI; cu = lambda u: np.concatenate([[0], np.cumsum(.5 * (u[1:] + u[:-1]) * np.diff(x))]); dep = cu(h.a * L.E(D))[-1]; o = []
            for s in (h.a * BG * L.dS(D), h.a * (L.E(D) - BG * L.dS(D)), h.a * L.E(D)):                       # loose to settled: only the wall is paid; settled to broken; loose to broken
                Z = cu(s); Z = Z[-1] - Z; q = .01 * (rho * Z - s * P); t = cu(q * x * x)[-1] / cu(.01 * rho * np.abs(Z) * x * x)[-1]; q = q - .01 * rho * Z * t; i = cu(q * x * x) / x ** 2; o.append((t, 2 * 4 * PI * np.abs(cu(i)[-1] - cu(i)).max() / dep))
            z.append(o); say("  %-9s %.0e Msun: loose to settled %.1e, settled to broken %.1e, loose to broken %.1e; what the places give and the field takes agree to %.0e" % (ft, Mb, o[0][1], o[1][1], o[2][1], max(abs(a[0]) for a in o)))
        ok("G, size, " + ft, max(q[1] for o in z for q in o) < 1e-4 and max(abs(q[0]) for o in z for q in o) < 1e-2, "largest %.1e (allowed 1e-4)" % max(q[1] for o in z for q in o))
    say("\nH, weight of W over the calm charge's own, without regard to sign; loose share 0, 1/4, 1/2, 3/4, 1 in the same round shape")
    for ft in L.FOOT:
        z = []
        for M in (1e10, 1e11, 3e11, 5e12, 5e14 / 5.41):
            h = C.Halo(M, ft); x, D = halo(h, 200001); c = h.a ** 2 / 4 / PI / h.q; o = [c * integ(x, L.U(D) + BG * L.S((1 - s) * D)) for s in (0, .25, .5, .75, 1)]; free = 3 * np.sqrt(h.a * h.q); ten = []
            for s in (0, .25, .5, .75, 1): a, k = s * D, (1 - s) * D / 10; ten.append(c * integ(x, np.abs(10 * L.U(a + k) - 9 * L.U(a)) + 10 * BG * L.S(k)))
            z.append(o + [free]); say("  %-9s calm charge %.1e Msun: %s; one bit's going over sets free %.1e of its mass; no vote, the settled share in ten halos at one place: %s" % (ft, h.q / C.GM, ", ".join("%.1e" % q for q in o), free, ", ".join("%.1e" % q for q in ten)))
        ok("H, " + ft, max(max(q) for q in z) < 1e-4, "largest %.2e (allowed 1e-4; OWH12 had %s)" % (max(max(q) for q in z), "8.3e-5" if ft == "canonical" else "9.1e-5"))


if __name__ == "__main__":
    say("OWH17, energy, one answer, sizes. " + L.END); floor(); steep(); crowd(); split(); one_answer(); sizes()
    say("\n%s" % ("ALL AS WANTED" if not bad else "NOT AS WANTED: " + ", ".join(bad))); say(L.END); open(os.path.join(HERE, "owh17_energy.out"), "w").write("\n".join(LG) + "\n"); sys.exit(1 if bad else 0)
