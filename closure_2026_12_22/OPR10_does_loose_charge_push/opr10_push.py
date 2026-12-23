"""OPR10 step 3: how hard does the charge of a simulated halo push, held or not? The clock's own equation, solved for a given round charge.
Units: x = mu r, S = mu |Xi|/a0, u = |grad Xi|/a0. Equation: (x^2 F)' + x^2 S W = x^2 q, S' = -u, q = 4 pi G rho_tau/(a0 mu); nothing in it asks whether the charge is held or falls.
Plain clock: F = u/(1+u), W = 1. CLF3's term (clf3_term.py, read only): F and W from its two branches. p = push / pull of the charge inside d.
python3 -B opr10_push.py -> opr10_push.out, .json. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE)
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np; from scipy.linalg import solve_banded
sys.path.insert(0, os.path.join(UP, "CLF3_soft_where_held")); import clf3_term as T
G = 4.30091e-6; KPC = 3.0857e19; A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; A0K = {f: a * KPC / 1e6 for f, a in A0.items()}      # (km/s)^2/kpc
DS = (50., 100., 200., 350., 500.); MUS = (2., 3.5, 5., 6.3); MS = (5e11, 1e12, 2e12, 5e12); LG = []; BAD = 0
def P(s=""): print(s, flush=True); LG.append(s)
def ck(ok, s):
    global BAD; BAD += not ok; P(("PASS " if ok else "FAIL ") + s)
nf = lambda y: np.log1p(y) - y / (1 + y)
rv = lambda M: 206. * (M / 1e12) ** (1 / 3)                                              # virial radius, 200 times the critical density, z 0
def solve(xf, Q, th, lin=False):
    """xf: faces, Q: charge G M mu^2/a0 inside each face. Newton on finite volumes, charge switched on in steps. Returns u at the faces and S at the centres"""
    n = len(xf) - 1; xc = np.sqrt(xf[1:] * xf[:-1]); V = (xf[1:] ** 3 - xf[:-1] ** 3) / 3; dq = np.diff(Q); dx = np.diff(xc)
    def res(S, a):
        Sf = .5 * (S[1:] + S[:-1]); uf = np.concatenate([[0.], (S[:-1] - S[1:]) / dx, [S[-1] * (1 + 1 / xf[-1])]])
        if lin: F = uf.copy(); W = np.ones(n)
        elif th == 0: F = uf / (1 + np.abs(uf)); W = np.ones(n)
        else:
            SF = np.maximum(np.concatenate([[S[0]], Sf, [S[-1]]]), 1e-14); au = np.abs(uf); F = np.sign(uf) * T.flux(au, SF, th); uc = .5 * (au[1:] + au[:-1]); s = np.maximum(S, 1e-14); u1 = T.u1of(s, th); ux = u1 * u1 / (1 + u1); W = np.clip((u1 - np.maximum(uc, ux)) / (u1 - ux), 0, 1)
        f = xf ** 2 * F; return f[1:] - f[:-1] + V * S * W - a * dq, uf
    S = np.full(n, 1e-9)
    if lin: S = np.zeros(n)
    for a in ([1.] if lin else np.geomspace(1e-3, 1, 13)):
        for it in range(200):
            r, uf = res(S, a); nr = np.abs(r).sum() / (a * dq.sum())
            if nr < 1e-10: break
            J = np.zeros((5, n)); h = 1e-6 * (np.abs(S) + 1e-9)
            for c in range(5):
                e = np.zeros(n); e[c::5] = h[c::5]; dr = (res(S + e, a)[0] - r)
                for j in range(c, n, 5):
                    lo, hi = max(0, j - 2), min(n, j + 3); J[2 + np.arange(lo, hi) - j, j] = dr[lo:hi] / h[j]
            st = solve_banded((2, 2), J, -r); t = 1.
            while t > 1e-4:
                q, _ = res(S + t * st, a)
                if np.all(np.isfinite(q)) and np.abs(q).sum() < np.abs(r).sum() * (1 - .1 * t) and (lin or np.all(S + t * st > 0)): break
                t /= 2
            S = S + t * st
            if t <= 1e-4: break
        nr = np.abs(res(S, a)[0]).sum() / (a * dq.sum())
        if nr > 1e-6: return None, None, nr
    return res(S, 1.)[1], S, nr
def inward(mu, Qf, th, h=1., n=41):
    """second method, used for the term: from far out inward, where the falling solution grows. P = x^2 F = K + Q(x), K' = -x^2 S W, S' = -u; the far amplitude A is found by halving so that nothing is left at the centre. Qf(x): charge inside x"""
    xe = Qf.end; k = 1 / np.sqrt(1 - th); x0 = max(30., xe + 12.); xs = np.concatenate([np.arange(x0, 1, -.01 * h), np.exp(np.arange(0, np.log(mu * 2e-3), -.004 * h))]); lo, hi = np.log(1e-12), np.log(1e6) + x0 * k; hist = None
    def inv(P, x, S):
        f = P / x ** 2; s = np.maximum(np.abs(S), 1e-300)
        if th == 0: a = np.minimum(np.abs(f), .999999); return np.sign(f) * a / (1 - a), np.ones_like(f)
        u, W = T.uof(np.abs(f), s, th); return np.sign(f) * np.minimum(u, 1e6), W
    for rnd in range(14):
        la = np.linspace(lo, hi, n); S = np.exp(la - k * x0) / x0; u0 = S * (k + 1 / x0); K = x0 ** 2 * ((1 - th) * u0 / (1 + u0)) - Qf(x0); H = np.zeros((len(xs), 2, n)); H[0] = S, K; dead = np.zeros(n)
        for i in range(len(xs) - 1):
            a, b = xs[i], xs[i + 1]; d = b - a; g = lambda x, S, K: (lambda v: (-v[0], -x * x * S * v[1]))(inv(K + Qf(x), x, S))
            with np.errstate(all="ignore"):
                k1 = g(a, S, K); k2 = g(a + d / 2, S + d / 2 * k1[0], K + d / 2 * k1[1]); k3 = g(a + d / 2, S + d / 2 * k2[0], K + d / 2 * k2[1]); k4 = g(b, S + d * k3[0], K + d * k3[1]); S = S + d / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); K = K + d / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            dead = np.where(dead != 0, dead, np.where(~np.isfinite(S) | ~np.isfinite(K) | (np.abs(S) > 1e4), 1, np.where(S < 0, -1, 0))); S = np.where(dead != 0, 1e-9, S); K = np.where(dead != 0, 0., K); H[i + 1] = S, K
        v = np.where(dead != 0, dead, np.sign(K)); j = int(np.argmax(v > 0)) if np.any(v > 0) else n - 1; j = max(j, 1); lo, hi = la[j - 1], la[j]
        if hi - lo < 1e-11 * (1 + abs(lo)): break
    return xs, H[:, 0, j], H[:, 1, j], H[:, 0, j - 1], H[:, 1, j - 1], inv
def faces(mu, h): return np.concatenate([[1e-7], np.geomspace(mu * 1e-3, 40., int(round(420 / h)))]) if mu * 1e-3 > 1e-7 else None
def push(M, b, mu, foot, th, h=1., lin=False, loose=None, point=False, two=None):
    """p at DS for the halo's charge M(<r) - b; loose: only the charge beyond the radius that holds loose x b"""
    xf = faces(mu, h); r = xf / mu * 1e3; R = rv(M); q = np.maximum(M * nf(9 * np.minimum(r / R, 6)) / nf(9) - b, 0)
    if point: q = np.where(r > 2., M, 0.)
    if loose is not None: q = np.maximum(q - loose * b, 0)
    k = G * (mu / 1e3) ** 2 / A0K[foot]; d = np.array(DS); two = th > 0 if two is None else two
    if two:
        lr = np.log(r[1:]); Qf = lambda x: k * np.interp(np.log(x / mu * 1e3), lr, q[1:]); Qf.end = mu * 6e-3 * R; xs, S1, K1, S2, K2, inv = inward(mu, Qf, th, h); o = []
        for S_, K_ in ((S1, K1), (S2, K2)): o.append([inv(np.array([np.interp(-x, -xs, K_) + Qf(x)]), x, np.array([np.interp(-x, -xs, S_)]))[0][0] * x * x for x in d * mu / 1e3])
        o = np.array(o); lq = np.interp(np.log(d), np.log(r), q); nr = float(np.abs(o[0] / o[1] - 1).max()); return .5 * (o[0] + o[1]) / np.maximum(k * lq, 1e-300), lq, nr
    u, S, nr = solve(xf, k * q, th, lin)
    if u is None: return np.full(len(d), np.nan), np.interp(d, r, q), nr
    lq = np.interp(np.log(d), np.log(r), q); F = np.interp(np.log(d * mu / 1e3), np.log(xf), u * xf ** 2); return F / np.maximum(k * lq, 1e-300), lq, nr
def term_job(a): return push(*a)
if __name__ == "__main__":
    yk = lambda mu: (1 + np.array(DS) * mu / 1e3) * np.exp(-np.array(DS) * mu / 1e3); f3 = lambda v: " ".join(f"{x:6.3f}" for x in v)
    w = max(np.abs(push(1e6, 0, mu, "canonical", 0, lin=True, point=True)[0] / yk(mu) - 1).max() for mu in MUS); ck(w < .01, f"a point charge gives (1 + mu d) exp(-mu d): largest difference {w:.1e}")
    w = np.abs(push(1e6, 0, .001, "canonical", 0, lin=True, point=True)[0] - 1).max(); ck(w < .01, f"mu nearly 0 gives p = 1: {w:.1e}")
    w = np.array([np.abs(push(M, 3e10, mu, "canonical", 0, two=True)[0] / push(M, 3e10, mu, "canonical", 0)[0] - 1) for mu in (3.5, 5.) for M in (1e12,)]).max(); ck(bool(np.isfinite(w)) and w < .01, f"plain clock, two methods (Newton on a grid; from outside inward): largest difference {w:.1e}")
    w = np.array([np.abs(push(1e12, 3e10, mu, "canonical", th, h=2.)[0] / push(1e12, 3e10, mu, "canonical", th)[0] - 1) for mu in (3.5, 5.) for th in (0, .5)]).max(); ck(bool(np.isfinite(w)) and w < .01, f"half as many steps change p by at most {w:.1e} (criteria: half the step; the main grid is the finer one)")
    B = {5e11: 1.6e10, 1e12: 3.4e10, 2e12: 6.2e10, 5e12: 1.1e11}                         # ordinary mass by halo mass, mean relation (LIP2's constants); only sets where the charge starts
    X = {"canonical": (14.6, 7.7, 6.0, 16.2), "alt": (14.6, 8.9, 7.0, 17.0)}; out = {}; word = {}
    try:
        _a = sys.argv; sys.argv = ["x", "none"]; sys.path.insert(0, os.path.join(UP, "KWH1_whole_halo_of_the_soft_clock")); import kwh1_pairs as KP; sys.argv = _a; fro = lambda b, mu, f: KP.lf(.5, np.full(5, mu / 1e3 * np.sqrt(G * b / A0K[f])), np.array(DS) * mu / 1e3)
    except Exception as e: P(f"KWH1's frozen share not read: {type(e).__name__}"); fro = None
    from concurrent.futures import ProcessPoolExecutor
    JB = [(M, B[M], mu, f, .5) for f in A0 for mu in MUS for M in MS]
    with ProcessPoolExecutor(int(os.environ.get("NPROC", 6))) as ex: TM = dict(zip(JB, ex.map(term_job, JB)))
    P("p = push over pull of the charge inside d, at d = " + " ".join(f"{d:g}" for d in DS) + " kpc")
    for f in A0:
        low = 9.; lw = {0: 9., .5: 9.}
        for mu in MUS:
            P(f"{f} mu {mu:g}: (1 + mu d) exp(-mu d)      {f3(yk(mu))}")
            for M in MS:
                b = B[M]
                for th in (0, .5):
                    p, q, nr = TM[M, b, mu, f, th] if th else push(M, b, mu, f, th); out[f"{f}|{mu}|{M:g}|{th}"] = p.tolist(); P(f"   halo {M:.0e}, theta {th:<3g} whole charge   {f3(p)}   over the line above {f3(p / yk(mu))}" + ("" if nr < 1e-3 else f"  NOT CONVERGED {nr:.1e}"))
                    if mu in (3.5, 5.): low = min(low, np.min(p / yk(mu)) if np.all(np.isfinite(p)) and nr < 1e-3 else -1); lw[th] = min(lw[th], np.min(p / yk(mu)))
                if fro: P(f"   KWH1's frozen share, ordinary mass {b:.1e}      {f3(fro(b, mu, f))}")
                x = X[f][int(np.searchsorted([10.7, 11.0, 11.2], np.log10(b / 1.3)))]; p, q, nr = push(M, b, mu, f, 0, loose=x); p = np.where(q > .05 * M, p, np.nan); out[f"{f}|{mu}|{M:g}|loose"] = [None if not np.isfinite(v) else float(v) for v in p]; P(f"   loose part alone, beyond {x:g} times the ordinary mass: {f3(p)}   its share of the charge inside d {f3(q / np.maximum(M * nf(9 * np.minimum(np.array(DS) / rv(M), 6)) / nf(9) - b, 1))}")
        word[f] = "NOT EVALUABLE" if BAD else ("p is at least 0.8 of it everywhere" if low >= .8 else "p falls below 0.8 of it"); P(f"{f}: least p over (1 + mu d) exp(-mu d) at mu 3.5 and 5: {low:.3f} (plain clock {lw[0]:.3f}, term {lw[.5]:.3f}) -> {word[f]}")
    json.dump(dict(p=out, d=DS, word=word), open(HERE + "/opr10_push.json", "w"), indent=0); P("ALL PASS" if not BAD else f"{BAD} FAIL"); P("Termination line: OPR10; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/opr10_push.out", "w").write("\n".join(LG) + "\n"); sys.exit(BAD > 0)
