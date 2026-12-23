"""BRK1 blind: the fit. Free: braking f, share o of orphans that is real, halo factor h per host class. -2 ln L = chi-square + ln determinant; the errors beside counting follow the model."""
from bb_counts import *
from scipy.linalg import cho_factor, cho_solve
from scipy.optimize import minimize
from scipy.stats import chi2
HF = np.round(np.arange(-.50, .1001, .01), 2); FF = np.unique(np.round(np.r_[0, np.geomspace(.03, 5.5, 64), 1.], 4)); LIGHT = (-.33, -.23, -.47)
SI, CI, BI, RI = [x.ravel() for x in np.meshgrid(np.arange(3), np.arange(3), np.arange(5), np.arange(5), indexing="ij")]


class Fit:
    def __init__(s, d, Cs, Y, B, cut=lambda si, ci, bi, ri: np.ones(len(si), bool), common=.07, per=.10):
        """d [225], Cs [225, 225] sky covariance, Y from finish, B box draws"""
        i1, h0 = int(np.flatnonzero(FG == 1.)[0]), int(np.flatnonzero(HG == 0)[0]); one = Y[i1, h0].sum(0).ravel(); e = np.sqrt(np.diag(Cs)); s.k = np.flatnonzero((one > 4 * e) & (e > 0) & cut(SI, CI, BI, RI)); k = s.k
        s.d, s.Cs = d[k], Cs[np.ix_(k, k)]; b = B.reshape(len(B), -1)[:, k]; s.Cb = np.cov((b / b.mean(0)).T) if len(k) > 1 else np.zeros((1, 1)); s.c = CI[k]; s.common, s.per, s.n = common, per, len(k)
        sb = SI[k] * 5 + BI[k]; s.S1 = (sb[:, None] == sb[None]).astype(float) + (RI[k][:, None] == RI[k][None])
        y = Y.reshape(len(Y), len(HG), 2, -1)[..., k]; y = PchipInterpolator(HG, y, axis=1)(HF); s.Yf = PchipInterpolator(np.sqrt(FG), y[:len(FG)], axis=0)(np.sqrt(FF)); s.Yn = y[len(FG):]; s.prep()

    def prep(s): s.Q = s.Cb + s.common ** 2 * s.S1 + s.per ** 2 * np.eye(s.n)

    def model(s, y, o, h):
        u = np.clip((np.asarray(h)[s.c] - HF[0]) / .01, 0, len(HF) - 1.001); i = u.astype(int); w = u - i; a = np.arange(s.n); m = y[:, 0] + o * y[:, 1]; return np.maximum((1 - w) * m[i, a] + w * m[i + 1, a], 1e-6)

    def val(s, y, p, full=False):
        m = s.model(y, p[0], p[1:]); C = s.Cs + s.Q * m * m[:, None]; c = cho_factor(C, lower=True, check_finite=False); r = s.d - m; x = float(r @ cho_solve(c, r, check_finite=False)); l = 2 * float(np.log(np.diag(c[0])).sum()); return (x, l, m) if full else x + l

    def best(s, y, starts=None, fixh=None):
        b = None; bo = [(0, 1)] + [(-.5, .1)] * 3
        for p0 in starts or ([.5, -.1, -.1, -.1], [.2, -.35, -.35, -.35], [.8, .05, .05, .05]):
            if fixh is None: r = minimize(lambda p: s.val(y, p), p0, method="L-BFGS-B", bounds=bo, options=dict(eps=2e-3, maxiter=60)); x, v = r.x, r.fun
            else: r = minimize(lambda q: s.val(y, np.r_[q, fixh]), p0[:1], method="L-BFGS-B", bounds=bo[:1], options=dict(eps=2e-3, maxiter=60)); x, v = np.r_[r.x, fixh], r.fun
            if b is None or v < b[1]: b = (np.clip(x, [0, -.5, -.5, -.5], [1, .1, .1, .1]), v)
        return b

    def profile(s, fixh=None, step=1):
        P, V, last = [], [], None
        for i in range(0, len(FF), step): p, v = s.best(s.Yf[i], None if last is None or i % 8 == 0 else [last, [.5, -.1, -.1, -.1]], fixh); last = list(p); P.append(p); V.append(v)
        return FF[::step], np.array(V), np.array(P)

    def ranges(s, F, V):
        x = np.sqrt(F); g = np.linspace(x[0], x[-1], 6001); v = PchipInterpolator(x, V)(g); i = int(np.argmin(v)); out = [float(g[i] ** 2)]
        for d in (1, 4, 9): k = np.flatnonzero(v < v[i] + d); out.append((float(g[k[0]] ** 2), float(g[k[-1]] ** 2)))
        return out, float(v[i])

    def run(s, raise_=True):
        """the whole fit of the criteria; per-cell error raised to 15, 20, 30 per cent if the best fit's chance is below 0.01"""
        for per in ((.10, .15, .20, .30) if raise_ else (s.per,)):
            s.per = per; s.prep(); F, V, P = s.profile(); i = int(np.argmin(V)); x, l, m = s.val(s.Yf[i], P[i], True); pr = float(chi2.sf(x, s.n - 5))
            if pr > .01: break
        rg, vb = s.ranges(F, V); vb = min(vb, V.min()); no = [s.best(y) for y in s.Yn]; FL, VL, PL = s.profile(LIGHT, 1); j = int(np.argmin(VL))
        return dict(per=per, n=s.n, chi=x, prob=pr, f=rg[0], r1=rg[1], r2=rg[2], r3=rg[3], o=float(P[i][0]), h=[float(q) for q in P[i][1:]], worse={k: float(v[1] - vb) for k, v in zip(NOB, no)}, nobr={k: [float(q) for q in v[0]] for k, v in zip(NOB, no)}, light=float(VL[j] - vb), light_f=float(FL[j]), light_o=float(PL[j][0]), light_r=s.ranges(FL, VL)[0], light_f1=float(VL[np.argmin(np.abs(FL - 1))] - vb), curve=[[float(a), float(b - vb)] for a, b in zip(F, V)], ok=pr > .01)


def text(r): return f"f {r['f']:.2f} (1 {r['r1'][0]:.2f}-{r['r1'][1]:.2f}, 2 {r['r2'][0]:.2f}-{r['r2'][1]:.2f}, 3 {r['r3'][0]:.2f}-{r['r3'][1]:.2f}); chi2 {r['chi']:.0f} / {r['n']} cells, chance {r['prob']:.3f}, per cell {r['per']:.2f}; o {r['o']:.2f}, h " + " ".join(f"{x:+.2f}" for x in r['h']) + "; worse: " + ", ".join(f"{k} {v:.0f}" for k, v in r['worse'].items()) + f"; light's halos {r['light']:.0f} at f {r['light_f']:.2f} (o {r['light_o']:.2f})"


def poisson(T, D, nh):
    """guessed sky covariance from the simulation's mean counts and the number of sky hosts (no companion on the sky read): [225, 225]"""
    i1, h0 = int(np.flatnonzero(FG == 1.)[0]), int(np.flatnonzero(HG == 0)[0]); K = T[i1, h0].sum(0).sum(-1) / D[h0].sum(-1)[:, :, None, None]; C = np.zeros((225, 225))
    for si in range(3):
        for c in range(3):
            for b in range(5): j = np.ravel_multi_index((si, c, b, 0), (3, 3, 5, 5)); C[j:j + 5, j:j + 5] = (np.diag(K[si, c, b, :5]) + np.outer(FAC, FAC) * K[si, c, b, 5]) * 1.5 / nh[si, c]
    return C


def nhosts():
    o = np.zeros((3, 3))
    for i, s in enumerate(SM): H, k, w = skyhosts(s); c = np.digitize(H["lm"][k], L.MB) - 1; o[i] = [w[c == j].sum() ** 2 / (w[c == j] ** 2).sum() for j in range(3)]
    return o
