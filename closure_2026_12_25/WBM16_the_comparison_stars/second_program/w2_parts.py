"""WBM16 second program: the sums and words of parts 1 to 4, as plain functions of arrays, so that the tests use the very same code as the reading."""
from w2_lib import *

step = lambda D, E=STEPS: np.searchsorted(E, D, side="right")               # 0 below the line, then 1 ... for the steps


# ---------------------------------------------------------------- part 1
def cases(H, A):
    """halves over the line: star, D of this half, z = the other half's bend along this one / this one. H (star, 2) in units of its middle, A (star, 2, east/north); a half without a path has D = 0"""
    i, h = np.nonzero(H > FIRM); a, b = A[i, h], A[i, 1 - h]; return i, H[i, h], (a * b).sum(1) / (a * a).sum(1)


def k_table(O, share, E, sel=None, v_ok=None):
    """k per step of the half's D from planted bends: (sum of z with the hidden star - sum without) / (cases with - cases without), same noise in both. Every star weighs by our cuts and by the share on no list at its whole-star step.
    Second result: cases by noise alone per star. So counted, n (1 - mean z / k) is exactly the number of cases the noise alone would give."""
    m = O["ok"]; bF = O["b"]; kh = np.array([np.median(np.r_[O["H1"][:, bF == i, 0][m[:, bF == i]], O["H1"][:, bF == i, 1][m[:, bF == i]]]) / MED for i in range(10)]); n, S1 = np.zeros((2, len(E))), np.zeros((2, len(E))); w = O["w"] * share[step(O["Dn"])]
    if sel is not None: w = w * sel[None]
    for a, (H, A) in enumerate(((O["H1"], O["A1"]), (O["H0"], O["A0"]))):
        for s in range(len(H)): i, d, z = cases(H[s] / kh[bF][:, None], A[s]); q = step(d, E); n[a] += np.bincount(q, w[s, i], len(E)); S1[a] += np.bincount(q, w[s, i] * z, len(E))
    dn, dz = n[0] - n[1], S1[0] - S1[1]; k = dz / np.maximum(dn, 1e-9); good = dn > 2                       # sets are summed, so 2 is a few dozen cases
    for j in range(2, len(E)): k[j] = k[j] if good[j] else k[j - 1]
    return np.clip(k, .05, 1.2), n[1][1:].sum() / max(w.sum(), 1e-9)


def chance_cases(d, z, k, E, z0=0.):
    """c, its error (cases drawn again with a free number; half of 1 - k), and the parts by step.
    z0: mean z of chance cases, read from TURNS, whose halves share nothing. The rules take 0. It is a little above: halves that disagree raise the whole star's scatter, which sets the errors of both, and so fall below the line more often. n = real + chance and sum z = k real + z0 chance give (1 - z/k) / (1 - z0/k)."""
    q = step(d, E); m = q > 0; kk = k[q[m]]; f = 1 / (1 - z0 / kk); v = (1 - z[m] / kk) * f; by = np.bincount(q[m], v, len(E))[1:]; ek = np.sum(z[m] / kk ** 2 * f * np.abs(1 - kk) / 2); return v.sum(), float(np.hypot(np.sqrt((v ** 2).sum()), ek)), by, np.bincount(q[m], minlength=len(E))[1:]


def self_k(d, z, km, kg, N, E, z0):
    """k hangs on the noise that lifts bends over the line. km, kg: (k per step, chance cases per star) of skies with MATCHED and with plain Gaussian noise. Taken in between, where the noise makes as many cases as are found. Returns k and the place"""
    lam = 1.; mix = lambda: lam * km[0] + (1 - lam) * kg[0]
    for _ in range(40): c = chance_cases(d, z, mix(), E, z0)[0]; lam += .5 * (np.clip((c / N - kg[1]) / max(km[1] - kg[1], 1e-9), 0, 1) - lam)
    return mix(), float(lam)


def word1(c, e, M, T):
    m, t = abs(M - c) / e, abs(T - c) / e
    return "MATCHED HOLDS" if m <= 2 and t >= 3 else "TURNS HOLD" if t <= 2 and m >= 3 else "NEITHER" if m >= 3 and t >= 3 else "CANNOT TELL"


# ---------------------------------------------------------------- part 2
def lists(D, fk, p, g=None, n=1000):
    """bending field stars by step on the acceleration list, on a list of orbits, on neither, chance off (p: chance per star at each step). Shares with errors from stars drawn again."""
    q = step(D); grp = np.select([fk == 1, np.isin(fk, (2, 3, 4))], [0, 1], 2); T = np.array([np.bincount(q[grp == a], minlength=7) for a in range(3)]); N = T.sum(1); X = T[:, 1:] - N[:, None] * p[None]; sh = lambda X: np.maximum(X, 0) / np.maximum(np.maximum(X, 0).sum(0), 1e-9); g = g or np.random.default_rng(2); B = np.array([sh(g.poisson(T[:, 1:]) - N[:, None] * p[None]) for _ in range(n)]); return T, X, sh(X), B.std(0)


# ---------------------------------------------------------------- part 3 and 4: one set of stars and pairs
class Data:
    """pairs: bend (n, 2), v; field: bend, w, k (list), hi (fainter half); teachers likewise; gone pairs: k (m, 2), hi (m, 2), v"""
    def __init__(s, pb, pv, fb, fw, fk, fh, tb, tk, th, gk, gh, gv, ph=None, gw=GONEW): s.pb, s.pv, s.fb, s.fw, s.fk, s.fh, s.tb, s.tk, s.th, s.gk, s.gh, s.gv, s.ph, s.gw = pb, pv, fb, fw, fk, fh, tb, tk, th, gk, gh, gv, ph, gw

    def draw(s, g):
        """how often each pair, field star, teacher and gone pair is drawn; None: once"""
        return [np.ones(n) if g is None else g.multinomial(n, np.full(n, 1 / n)).astype(float) for n in map(len, (s.pv, s.fb, s.tb, s.gv))]

    def gone(s, W, own=None):
        """chance to bend of the gone stars (m, 2): of the teachers of the same kind and half of brightness (controls and listed field stars), or of field stars on no list. own: teachers (bend, kind) that replace them, by kind only"""
        cls = lambda k: np.select([k == 1, np.isin(k, (2, 3)), k == 4], [0, 1, 2], 3); r = np.zeros((4, 2)); wf, wt = W[1], W[2]
        for h in (0, 1):
            m = (s.fk == 0) & (s.fh == h); r[3, h] = (s.fb * s.fw * wf)[m].sum() / max((s.fw * wf)[m].sum(), 1e-9)
            for c in range(3): a, b = (cls(s.fk) == c) & (s.fh == h), (cls(s.tk) == c) & (s.th == h); r[c, h] = ((s.fb * wf)[a].sum() + (s.tb * wt)[b].sum()) / max(wf[a].sum() + wt[b].sum(), 1e-9)
        if own is not None:
            for c in range(3): m = cls(own[1]) == c; r[c] = own[0][m].mean() if m.any() else r[c]
        s.rate = r; return r[cls(s.gk), s.gh.astype(int)]

    def with_speed(s, p, W):
        """chance to bend of a gone pair whose speed is known: 1 - (1 - p) x (share of kept pairs without a bend at this speed) / (share of gone pairs of its kind at this speed). Taken: a listed pair without a bend is fast as often as any pair without a bend."""
        k = np.where((s.gk == 1).any(1), 0, np.where(np.isin(s.gk, (2, 3)).any(1), 1, np.where((s.gk == 4).any(1), 2, 3))); kept = W[0] * ~s.pb.any(1); out = p.copy()
        for sel in (lambda v: v > 1.2, lambda v: v < .8):
            f0 = (kept * sel(s.pv)).sum() / kept.sum()
            for c in range(4): m = k == c; F = (W[3] * sel(s.gv))[m].sum() / max(W[3][m].sum(), 1e-9); x = m & sel(s.gv); out[x] = np.clip(1 - (1 - p[x]) * f0 / max(F, 1e-9), 0, 1)
        return out

    def q(s, g=None, half=None, small=True):
        """bending stars per thousand among our pairs' stars before the lists, over the same in the field"""
        W = s.draw(g); pg = s.gone(W); wg = np.repeat(W[3][:, None], 2, 1) * s.gw; wp = np.repeat(W[0][:, None], 2, 1); wf = s.fw * W[1]
        if half is not None: wg = wg * (s.gh == half); wp = wp * (s.ph == half); wf = wf * (s.fh == half)
        if not small: wg = wg * (s.gk != 5)
        a = ((s.pb * wp).sum() + (pg * wg).sum()) / (wp.sum() + wg.sum()); b = (s.fb * wf).sum() / wf.sum(); return a / b, 1e3 * a, 1e3 * b

    def carried(s, g=None, twins=None, own=None, speed=False):
        """B, number of fast pairs, Newton's number, shares of fast and slow pairs that bend; before the lists"""
        W = s.draw(g); pg = s.gone(W, own); bg = 1 - (1 - pg[:, 0]) * (1 - pg[:, 1]); bg = s.with_speed(bg, W) if speed else bg; b = np.r_[s.pb.any(1), bg]
        v = np.r_[s.pv, s.gv]; w = np.r_[W[0], W[3] * s.gw]; f, l = v > 1.2, v < .8; sf = (w * b)[f].sum() / w[f].sum()
        if twins is None: ss = (w * b)[l].sum() / w[l].sum()
        else: F, Tw = twins; ss = (w[F] * b[Tw].mean(1)).sum() / w[F].sum()
        return (sf - ss) * w[f].sum(), w[f].sum(), NEWTON * w.sum(), sf, ss


def draws(f, n=1000, seed=4):
    g = np.random.default_rng(seed); return np.array([f(g) for _ in range(n)])


def word3(q, e): return "MORE" if q - 3 * e > 1 else "FEWER" if q + 3 * e < 1 else "ALIKE" if abs(q - 1) <= 2 * e and e <= .2 else "CANNOT TELL"


# ---------------------------------------------------------------- fast pairs per bending fast pair, from skies before any list
def R_of(v, bend, w, newton=NEWTON):
    """(fast pairs - Newton's) / (bending fast pairs - what slow pairs' share would give). w: weight per set and pair"""
    f, s = w * (v > 1.2), w * (v < .8); ps = (s * bend).sum() / s.sum(); return float((f.sum() - newton * w.sum()) / ((f * bend).sum() - ps * f.sum()))


SPANS = ((3, 10), (10, 30), (30, 100), (100, 150), (150, 200), (200, 300), (300, 1000), (1000, 1e12))
def r_of(v, bend, w, P, newton=NEWTON):
    """the same for pairs with one hidden star, by its period (P: set, pair, 2); and the number of bending fast pairs per sky"""
    f, s = w * (v > 1.2), w * (v < .8); ps = (s * bend).sum() / s.sum(); one = (P > 0).sum(2) == 1; mx = P.max(2); O = []
    for a, z in SPANS: m = one & (mx > a) & (mx <= z); x = (f * m * bend).sum() - ps * (f * m).sum(); O.append((((f * m).sum() - newton * (w * m).sum()) / x if x > .5 else np.nan, (f * m * bend).sum()))
    return np.array(O)
