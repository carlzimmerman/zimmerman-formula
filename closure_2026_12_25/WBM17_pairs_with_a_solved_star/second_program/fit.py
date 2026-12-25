"""Step 2b. The fit of the whole spread of ln x in seven steps of pull, and the second way."""
from common import *
import sky
from scipy.optimize import minimize
EDGE = np.array([.35, .7, 1.2, 2, 4, 10])
DB = np.r_[-99, np.arange(-3, 1.0001, .1), 99]       # steps of the data in ln x

def pull(p, foot): return GMS*p['M']/(p['sep']*KAU)**2/A0[foot]
def step(y): return np.digitize(y, EDGE)

def stack(H, st, w=None):
    """H [2 hidden, 4 boosts, pair, fine] to cumulated spreads per step of pull"""
    w = np.ones(H.shape[2]) if w is None else w
    T = np.stack([np.tensordot(H[:, :, st == j], w[st == j], axes=([2], [0])) for j in range(7)], 2)
    n = T.sum(-1, keepdims=True); T = T/np.where(n > 0, n, 1)
    return np.concatenate([np.zeros(T.shape[:-1] + (1,)), np.cumsum(T, -1)], -1)

def lag(b):
    B = sky.BETAS
    return np.array([np.prod([(b - B[j])/(B[i] - B[j]) for j in range(4) if j != i]) for i in range(4)])

def model(CT, b, c, h):
    F = (1 - h)*np.tensordot(lag(b), CT[0], 1) + h*np.tensordot(lag(b), CT[1], 1)
    t = np.clip((DB - c - sky.LO)/(sky.HI - sky.LO)*sky.NF, 0, sky.NF); i = np.minimum(t.astype(int), sky.NF - 1); f = t - i
    P = np.diff(F[:, i]*(1 - f) + F[:, i + 1]*f, axis=1)
    return np.maximum(P, 0)*(1 - 1e-4) + 1e-4/P.shape[1]

def count(lx, st, w=None): return np.histogram2d(st, lx, [np.arange(-.5, 7), DB], weights=w)[0]

def fit(CT, N, hfix=None):
    """returns beta, ln scale, h, minus ln likelihood"""
    def L(v):
        b, c, h = v[0], v[1]*.1, (v[2]*.2 if hfix is None else hfix); pen = 0
        for q, a, z in ((b, -1.5, 2.5), (c, -.3, .3), (h, 0, .8)):
            pen += 1e3*(max(a - q, 0) + max(q - z, 0))
        b = min(max(b, -1.5), 2.5); c = min(max(c, -.3), .3); h = min(max(h, 0), .8)
        return -(N*np.log(model(CT, b, c, h))).sum() + pen
    best = None
    for s in ([0, 0, .5], [1, 0, .5]):
        s = np.array(s, float)[:3 if hfix is None else 2]
        sim = np.vstack([s] + [s + .4*row for row in np.eye(len(s))])
        r = minimize(L, s, method='Nelder-Mead', options=dict(xatol=2e-3, fatol=2e-3, maxiter=600, initial_simplex=sim))
        if best is None or r.fun < best.fun: best = r
    return best.x[0], best.x[1]*.1, (best.x[2]*.2 if hfix is None else hfix), best.fun

# ---------- the registered gamma, unchanged
sys.path.insert(0, REPO + '/prep_2026/gaia_dr4_prep')
_mod = {}
def registered(foot):
    import wide_binary_pipeline as W
    f = BIG + '/registered_model.npz'
    if not _mod:
        if not os.path.exists(f):
            rng = np.random.default_rng(20261216); pop = W.make_population(3_000_000, rng, dr4=True)
            a = W.model_medians(pop, W.A0_CAN, W.GRID, rng); b = W.model_medians(pop, W.A0_ALT, W.GRID, rng)
            np.savez(f, ca=a[0], cs=a[1], aa=b[0], as_=b[1])
        z = np.load(f); _mod['canonical'] = (z['ca'], z['cs']); _mod['alt'] = (z['aa'], z['as_'])
    return W, _mod[foot]

def gamma_reg(x, y, foot, seed=1):
    W, mod = registered(foot)
    m, s, _ = W.bin_medians(np.log10(y), x, boot=200, rng=np.random.default_rng(seed))
    r = W.fit_gamma(m, s, mod, W.GRID)
    return r[0], r[4]
