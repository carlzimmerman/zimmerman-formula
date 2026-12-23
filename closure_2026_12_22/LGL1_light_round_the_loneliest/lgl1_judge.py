"""LGL1 the judge: chi-square of the measured numbers (5 steps of star mass x 4 rings) for the law on what a galaxy holds (b = 0, one level) and for the simulated halos. kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from lgl1_meas import *
SB, SA, LO, HI = .20, .15, np.log(.65), np.log(1.05)      # LDR3's: common error of the law's slope; the halos' level (here in signal); the law's level between stars alone and stars with 0.9 of gas
MAINR = (0, 1, 2, 3); LINE = 6.
def errors(s):
    """shape noise from the cross shear, widened per ring by the jackknife where that is larger (check K5)"""
    e = s.noise() * np.array(json.load(open(os.path.join(HG, "lgl1_checks.json")))["inflate"])[None]; return np.where(np.isfinite(e), e, 1e6)      # a step of star mass without lenses does not count
def chi(d, C): return float(d @ np.linalg.solve(C, d))
def cut_(x, r): return x[..., list(r)].reshape(x.shape[:-2] + (-1,))
def judge(y, e, G, hs, r=MAINR, line=LINE, V=None):
    """y, e: [bins, rings]; G: the law's grid; hs: list of simulated halos (the better counts); V: full error matrix instead of e"""
    v = cut_(y, r); D = np.diag(cut_(e, r) ** 2) if V is None else V; n = int((cut_(e, r) < 1e5).sum()); j0 = int(np.argmin(np.abs(GB))); g = np.array([[np.interp(l, GA, x) for x in cut_(G[:, j0], r).T] for l in np.linspace(LO, HI, 33)]); jb = [(cut_(G[int(np.argmin(np.abs(GA - l))), j0 + 1], r) - cut_(G[int(np.argmin(np.abs(GA - l))), j0 - 1], r)) / (GB[j0 + 1] - GB[j0 - 1]) for l in np.linspace(LO, HI, 33)]
    cl = [chi(v - a, D + SB ** 2 * np.outer(b, b)) for a, b in zip(g, jb)]; k = int(np.argmin(cl)); ch = [chi(v - x, D + SA ** 2 * np.outer(x, x)) for x in (cut_(h, r) for h in hs)]; i = int(np.argmin(ch)); d = ch[i] - cl[k]; pl, ph = float(C2.sf(cl[k], n - 1)), float(C2.sf(ch[i], n)); w = "NEITHER" if pl < .01 and ph < .01 else "ONE CURVE OF THE LAW" if d >= line and pl > .01 else "ORDINARY HALOS" if d <= -line and ph > .01 else "CANNOT TELL"
    return dict(word=w, D=d, law=cl[k], halo=ch[i], which=i, pl=pl, ph=ph, level=float(np.exp(np.linspace(LO, HI, 33)[k])), stars=cl[int(np.argmin(np.abs(np.exp(np.linspace(LO, HI, 33)) - .69)))], both=cl[int(np.argmin(np.abs(np.exp(np.linspace(LO, HI, 33)) - 1.)))])
