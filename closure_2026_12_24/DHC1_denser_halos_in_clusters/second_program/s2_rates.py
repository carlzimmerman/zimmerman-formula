"""Step 2: how fast a member's calm charge breaks: K x 200 km/s x density x share of meetings at 900 km/s or more,
averaged over the orbit, for members seen inside the voting zone. Cluster: NFW, c = 5, r200 = sqrt(3) sigma / (10 H0)."""
from common2 import *
from scipy.special import erf

Cc = 5.0
mc = lambda y: np.log(1 + y) - y / (1 + y)
RG = np.exp(np.linspace(np.log(1e-4), np.log(1e3), 4000))            # r / r200
RHO = 1 / (Cc * RG * (1 + Cc * RG) ** 2)                             # rho / rho_s
PHI = -np.log(1 + Cc * RG) / (mc(Cc) * RG)                           # in V200^2 = 3 sigma^2
FRC = mc(Cc * RG) / mc(Cc) / RG ** 2


def cumout(y, x):
    s = 0.5 * (y[1:] + y[:-1]) * np.diff(x)
    return np.concatenate([np.cumsum(s[::-1])[::-1], [0]])


SIG2 = cumout(RHO * FRC, RG) / RHO                                   # Jeans, one direction, isotropic; V200^2


def share(v, s, W=W_B):
    """chance that a charge drawn from a round Gaussian of spread s (one direction) meets a body moving at v with W or more"""
    v = np.maximum(v, 1e-6 * s)
    a, b = (W - v) / (np.sqrt(2) * s), (W + v) / (np.sqrt(2) * s)
    slow = 0.5 * (erf(a) + erf(b)) - s / (v * np.sqrt(2 * np.pi)) * (np.exp(-a * a) - np.exp(-b * b))
    return 1 - slow


def eddington():
    """f(e) of an isotropic NFW tracer in its own field, e = -E"""
    psi = -PHI
    # rho as function of psi, both falling outward; f(e) = 1/(sqrt8 pi^2) Int_0^e d2rho/dpsi2 / sqrt(e-psi) dpsi
    o = np.argsort(psi)
    p, r = psi[o], RHO[o]
    d1 = np.gradient(r, p)
    d2 = np.gradient(d1, p)
    e = np.linspace(p[0] * 1.5, p[-1] * 0.999, 1500)
    f = np.empty(len(e))
    for i, ee in enumerate(e):
        t = np.linspace(0, np.sqrt(ee - p[0]), 1500)                 # psi = e - t^2
        y = 2 * np.interp(ee - t * t, p, d2)
        f[i] = np.sum(0.5 * (y[1:] + y[:-1]) * np.diff(t))
    return e, np.maximum(f, 0)


E_, F_ = eddington()


def draw(n, rng, rmax=1.0):
    """members inside r200: place from the NFW mass, speed from f(e)"""
    y = rng.random(n) * mc(Cc * rmax)
    r = np.interp(y, mc(Cc * RG), RG)
    psi = -np.interp(r, RG, PHI)
    v = np.empty(n)
    q = np.linspace(0, 1, 401)
    for s in range(0, n, 2000):
        ps = psi[s:s + 2000, None]
        vv = q[None] * np.sqrt(2 * ps)
        w = vv ** 2 * np.interp(ps - vv ** 2 / 2, E_, F_, left=0)
        cw = np.cumsum(w, 1)
        cw /= cw[:, -1:]
        k = rng.random(len(ps))
        for i in range(len(ps)):
            v[s + i] = np.interp(k[i], cw[i], vv[i])
    mu = rng.uniform(-1, 1, n)
    return r, v, mu


def orbit_nodes(r, v, mu, nt=48):
    """radii along each orbit at even steps of time (weights), by turning points and a sine rule"""
    E = v * v / 2 + np.interp(r, RG, PHI)
    L2 = (r * v) ** 2 * (1 - mu * mu)
    g = lambda x: 2 * (E - np.interp(x, RG, PHI)) - L2 / x ** 2
    lo, hi = np.full(len(r), 1e-4), r.copy()
    a, b = r.copy(), np.full(len(r), 1e3)
    # inner turning point below r, outer above r (at r the radial speed squared is >= 0)
    for _ in range(60):
        m = np.sqrt(lo * hi)
        pos = g(m) > 0
        hi = np.where(pos, m, hi)
        lo = np.where(pos, lo, m)
        m2 = np.sqrt(a * b)
        pos = g(m2) > 0
        a = np.where(pos, m2, a)
        b = np.where(pos, b, m2)
    rp, ra = hi, a
    th = (np.arange(nt) + 0.5) / nt * np.pi - np.pi / 2
    x = 0.5 * (rp + ra)[:, None] + 0.5 * (ra - rp)[:, None] * np.sin(th)[None]
    vr2 = 2 * (E[:, None] - np.interp(x, RG, PHI)) - L2[:, None] / x ** 2
    dt = 0.5 * (ra - rp)[:, None] * np.cos(th)[None] / np.sqrt(np.maximum(vr2, 1e-12)) + 1e-12
    vt = np.sqrt(np.maximum(2 * (E[:, None] - np.interp(x, RG, PHI)), 0))
    return x, vt, dt / dt.sum(1, keepdims=True)


class Rates:
    def __init__(self, n=40000, seed=11):
        rng = np.random.default_rng(seed)
        self.r, self.v, mu = draw(n, rng)
        self.x, self.vt, self.w = orbit_nodes(self.r, self.v, mu)
        # look from a random side
        c = rng.uniform(-1, 1, n)
        self.R = self.r * np.sqrt(1 - c * c)
        # speed along the line of sight: radial part and one sideways part
        ph = rng.uniform(0, 2 * np.pi, n)
        self.vl = self.v * (mu * c + np.sqrt(1 - mu ** 2) * np.sqrt(1 - c * c) * np.cos(ph)) * np.sqrt(3.0)   # in sigma

    def gam(self, sig):
        """1/Gyr for every member, in a cluster of this spread"""
        r2 = r200_of(sig)
        rhos = 3 * sig ** 2 * r2 / G / (4 * np.pi * (r2 / Cc) ** 3 * mc(Cc)) * COLD
        rho = rhos / (Cc * self.x * (1 + Cc * self.x) ** 2)
        s = np.sqrt(3 * np.interp(self.x, RG, SIG2)) * sig
        y = K_MEET * CM2G * 200 * rho * share(self.vt * np.sqrt(3) * sig, s)
        return (y * self.w).sum(1) / GYR

    def zone(self, rin=0.0, rout=0.5, vmax=1.5):
        return (self.R >= rin) & (self.R < rout) & (np.abs(self.vl) < vmax)


SGRID = np.array([200, 250, 300, 350, 400, 450, 500, 550, 600, 700, 800, 900, 1000, 1200, 1400, 1600.0])

if __name__ == "__main__":
    R = Rates()
    print("spread of the members along the line of sight, in sigma: all %.3f, within 0.5 r200 %.3f"
          % (R.vl.std(), R.vl[R.R < 0.5].std()))
    print("one-direction Jeans spread at 0.1, 0.3, 1 r200, in sigma:", np.sqrt(3 * np.interp([.1, .3, 1], RG, SIG2)).round(3))
    z = R.zone()
    tab = []
    print("share of the drawn members that is seen inside the zone %.3f" % z.mean())
    print("sigma  breakings per Gyr: median, lowest sixth, highest sixth")
    zones = [(0, .1), (.1, .2), (.2, .3), (.3, .5), (.5, .75), (.75, 1.0)]
    for s in SGRID:
        g = R.gam(s)
        q = np.percentile(g[z], [50, 100 / 6, 500 / 6])
        zz = [np.median(g[R.zone(a, b)]) for a, b in zones]
        tab.append([s, q[0], q[1]] + zz)
        print("%5.0f  %.4f %.4f %.4f   by zone %s" % (s, *q, " ".join("%.3f" % k for k in zz)))
    np.save(os.path.join(OUT, "rates.npy"), np.array(tab))
