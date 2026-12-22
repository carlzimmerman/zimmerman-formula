"""Step 3a: the Jeans tables against the exact answer. In the flat-speed limit a power law of slope g gives sig = V/sqrt(g)."""
from b_fit import *
import time
t = time.time(); m = Model(1e-10); print(f"tables {time.time()-t:.1f} s")
# very low mass: b << a0 so g = sqrt(GMa0)/r
for g in (1.8, 2.2, 2.6):
    T = m.table(g, g); M = 10 ** LM[0]; V = (GN * M * MSUN * 1e-10) ** .25 / 1e3; b = GN * M * MSUN / (100 * KPC) ** 2; print(g, np.round(np.exp(T[[0, 12, 25], 0]) * np.sqrt(g) / V, 4), "newton/a0 at 100 kpc", b / 1e-10)
# direct 3D Monte Carlo of the broken power law and the full law at one mass
rng = np.random.default_rng(1); g1, g2, M = 2.0, 2.4, 3e11; r = np.exp(np.linspace(np.log(20.), np.log(3e4), 6001)); n = np.where(r < RB, (r / RB) ** -g1, (r / RB) ** -g2); ga = lawg(M, r, 1e-10) * KPC / 1e6; dl = np.log(r[1] / r[0]); y = n * ga * r; I = np.r_[np.cumsum((.5 * (y[1:] + y[:-1]) * dl)[::-1])[::-1], 0]; s2 = I / n
cum = np.r_[0, np.cumsum(.5 * ((n * r ** 3)[1:] + (n * r ** 3)[:-1]) * dl)]; sel = r < 3e3; x = np.interp(rng.random(6000000) * cum[sel][-1], cum, r); mu = rng.uniform(-1, 1, len(x)); Rp = x * np.sqrt(1 - mu ** 2); v = rng.standard_normal(len(x)) * np.sqrt(np.interp(x, r, s2)); T = m.table(g1, g2)
for a, b in ((35, 45), (90, 110), (240, 260)):
    k = (Rp > a) & (Rp < b); print(f"R {a}-{b}: Monte Carlo {v[k].std():.1f} +- {v[k].std()/np.sqrt(2*k.sum()):.1f}, tables {np.exp(m.lnsig(T, m.prepare(np.array([(a*b)**.5]), np.array([np.log10(M)])), 0.))[0]:.1f}")
c = np.histogram(Rp, FINE)[0].astype(float); print("slopes back", np.round(m.slopes(c, np.sqrt(c)), 3), "true", g1, g2)
