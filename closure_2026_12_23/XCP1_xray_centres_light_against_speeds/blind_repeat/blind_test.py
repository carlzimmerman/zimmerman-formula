"""quick checks of the library against direct sums (no data)"""
from blind_lib import *
F, S = light_model(1., 4.); print("excess", np.round(F, 3)); 
# direct check: isotropic NFW spread from the known fit of Lokas & Mamon: self-consistent tracers
print("spread/V200, c=cg=4 at R=.1,.3,.5,1:", np.round(spread_los(1., 4., 4., np.array([.1, .3, .5, 1.])), 3))
# scaling: mass 2 at same shape must equal V x 2^(1/3) at R x 2^(1/3)
print("scaling", spread_los(2., 4., 4 / 2 ** (1 / 3), np.array([.5 * 2 ** (1 / 3)])) / spread_los(1., 4., 4., np.array([.5])), 2 ** (1 / 3))
# brute-force 3D check of the projected numbers
r = np.geomspace(1e-4, 200, 400001); x = r; rho = 1 / (x * (1 + x) ** 2)
for R in (.4, 1.7): 
    t = np.linspace(0, 12, 200001); q = R * np.cosh(t); print("sigma", nfw_sigma(np.array([R]))[0], .5 * 2 * trapz(q / (q * (1 + q) ** 2), t))
# speeds: draw from the model and read it back
rng = np.random.default_rng(1); H = np.zeros((20, NV)); sig = spread_los(1., 4., 3.)
for j in range(20):
    x = np.exp(.3 * rng.normal(size=40000) - .09); v = np.abs(rng.normal(size=40000) * sig[j] * np.sqrt(.7) * x); u = rng.random(40000) < .15; v[u] = 4 * rng.random(u.sum()); H[j] = np.histogram(v, VE)[0]
p = fit_speed(H, sig); print("read back S", np.exp(p[0]), "tau", np.exp(p[1]), "floor", np.round(1 / (1 + np.exp(-p[2:])), 3))
