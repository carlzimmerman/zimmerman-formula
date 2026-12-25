"""My own MOND formula for made-up skies.
Newton part: S_N^2 = G M / (8 r)   (r = projected half-light radius; virial factor 8, the same for every body).
Pull at the half-light sphere, g_Ni = G (M/2) / (4r/3)^2.  Outside pull: Milky Way's flat curve V = 200 km/s, g = V^2/R, turned back to
its Newtonian value g_Ne = g mu(g/a0).  Speed: S^2 = S_N^2 * nu((g_Ni + g_Ne)/a0).  Newton: nu = 1.
All three exponents stay inside class 1 (checked in twin_step2)."""
import numpy as np
G = 4.30091e-3                 # pc (km/s)^2 / Msun
A0U = 1e-10*3.0857e16/1e6      # 1e-10 m/s^2 in (km/s)^2/pc
NU = dict(simple=lambda y: 0.5+np.sqrt(0.25+1/y), standard=lambda y: np.sqrt(0.5+np.sqrt(0.25+1/y**2)),
          exp=lambda y: 1/(-np.expm1(-np.sqrt(y))))
def back(g, nu):               # gN with gN*nu(gN) = g   (a0 = 1), by halving
    lo, hi = np.full_like(g, -40.0), np.log(g)+1e-9
    for _ in range(80):
        m = 0.5*(lo+hi); f = np.exp(m)*nu(np.exp(m)) > g
        hi = np.where(f, m, hi); lo = np.where(f, lo, m)
    return np.exp(0.5*(lo+hi))
def lnS(lM, lr, lR, fn="simple", a0=1.2, efe=True, V=200.0):
    M, r, R = np.exp(lM), np.exp(lr), np.exp(lR)
    s2 = G*M/(8*r)
    if fn == "newton": return 0.5*np.log(s2)
    nu, a = NU[fn], a0*A0U
    y = G*M/2/(4*r/3)**2/a
    if efe: y = y+back(V**2/(R*1e3)/a, nu)
    return 0.5*np.log(s2*nu(y))
LAWS = [(f, a, True) for f in ("simple", "standard", "exp") for a in (0.6, 1.2, 2.4)]+[("newton", 0, False)]
