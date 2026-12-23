"""WFI18 common parts: simulated signals and pulls of lone hosts when one physical thing is changed. Uses WFI7's and WFI10's programs read only (WFI10_STORE, WFI7_STORE, WFI7_CAT as there; WFI18_STORE for this lane's tables). Reads no shear by itself.
kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys, math, json, pickle; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "WFI10_one_halo_for_all"))
from wfi10_fit import *; HERE = os.path.dirname(os.path.abspath(__file__)); ST18 = os.environ["WFI18_STORE"]; NAMES = ("light", "middle", "heavy")
GRID = dict(G=np.linspace(0, 3, 13), E=np.r_[.08, .1, .12, .15, .2, .25, .3, .4, .5, .7, 1., 1.5, 3.], C=np.r_[0., .05, .1, .15, .2, .3, .4, .5, .7, 1.])        # phi; edge and core in virial radii. phi above 1 is more gas than there is, kept for the pattern only
FG, LAM = .157, 3.                                                                                                  # cosmic share of ordinary matter; how far the gas goes, in units of the old radius
def nfw(M, Rv, c, tau=2.6):
    """density in Msun/kpc^3 of WFI7's halo: M within Rv"""
    rs = Rv / c; t = tau * c; f = lambda x: (t * t / (t * t + x * x)) ** 2 / (x * (1 + x) ** 2); x = np.geomspace(1e-5, c, 4000); m = TZ(4 * np.pi * x ** 3 * f(x), np.log(x)); return lambda r: M / rs ** 3 / m * f(np.maximum(r / rs, 1e-6))
def m3(rho, r): x = np.geomspace(1e-4, r, 3000); return TZ(4 * np.pi * x ** 3 * rho(x), np.log(x))
def dsig(rho, R=RM, rmax=6e4, n=1500, edge=None):
    """excess surface density in Msun/pc^2 of a round density that stops at edge"""
    out = []; E = rmax if edge is None else edge
    for x in R:
        if x >= E: out.append(m3(rho, E) / np.pi / x ** 2); continue
        u = np.linspace(0, np.arccosh(E / x), n); r = x * np.cosh(u); S = 2 * TZ(rho(r) * r, u); out.append((m3(rho, x) + TZ(4 * np.pi * r * r * rho(r) * (1 - np.tanh(u)) * x * np.sinh(u), u)) / np.pi / x ** 2 - S)
    return np.array(out) / 1e6
RT = np.geomspace(30, 300, 60); TW = RT ** -.2                                                                      # companions' places: number per volume as r^-2.2
def pullmean(M, a, b): u = (RT >= a) & (RT <= b); return TZ(TW[u] * M[u] / RT[u], RT[u]) / TZ(TW[u], RT[u])       # mean of r g, the virial measure of speed squared
def relation():
    """middle virial radius (kpc) and concentration of the box's halos by log mass"""
    g, h = pickle.load(open(os.path.join(STORE, "um.pkl"), "rb")); K_ = pickle.load(open(os.path.join(STORE, "kernel_2.6.pkl"), "rb")); M, Rv = h[:, 3] / .7, h[:, 4] * .842842 / .7; lM = np.log10(M); c = K_.conc(M, Rv, h[:, 5]); q = np.arange(11.4, 15.01, .2); return q, np.array([np.median(Rv[abs(lM - x) < .1]) / (10 ** x) ** (1 / 3) for x in q]), np.array([np.median(c[abs(lM - x) < .1]) for x in q])
def tables():
    """[kind][number, mass, radius]: own signal over the untouched one; and the pull likewise, all / inner / outer"""
    p = os.path.join(ST18, "own.pkl")
    if os.path.exists(p): return pickle.load(open(p, "rb"))
    q, rv, cc = relation(); o = {k: (np.zeros((len(v), len(q), len(RM))), np.zeros((len(v), len(q), 3))) for k, v in GRID.items()}
    for j, lM in enumerate(q):
        M = 10 ** lM; Rv, c = rv[j] * M ** (1 / 3), cc[j]; Ms = 10 ** np.interp(lM, (12., 12.5, 13., 13.5, 14.), (10.6, 10.85, 11.05, 11.2, 11.35)); H = nfw(M - Ms, Rv, c); st = Ms / np.pi / RM ** 2 / 1e6; base = dsig(H); mb = np.array([m3(H, r) for r in RT]); pb = lambda m: np.array([pullmean(m + Ms, a, b) for a, b in ((30, 300), (30, 150), (150, 300))])
        for k, v in GRID.items():
            for i, x in enumerate(v):
                if k == "G": f = x * max(FG - Ms / M, 0) * M / (M - Ms); W = lambda r: H(r / LAM) / LAM ** 3; s = (1 - f) * base + f * dsig(W); m = (1 - f) * mb + f * np.array([m3(W, r) for r in RT])
                if k == "E": s = dsig(H, edge=x * Rv); m = np.array([m3(H, min(r, x * Rv)) for r in RT])
                if k == "C":
                    if x == 0: s, m = base, mb
                    else: r1 = x * Rv; m1 = m3(H, r1); d1 = 3 * m1 / 4 / np.pi / r1 ** 3; W = lambda r: np.where(r < r1, d1, H(r)); s = dsig(W, n=6000); m = np.where(RT < r1, m1 * (RT / r1) ** 3, mb)
                o[k][0][i, j] = (s + st) / (base + st); o[k][1][i, j] = pb(m) / pb(mb)
    pickle.dump((q, o), open(p, "wb"), 4); return q, o
def changed(sim, i, v, kind, x, tab=None):
    """ring signal of class i with weights v when the own halos are changed; the surroundings stay; and the mean factor on the pull (weighted by the untouched pull)"""
    q, o = tables() if tab is None else tab; A, P = o[kind]; g = GRID[kind]; f = np.clip(np.interp(x, g, np.arange(len(g))), 0, len(g) - 1.0001); a = int(f); f -= a; A, P = (1 - f) * A[a] + f * A[a + 1], (1 - f) * P[a] + f * P[a + 1]; D = sim.C[i]; m = np.clip((np.log10(D["M"]) - q[0]) / .2, 0, len(q) - 1.0001); j = m.astype(int); m = (m - j)[:, None]
    r = (1 - m) * A[j] + m * A[j + 1]; own = (v[:, None] * D["B"][0] * r).sum(0) / v.sum(); w = v * D["M"] ** (2 / 3); return ring(own) + sim.halo(i, v, part="around"), (w[:, None] * ((1 - m) * P[j] + m * P[j + 1])).sum(0) / w.sum()
