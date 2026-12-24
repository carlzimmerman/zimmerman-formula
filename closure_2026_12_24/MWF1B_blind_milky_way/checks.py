from field import *
import time
def pr(*a): print(*a, flush=True)
def prob(N2, tag):
    pr(tag)
if __name__ == "__main__":
    gs = {"base": Grid(), "half": Grid(320, 300)}
    a0 = A0["canonical"]; q = np.array([3., 5., 8.122, 20., 50.])
    for k, g in gs.items():
        t = time.time(); M, b = 6e10, 2.0
        ph = g.solve(g.mass(lambda R, z: 3 * M / (4 * math.pi * b ** 3) * (1 + (R * R + z * z) / b ** 2) ** -2.5), a0)
        v2, _ = g.read(ph, RVq=q); ex = g_law(G * M * q / (q * q + b * b) ** 1.5, a0, EPS) * q
        pr(k, "Plummer V/exact-1", np.round(np.sqrt(v2 / ex) - 1, 5), g.ok, len(g.hist), round(time.time() - t, 1), "s")
        # Kuzmin razor-thin disc: Newton pull above it is that of a point below, so the plain law is exact for any mu
        M, b = 7e10, 2.5; F = lambda R: M * (1 - b / np.sqrt(R * R + b * b))
        mc = np.zeros((g.n, g.m)); mc[:, 0] = np.diff(F(g.Rf)) / 2
        ph = g.solve(mc, a0); v2, kz = g.read(ph, RVq=q)
        r2 = q * q + b * b; ex = g_law(G * M / r2, a0, EPS) * q / np.sqrt(r2) * q
        r2 = RK ** 2 + (ZK + b) ** 2; ek = g_law(G * M / r2, a0, EPS) * (ZK + b) / np.sqrt(r2)
        pr(k, "Kuzmin V/exact-1", np.round(np.sqrt(v2 / ex) - 1, 5), "pull max", np.abs(kz / ek - 1).max().round(5), g.ok, len(g.hist))
    for p in [(2.6, 33.1, 1.3e10, 1.0), (2.0, 36, .8e10, 1.1)]:
        out = {}
        for k, g in gs.items():
            t = time.time(); v2, kz = g.read(g.solve(g.mass(rho_model(*p)), a0)); out[k] = np.sqrt(v2), kz / KU
            pr(k, p, "V", out[k][0].round(2), "pull at R0", np.interp(R0, RK[np.argsort(RK)], out[k][1][np.argsort(RK)]).round(2), g.ok, len(g.hist), round(time.time() - t, 1), "s")
        pr("  halving: speeds", np.abs(out["base"][0] / out["half"][0] - 1).max().round(5), "pulls", np.abs(out["base"][1] / out["half"][1] - 1).max().round(5))
    g = Grid(top=1000.0); v2, kz = g.read(g.solve(g.mass(rho_model(2.6, 33.1, 1.3e10, 1.0)), a0)); pr("edge at 1000 kpc: V", np.sqrt(v2).round(2))
    g = gs["base"]; mc = g.mass(lambda R, z: P.rho_stars_mcm(R, z) + P.rho_gas(R, z))
    for f in A0: v2, kz = g.read(g.solve(mc, A0[f]), RKq=np.array([R0])); pr("McMillan's ordinary matter", f, "V", np.sqrt(v2).round(2), "pull at Sun", (kz / KU).round(2), "mass", f"{2*mc.sum():.3e}")
