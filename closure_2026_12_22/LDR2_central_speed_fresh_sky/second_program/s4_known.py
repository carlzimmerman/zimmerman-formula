"""Step 4a: the law and Jeans step against closed forms and direct integration. No data."""
import numpy as np, core as c
for f, a0 in c.A0.items():
    Mb = np.array([1e13]); V2 = np.sqrt(c.G*Mb*c.MS*a0)/1e6
    R = np.array([3000.]);
    # deep in the weak field: sigma^2 = V^2/gamma ; strong field: point mass GM/r, direct
    s = c.s2_law(np.array([1e7]), np.array([200.]), 2.2, a0)[0]; print(f, 'weak field: table %.4f closed %.4f (km/s)' % (np.sqrt(s), np.sqrt(np.sqrt(c.G*1e7*c.MS*a0)/1e6/2.2)))
    rng = np.random.default_rng(0)
    for M, R1, gm in ((4e11, 60., 2.2), (4e11, 200., 2.0), (1.5e12, 45., 2.6)):
        # direct: many tracers at R, 3-D place from the density, dispersion there
        u = np.linspace(0, 14, 40001); r = R1*np.cosh(u); w = np.cosh(u)**(1 - gm); k = np.linspace(0, len(u) - 1, 1500).astype(int); s2 = np.interp(u, u[k], c.sr2_point(np.full(len(k), M), r[k], gm, a0))
        d = np.sqrt((w*s2).sum()/w.sum()); print('   M %.1e R %.0f gamma %.1f: table %.3f direct %.3f km/s; Newton alone would be %.1f' % (M, R1, gm, np.sqrt(c.s2_law(np.array([M]), np.array([R1]), gm, a0)[0]), d, np.sqrt(c.G*M*c.MS/R1/c.KPC)/1e3/np.sqrt(3)))
    for b in (.25, -.25): print('   beta %+.2f / isotropic at 4e11, 150 kpc, gamma 2.2: %.3f' % (b, np.sqrt(c.s2_law(np.array([4e11]), np.array([150.]), 2.2, a0, b)[0]/c.s2_law(np.array([4e11]), np.array([150.]), 2.2, a0)[0])))
