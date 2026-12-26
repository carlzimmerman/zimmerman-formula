"""After the numbers of growth.py, collapse.py and second.py; no vote. python3 posthoc.py; under a minute."""
import math, pathlib, numpy as np
from concurrent.futures import ProcessPoolExecutor
from scipy.integrate import solve_ivp
import growth as g, collapse as c
C4 = g.C4
src = (g.ROOT / 'closure_2026_12_21/SHO_shutoff_swing/SHO30_healthy_model_a/sho30.py').read_text(); i = src.index('def run(kH'); ns = dict(math=math, np=np, solve_ivp=solve_ivp); exec(src[i:src.index('\nif not MUT', i)], ns); OM, C_ = .315, 299792.458
def sho(l, law, k=.05, foot='canonical'):
    kH = k * C_ / 67.4; base = .4 * kH**2 / OM; Dg = lambda a: np.interp(a, g.AG, g.DG) if a > 1e-4 else a * g.DG[0] / g.AG[0]
    def af(a, d):
        y = max(g.GWEB * Dg(a) / a**2 * (max(abs(d) / (base * a * 1.0) / (Dg(a) / a / (g.DG[0] / g.AG[0])), 1.) if a > 1e-3 else 1.) / C4.A0[foot], 1e-6); w = max(float(2 * g.W_T(y) + g.W_L(y)) / 3, 2e-3) if law else 2e-5; return 2 * w / (1 + w)
    s = ns['run'](kH, l, af, Om=OM, dens=True); return abs(float(s.sol(math.log(1 / 3))[4]))
if __name__ == '__main__':
    print('1. Growth at the settings used, over the standard one, at z = 2 / today; gas at z = 2.2 / 3 / 4.2 (line 1.02, 1.05)')
    for K, l in ((.2, .0045), (.15, .006), (.15, .0085)):
        for f in C4.FOOTS: a0 = C4.A0[f]; print(f'   K1 {K:g}, lam0 {l:g}, {f:9s}: k 0.05 ' + ' / '.join(f'{x:.4f}' for x in g.grow(.05, l, K, 'root', a0)) + ', k 0.2 ' + ' / '.join(f'{x:.4f}' for x in g.grow(.2, l, K, 'root', a0)) + ', gas ' + ' / '.join(f'{x:.4f}' for x in g.grow(3., l, K, 'root', a0, (2.2, 3., 4.2))) + '; motion asks lam0 of ' + ' / '.join(f'{g.smallest(K, v, a0, "root", g.places(a0)):.1e}' for v in (370e3, 620e3)) + ' at 370 / 620 km/s')
    # 2. SHO30's own growth function, lines copied by name from its file, to see where the 19 per cent at lam 0.04 comes from
    b = sho(1e-9, False); own = {l: sho(l, False) / b for l in (4e-3, .04)}; print('\n2. SHO30\'s function, growth at z = 2, k 0.05, canonical: ' + '; '.join(f'lam {l:g}: law on {sho(l, True) / b:.2f}, law off (lam\'s own share: it weakens the expansion) {own[l]:.2f}; this folder\'s {g.grow(.05, l, 1, "none", C4.A0["canonical"])[0]:.2f}, times that share {g.grow(.05, l, 1, "none", C4.A0["canonical"])[0] * own[l]:.2f}' for l in own))
    for K, l in ((.2, .0045), (.15, .0085)): r = math.sqrt(1 + (3 / K)**2); print(f'   with the cap (K1 {K:g}, lam0 {l:g}) the web sees lam = {l / r**3:.1e}, and the term\'s energy is {abs(2 * l * K * K * (1 / r - 1)) / 6:.0e} of today\'s: no such share')
    U100 = {}; print('\n3. Other settings and masses, and how fast such a galaxy spins')
    J = [(1e11, f, .0085, .15, 'root', 2., 120, 150, .004) for f in c.A0] + [(1e10, f, .0085, .15, 'root', 2., 120, 150, .004) for f in c.A0] + [(M, 'canonical', .0045, .2, 'root', z, 120, 150, .004) for M, z in ((1e8, 3.), (1e9, 2.5), (1e12, 1.5), (1e13, .8))]
    with ProcessPoolExecutor(8) as ex:
        for o in ex.map(c.run, J):
            c.show(o)
            if o[0][0] == 1e11: U100[o[0][1]] = o[1][.2][7]
    M, R = 1e11, 100.; v = lambda u, a0: math.sqrt((u + c.XL(u)) * a0 * R) * c.KMS
    for f, a0 in c.A0.items():
        ub = c.G * M / R**2 / a0; u6 = 6.41 * ub; ur = U100[f]; print(f'{f}: 1e11 Msun of ordinary matter, speed at 100 kpc: the law on ordinary matter alone {v(ub, a0):.0f} km/s; here, law and cold share together: {v(u6, a0):.0f} with 6.41 times the ordinary matter inside, {v(ur, a0):.0f} with the mass found in the run ({ur / ub:.1f} times)')

