#!/usr/bin/env python3
"""QSG3R KA3: direct 1-D Lagrangian collapse of n = 1 dust (p = 2 pi G n^2 / mu^2), self-gravity on, harmonic external
force -omega^2 r, cold uniform start at rest. Checks the graded bound of stage 1 (dust part):
    M(<r) <= sqrt((2/3) mu^2 r^3 U_max / G),  U_max = 2 M eps + 1.5 G M^2 mu,  eps = omega^2 R0^2 / 2,
never violated, and >= 0.05 of it at the bounce radius. Dimensionless units G = omega = R0 = 1.

    python3 s1b_dust_ka3.py -> s1b_dust_ka3.out / .json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. BLIND twin.
"""
import math, time
import numpy as np
import qsg3r_lib as L

T0 = time.time()
G, W, R0 = 1.0, 1.0, 1.0
runs = []
for (M, mu, N) in ((1e-3, 3.0, 400), (1e-3, 3.0, 800), (1e-2, 1.0, 400)):
    kap = 2 * math.pi * G / mu ** 2
    dm = M / N
    r = R0 * (np.arange(N + 1) / N) ** (1 / 3)          # faces, r[0] = 0 fixed
    v = np.zeros(N + 1)
    Menc = dm * np.arange(N + 1)
    dmf = np.full(N + 1, dm); dmf[N] = dm / 2
    rt = np.array([0.02, 0.04, 0.06, 0.08, 0.1, 0.15, 0.2, 0.3])
    Mmax = np.zeros_like(rt)
    eps = 0.5 * W ** 2 * R0 ** 2
    Umax = 2 * M * eps + 1.5 * G * M * M * mu
    bound = np.sqrt((2 / 3) * mu ** 2 * rt ** 3 * Umax / G)
    E0 = None; t = 0.0; nstep = 0; rmin_inner = 1.0; t_end = 2.6
    crossed = False

    def acc(r, v):
        vol = (4 * math.pi / 3) * (r[1:] ** 3 - r[:-1] ** 3)
        n = dm / vol
        dv = v[1:] - v[:-1]
        q = np.where(dv < 0, 2.0 * n * dv * dv, 0.0)       # von Neumann-Richtmyer
        P = kap * n * n + q
        Pf = np.concatenate([P, [0.0]])                    # P on zones 1..N, vacuum outside
        a = np.zeros(N + 1)
        rr = r[1:]
        a[1:] = -4 * math.pi * rr * rr * (Pf[1:] - Pf[:-1]) / dmf[1:] - G * Menc[1:] / rr ** 2 - W ** 2 * rr
        cs = np.sqrt(2 * kap * n + 2.0 * 2.0 * np.abs(np.minimum(dv, 0)) ** 2 / 1.0)
        dt = 0.2 * np.min((r[1:] - r[:-1]) / (cs + np.abs(dv) + 1e-30))
        return a, dt, n

    def energy(r, v):
        vol = (4 * math.pi / 3) * (r[1:] ** 3 - r[:-1] ** 3)
        n = dm / vol
        Ek = 0.5 * np.sum(dmf[1:] * v[1:] ** 2)
        U = np.sum(kap * n * dm)                           # e_int per mass = kappa n
        rm = 0.5 * (r[1:] + r[:-1])
        Wg = -np.sum(G * (Menc[:-1] + 0.5 * dm) * dm / rm)
        Ph = np.sum(0.5 * W ** 2 * rm ** 2 * dm)
        return Ek + U + Wg + Ph

    a, dt, n = acc(r, v)
    E0 = energy(r, v)
    while t < t_end:
        dt = min(dt, 1e-3)
        v[1:] += 0.5 * dt * a[1:]
        r[1:] += dt * v[1:]
        if np.any(np.diff(r) <= 0):
            crossed = True
            break
        a, dt_new, n = acc(r, v)
        v[1:] += 0.5 * dt * a[1:]
        t += dt; dt = dt_new; nstep += 1
        if nstep % 5 == 0:
            Mmax = np.maximum(Mmax, np.interp(rt, r, Menc))
            rmin_inner = min(rmin_inner, r[N // 2])
    E1 = energy(r, v)
    r_half_min = rmin_inner
    r_b_est = (5 * G * M / (mu ** 2 * W ** 2 * R0 ** 2)) ** (1 / 3)
    ratio = Mmax / bound
    i_b = int(np.argmin(np.abs(rt - r_b_est)))
    runs.append({'M': M, 'mu': mu, 'N': N, 'steps': nstep, 'crossed': crossed, 'dE_over_E0_drop': (E0 - E1) / abs(E0),
                 'r_half_mass_min': r_half_min, 'r_bounce_homologous': r_b_est, 'r_test': rt.tolist(),
                 'Mmax': Mmax.tolist(), 'bound': bound.tolist(), 'ratio': ratio.tolist(),
                 'ratio_at_bounce': float(ratio[i_b]), 'max_ratio': float(ratio.max())})

out = [f'QSG3R KA3: n = 1 dust collapse in a harmonic core vs the graded bound. {L.HEAD}', '']
ok = True
for rr in runs:
    p = (not rr['crossed']) and rr['max_ratio'] <= 1.0 and rr['ratio_at_bounce'] >= 0.05
    ok &= p
    out.append(f'M {rr["M"]:g}, mu {rr["mu"]:g}, N {rr["N"]}: {rr["steps"]} steps, shell crossing {rr["crossed"]}, '
               f'energy lost to viscosity {rr["dE_over_E0_drop"]:.2e} of |E0|; half-mass radius min {rr["r_half_mass_min"]:.4f} '
               f'(homologous bounce estimate {rr["r_bounce_homologous"]:.4f})')
    out.append('   r: ' + ' '.join(f'{x:7.3f}' for x in rr['r_test']))
    out.append('   max_t M(<r) / bound: ' + ' '.join(f'{x:7.3f}' for x in rr['ratio']))
    out.append(f'   max ratio {rr["max_ratio"]:.3f} (line <= 1); at the bounce radius {rr["ratio_at_bounce"]:.3f} (line >= 0.05) '
               f'-> {"PASS" if p else "FAIL"}')
out += ['', f'KA3 {"PASS" if ok else "FAIL"}', f'wall time {time.time() - T0:.1f} s', '', L.HEAD]
L.write('s1b_dust_ka3', out, {'runs': runs, 'pass': ok, 'seconds': time.time() - T0})
print('\n'.join(out))
