#!/usr/bin/env python3
"""QSG3R stage 3: if a hole forms anyway. KA5 (Eddington growth), seeds vs halo-equivalent mass and epoch, required
seeds for the three QSO1 masses, Press-Schechter abundance stand-in, and K1-K3 for a reading in which the whole core
charge becomes a hole at S0's fold (I0, and the MUTATE readings). Both footings.

    python3 s3_growth_kills.py -> s3_growth_kills.out / .json
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. BLIND twin.
"""
import json, math, time
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq
import qsg3r_lib as L

T0 = time.time()
# SI constants (CODATA 2018)
SIG_T, C_SI, G_SI, M_P = 6.6524587321e-29, 2.99792458e8, 6.67430e-11, 1.67262192369e-27
GYR = 3.15576e16
t_edd = SIG_T * C_SI / (4 * math.pi * G_SI * M_P) / GYR          # Gyr
EPS_R = 0.1
K1_M33, K1_N205_V, K1_N205_N = 1500.0, 3.8e4, 6.8e3 + 95.6e3   # PROVISIONAL (criteria section 4)
K3_LINE = 6.5e5                                                # x (h/0.7)^2, Marconi+04 +1 sigma, PROVISIONAL
K2_LO, K2_HI = 1e-5, 1e-3
s1 = json.load(open(L.HERE / 's1_fold_bound.json'))


def grow(M0, dt_gyr, duty):
    return M0 * math.exp(duty * (1 - EPS_R) / EPS_R * dt_gyr / t_edd)


# KA5: integrator vs closed form
sol = solve_ivp(lambda t, y: [1.0 * (1 - EPS_R) / EPS_R * y[0] / t_edd], (0, 0.3), [1.0], rtol=1e-12, atol=1e-14)
ka5 = abs(sol.y[0][-1] / grow(1.0, 0.3, 1.0) - 1)
out = [f'QSG3R stage 3 (growth, seeds, kill tests). {L.HEAD}', '',
       f'KA5: t_Edd = sigma_T c/(4 pi G m_p) = {t_edd:.4f} Gyr; e-fold time at eps_r 0.1, duty 1: '
       f'{t_edd * EPS_R / (1 - EPS_R) * 1e3:.2f} Myr; integrator vs closed form rel {ka5:.1e} (line 1e-6) -> '
       f'{"PASS" if ka5 <= 1e-6 else "FAIL"}']
data = {'ka': {'KA5': {'t_edd_Gyr': t_edd, 'rel': ka5, 'pass': ka5 <= 1e-6}}}


class PS:
    def __init__(self, cos):
        self.cos = cos
        h = cos.h
        self.H0c = h / 2997.92458                              # 1/Mpc
        self.rhom = cos.Om * cos.rhoc0 * 1e9                   # Msun / Mpc^3 comoving
        Gam = cos.Om * h * math.exp(-cos.Ob * (1 + math.sqrt(2 * h) / cos.Om))
        self.T = lambda k: (lambda q: math.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2
                            + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -0.25)(max(k / (Gam * h), 1e-12))
        self.As = math.exp(cos.lnA) * 1e-10
        Hz = lambda a: math.sqrt(cos.Om * a ** -3 + cos.OL)
        Dr = lambda a: 2.5 * cos.Om * Hz(a) * quad(lambda x: 1 / (x * Hz(x)) ** 3, 1e-8, a)[0]
        self.D = Dr

    def sigma(self, M, z):
        R = (3 * M / (4 * math.pi * self.rhom)) ** (1 / 3)
        Dz = self.D(1 / (1 + z))
        f = lambda lk: (lambda k: (4 / 25) * (k / self.H0c) ** 4 / self.cos.Om ** 2 * self.T(k) ** 2 * Dz ** 2 * self.As
                        * (k / 0.05) ** (self.cos.ns - 1) * (3 * (math.sin(k * R) - k * R * math.cos(k * R)) / (k * R) ** 3) ** 2
                        )(math.exp(lk))
        return math.sqrt(quad(f, math.log(1e-5), math.log(2e3 / R), limit=800)[0])

    def n_above(self, M, z):
        lM = np.linspace(math.log(M), math.log(M) + 12, 120)
        sig = np.array([self.sigma(math.exp(x), z) for x in lM])
        nu = 1.686 / sig
        dls = np.abs(np.gradient(np.log(sig), lM))
        dndlnM = self.rhom / np.exp(lM) * math.sqrt(2 / math.pi) * nu * dls * np.exp(-nu * nu / 2)
        return float(np.trapz(dndlnM, lM))


def kills(f, cos, ps, M_seed, t_seed_gyr, Mb_turn_z0, label):
    """K1-K3 for a reading where the whole core charge becomes a hole at S0's fold (zero spin, exact sphere)."""
    t7 = cos.t_of_z(7.04) * L.TU
    fb = cos.Ob / cos.Om
    res = {'M_seed': M_seed}
    # K1: M33 analog. S0's seed does not depend on M_b, so an M33-mass host (M_b ~ 1e10, FROM MEMORY) gets M_seed.
    res['K1'] = {'hole_s': M_seed, 'hole_r': M_seed + Mb_turn_z0, 'line': K1_M33,
                 'bites_s': M_seed > K1_M33, 'bites_r': M_seed + Mb_turn_z0 > K1_M33,
                 'NGC205_V_bites_s': M_seed > K1_N205_V, 'NGC205_N_bites_s': M_seed > K1_N205_N}
    # K2: holes >= 10^6.9 at z 7.04: every S0 host (M_b >= 10^9.4, i.e. M_h >= 10^9.4/f_b at z_i 10)
    n_host = ps.n_above(10 ** 9.4 / fb, 10.0)
    k2 = {}
    for duty in (1.0, 0.5):
        M7 = grow(M_seed, t7 - t_seed_gyr, duty)
        n = n_host if M7 >= L.TARGETS[0] else 0.0
        k2[str(duty)] = {'M_z7': M7, 'n': n, 'bites': not (K2_LO <= n <= K2_HI)}
    res['K2'] = {'n_host': n_host, 'rows': k2, 'bites': all(v['bites'] for v in k2.values())}
    # K3: rho_BH(z 0) from the fold channel, seed only (s), and seed + every radial clock shell reaching r = 0 by z 0 (r)
    line = K3_LINE * (cos.h / 0.7) ** 2
    rho_s = n_host * M_seed
    rho_r = ps.n_above(10 ** 10.45 / fb, 0.0) * Mb_turn_z0
    res['K3'] = {'line': line, 'rho_s': rho_s, 'rho_r_lower': rho_r, 'bites_s': rho_s > line, 'bites_r': rho_r > line}
    order = [('K1', res['K1']['bites_s']), ('K2', res['K2']['bites']), ('K3', res['K3']['bites_s'])]
    res['first_kill_s'] = next((k for k, b in order if b), 'none')
    order_r = [('K1', res['K1']['bites_r']), ('K2', res['K2']['bites']), ('K3', res['K3']['bites_r'])]
    res['first_kill_r'] = next((k for k, b in order_r if b), 'none')
    return res


for f in L.FOOTS:
    cos = L.Cosmo(f); ps = PS(cos); d = data[f] = {}
    s8 = ps.sigma(cos.Om * cos.rhoc0 * 1e9 * 4 / 3 * math.pi * (8 / cos.h) ** 3, 0.0)
    d['sigma8_check'] = s8
    t7 = cos.t_of_z(7.04) * L.TU
    fb = cos.Ob / cos.Om
    # S0 seeds (from stage 1) and their growth
    ka1 = {r['logMb']: r['t_hom_Gyr'] for r in s1['ka'][f'KA1_{f}']['rows']}
    s0 = {}
    for key, rows in s1['P'][f].items():
        if not key.startswith('eps'):
            continue
        zi = float(key.split('_zi')[1])
        Mc = rows['10.45']['M_core']
        tf = ka1[10.45] if zi == 10.0 else float('nan')
        ts = cos.t_of_z(zi) * L.TU + (tf if zi == 10.0 else 0.0)
        s0[key] = {'M_core': Mc, 't_seed_Gyr': ts,
                   'M_z7': {str(du): grow(Mc, t7 - ts, du) for du in (1.0, 0.5)}}
    d['S0_seeds'] = s0
    # required seeds and the population model
    req = {}
    for zf in (10.0, 15.0, 20.0):
        dt = t7 - cos.t_of_z(zf) * L.TU
        for du in (1.0, 0.5):
            req[f'z{int(zf)}_duty{du}'] = {f'{M:.2e}': M / grow(1.0, dt, du) for M in L.TARGETS}
    d['required_seed'] = req
    pop = {}
    for x in (0.05, 0.1, 0.2):
        ratio = x ** 3 * (cos.Oc / cos.Om) / (18 * math.pi ** 2)
        for zf in (10.0, 15.0, 20.0):
            for du in (1.0, 0.5):
                Mh = req[f'z{int(zf)}_duty{du}'][f'{L.TARGETS[0]:.2e}'] / ratio
                n = ps.n_above(Mh, zf)
                pop[f'x{x}_z{int(zf)}_duty{du}'] = {'seed_over_Mh': ratio, 'Mh_needed': Mh, 'n_above': n,
                                                    'K2_bites': not (K2_LO <= n <= K2_HI)}
        Mh33 = 1e10 / fb
        pop[f'x{x}_M33'] = {'seed': ratio * Mh33, 'K1_bites': ratio * Mh33 > K1_M33}
    d['population'] = pop
    # clock charge reaching r = 0 by z 0 (exact radial, S0, log M_b 10.45)
    Mb = 10 ** 10.45; ti = cos.t_of_z(10.0); t0 = cos.t_of_z(0.0)
    tfn = lambda r0: L.shell(cos, Mb, 1.0, 10.0, r0, t_end=t0 + 0.01)[0]
    g = lambda r0: (tfn(r0) if not np.isnan(tfn(r0)) else 1e9) - (t0 - ti)
    hi = 10.0
    while g(hi) < 0 and hi < 1e4:
        hi *= 2
    r_z0 = brentq(g, hi / 2, hi, xtol=1e-3)
    M_turn = cos.nd(10.0) * 4 / 3 * math.pi * r_z0 ** 3
    d['radial_turned_z0'] = {'r0_kpc': r_z0, 'M': M_turn, 'over_Mb': M_turn / Mb}
    # I0 (and MUTATE readings): the S0 core charge becomes a hole at the fold
    k = kills(f, cos, ps, s0['eps1.0_zi10']['M_core'], s0['eps1.0_zi10']['t_seed_Gyr'], M_turn, 'I0')
    d['I0'] = k
    # report
    out += ['', f'== {f}: sigma8 check (BBKS transfer from A_s) {s8:.3f}; f_b {fb:.3f}; t(z 7.04) {t7:.4f} Gyr']
    out.append('  S0 seeds (whole core charge, point focus) and their mass at z 7.04 (duty 1 / 0.5): ' + '; '.join(
        f'{k_}: {v["M_core"]:.2e} -> {v["M_z7"]["1.0"]:.2e} / {v["M_z7"]["0.5"]:.2e}' for k_, v in s0.items()))
    out.append('  required seed for 10^6.9 / 10^7.3 / 10^7.7 by z 7.04: ' + '; '.join(
        f'{k_}: ' + ' / '.join(f'{v_:.2e}' for v_ in v.values()) for k_, v in req.items()))
    out.append('  population (seed = x^3 (Om_d/Om_m)/(18 pi^2) M_h): M_h needed for 10^6.9 and n(>M_h) at z_f [cMpc^-3]:')
    for x in (0.05, 0.1, 0.2):
        out.append(f'    x {x}: ' + '; '.join(
            f'z{int(zf)} d{du}: {pop[f"x{x}_z{int(zf)}_duty{du}"]["Mh_needed"]:.1e} / {pop[f"x{x}_z{int(zf)}_duty{du}"]["n_above"]:.1e}'
            for zf in (10.0, 15.0, 20.0) for du in (1.0, 0.5))
            + f'   (M33 analog seed {pop[f"x{x}_M33"]["seed"]:.1e}, K1 bites {pop[f"x{x}_M33"]["K1_bites"]})')
    out.append(f'  exact radial infall (S0, log M_b 10.45): clock charge reaching r = 0 by z 0 = {M_turn:.2e} Msun '
               f'({M_turn / Mb:.2f} M_b; from r0 = {r_z0:.1f} kpc at z 10)')
    out.append(f'  I0 kill tests (hole = S0 core charge {k["M_seed"]:.2e} Msun):')
    out.append(f'    K1 M33 (< {K1_M33:g}): seed only {k["K1"]["hole_s"]:.2e} bites {k["K1"]["bites_s"]}; with radial infall '
               f'{k["K1"]["hole_r"]:.2e} bites {k["K1"]["bites_r"]}; NGC 205 3.8e4 (Valluri) bites {k["K1"]["NGC205_V_bites_s"]}, '
               f'1.0e5 (Nguyen) bites {k["K1"]["NGC205_N_bites_s"]}')
    out.append(f'    K2: hosts n(M_h > 10^9.4/f_b, z 10) = {k["K2"]["n_host"]:.2e}; ' + '; '.join(
        f'duty {du}: M(z 7.04) {v["M_z7"]:.2e}, n {v["n"]:.1e}, bites {v["bites"]}' for du, v in k['K2']['rows'].items()))
    out.append(f'    K3 (line {k["K3"]["line"]:.2e}): seed only {k["K3"]["rho_s"]:.2e} bites {k["K3"]["bites_s"]}; '
               f'radial (lower bound) {k["K3"]["rho_r_lower"]:.2e} bites {k["K3"]["bites_r"]}')
    out.append(f'    first kill (order K1, K2, K3): seed only {k["first_kill_s"]}; with radial infall {k["first_kill_r"]}')

data['seconds'] = time.time() - T0
out += ['', f'wall time {data["seconds"]:.1f} s', '', L.HEAD]
L.write('s3_growth_kills', out, data)
print('\n'.join(out))
