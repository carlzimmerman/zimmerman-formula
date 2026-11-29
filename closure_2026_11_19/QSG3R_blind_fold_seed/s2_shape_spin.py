#!/usr/bin/env python3
"""QSG3R stage 2: derivation 2 (reading I, caps off). KA2 (TTT spin from my own 128^3 Gaussian-field Monte Carlo),
KA4 (BBKS peak shape: analytic conditional sampler vs grid peaks), then the fraction of the focused core charge inside
capture radii for I-a (S0's Plummer core, anharmonic spread), I-b (BBKS ellipsoid, three frequencies), I-c (TTT spin),
I0 (homogeneous sphere, zero spin: point focus, reported). K4 in I.

    python3 s2_shape_spin.py            -> s2_shape_spin.out / .json
    python3 s2_shape_spin.py --mutate   -> s2_shape_spin_MUTATE.out / .json  (MUT-I: sphere, no spin, homogeneous core)
kappa = 1/2 FITTED; not theory closed. Adopts nothing. NOT ADOPTED candidate. BLIND twin.
"""
import math, sys, time
import numpy as np
from scipy import ndimage
from scipy.integrate import quad
from scipy.optimize import brentq
import qsg3r_lib as L

MUT = '--mutate' in sys.argv
T0 = time.time()
out = [f'QSG3R stage 2 (shape and spin, reading I){" MUTATE MUT-I" if MUT else ""}. {L.HEAD}', '']
data = {'mutate': MUT, 'ka': {}, 'I': {}}


def transfer(k, cos):
    """BBKS transfer with Sugiyama's shape parameter (FROM MEMORY formula; shape only). k in 1/Mpc."""
    Gam = cos.Om * cos.h * math.exp(-cos.Ob * (1 + math.sqrt(2 * cos.h) / cos.Om))
    q = k / (Gam * cos.h)
    q = np.maximum(q, 1e-12)
    return np.log(1 + 2.34 * q) / (2.34 * q) * (1 + 3.89 * q + (16.1 * q) ** 2 + (5.46 * q) ** 3 + (6.71 * q) ** 4) ** -0.25


def grf_peaks(cos, seed=20261119, N=128, Lbox=32.0, Rf=1.0, nu_min=2.5):
    rng = np.random.default_rng(seed)
    dx = Lbox / N
    k1 = 2 * np.pi * np.fft.fftfreq(N, d=dx)
    kz = 2 * np.pi * np.fft.rfftfreq(N, d=dx)
    KX, KY, KZ = np.meshgrid(k1, k1, kz, indexing='ij')
    K2 = KX ** 2 + KY ** 2 + KZ ** 2
    K = np.sqrt(K2); K[0, 0, 0] = 1.0
    Pk = K ** cos.ns * transfer(K, cos) ** 2
    Pk[0, 0, 0] = 0.0
    dk = np.fft.rfftn(rng.standard_normal((N, N, N))) * np.sqrt(Pk)
    del Pk
    W = np.exp(-0.5 * K2 * Rf ** 2)
    ds = np.fft.irfftn(dk * W, s=(N, N, N))
    d = np.fft.irfftn(dk, s=(N, N, N))
    s0 = ds.std()
    # peaks of the smoothed field
    fp = ndimage.maximum_filter(ds, size=3, mode='wrap')
    pk = np.argwhere((ds == fp) & (ds >= nu_min * s0))
    # displacement-potential gradient: psi_k = -delta_k / k^2
    K2s = K2.copy(); K2s[0, 0, 0] = 1.0
    psik = -dk / K2s; psik[0, 0, 0] = 0
    gpsi = [np.fft.irfftn(1j * kk * psik, s=(N, N, N)) for kk in (KX, KY, KZ)]
    del psik
    # Hessian of the smoothed field (spectral)
    dsk = dk * W
    comps = {}
    for (i, ki), (j, kj) in [((0, KX), (0, KX)), ((1, KY), (1, KY)), ((2, KZ), (2, KZ)), ((0, KX), (1, KY)),
                             ((0, KX), (2, KZ)), ((1, KY), (2, KZ))]:
        comps[(i, j)] = np.fft.irfftn(-ki * kj * dsk, s=(N, N, N))
    del dsk, W, KX, KY, KZ, K2, K, K2s
    rho = 3 / (8 * math.pi)      # H0 = 1, G = 1
    hw = int(round(6 * Rf / dx))                              # A1: cube half-width 6 R_f
    res = []
    for (ix, iy, iz) in pk:
        idx = [(np.arange(c - hw, c + hw + 1) % N) for c in (ix, iy, iz)]
        sub = ds[np.ix_(*idx)]
        m = sub >= 0.8 * ds[ix, iy, iz]                       # A1: 0.8 of the peak height
        lab, _ = ndimage.label(m)
        m = lab == lab[hw, hw, hw]
        if m[0].any() or m[-1].any() or m[:, 0].any() or m[:, -1].any() or m[:, :, 0].any() or m[:, :, -1].any():
            continue                                          # patch not contained: skip
        q = np.argwhere(m).astype(float) * dx
        qc = q - q.mean(0)
        sel = tuple(np.array([idx[a][np.argwhere(m)[:, a]] for a in range(3)]))
        g = np.stack([gp[sel] for gp in gpsi], 1)
        dbar = d[sel].mean()
        if dbar <= 0:
            continue
        dV = dx ** 3; V = len(q) * dV
        Jv = -rho * dV * np.cross(qc, g).sum(0)               # times a^2 Ddot
        a_ta = 1.0624 / dbar
        J = np.linalg.norm(Jv) * a_ta ** 1.5
        M = rho * V; RL = (3 * V / (4 * math.pi)) ** (1 / 3); Rta = a_ta * RL / 1.7707
        E = 0.6 * M * M / Rta
        lam = J * math.sqrt(E) / M ** 2.5
        H = np.array([[comps[(min(i, j), max(i, j))][ix, iy, iz] for j in range(3)] for i in range(3)])
        ev = np.sort(np.linalg.eigvalsh(-H))[::-1]
        x = ev.sum()
        res.append({'nu': ds[ix, iy, iz] / s0, 'lam': lam, 'npatch': len(q),
                    'e': (ev[0] - ev[2]) / (2 * x), 'p': (ev[0] - 2 * ev[1] + ev[2]) / (2 * x)})
    return res


def moments(cos, Rf=1.0):
    f = lambda k, j: k ** (2 * j + 2) * k ** cos.ns * transfer(k, cos) ** 2 * math.exp(-k * k * Rf * Rf)
    s = [quad(lambda lk: f(math.exp(lk), j) * math.exp(lk), math.log(1e-5), math.log(50), limit=400)[0] for j in (0, 1, 2)]
    return s


def bbks_sample(gam, nus, rng, n=200000):
    """-H/sigma2 = (x/3) I + traceless Gaussian; x | nu ~ N(gam nu, 1 - gam^2); peak weight det, positive definite."""
    nu = rng.choice(nus, n) if np.ndim(nus) else np.full(n, float(nus))
    x = gam * nu + math.sqrt(1 - gam * gam) * rng.standard_normal(n)
    Z = rng.standard_normal((n, 3, 3))
    S = (Z + np.transpose(Z, (0, 2, 1))) / 2
    # isotropic symmetric Gaussian with <G_ij G_kl> = (1/15)(d_ik d_jl + d_il d_jk + d_ij d_kl): offdiag var 1/15,
    # diag var 3/15, diag-diag cov 1/15. Build as traceless part of a matrix with offdiag var 1/15 and diag var 2/15.
    Gm = S * math.sqrt(2 / 15)                       # offdiag var (2/15)/2 = 1/15, diag var 2/15
    tr = np.trace(Gm, axis1=1, axis2=2)
    Gt = Gm - tr[:, None, None] / 3 * np.eye(3)      # traceless part (diag var 2/15 * 2/3 = 4/45, as required)
    A = Gt + (x / 3)[:, None, None] * np.eye(3)
    ev = np.sort(np.linalg.eigvalsh(A), 1)[:, ::-1]
    ok = (ev[:, 2] > 0)
    w = np.where(ok, ev.prod(1), 0.0)
    xs = ev.sum(1)
    e = (ev[:, 0] - ev[:, 2]) / (2 * xs); p = (ev[:, 0] - 2 * ev[:, 1] + ev[:, 2]) / (2 * xs)
    return ev[ok], w[ok], e[ok], p[ok]


def wq(v, w, q):
    o = np.argsort(v); c = np.cumsum(w[o]); c /= c[-1]
    return v[o][np.searchsorted(c, q)]


for f in L.FOOTS:
    cos = L.Cosmo(f)
    dI = data['I'][f] = {}
    rng = np.random.default_rng(7)
    # ---------------- KA2 and KA4
    pk = []; nreal = 0
    while len(pk) < 150 and nreal < 30:                      # A1: realizations until >= 150 contained patches
        pk += grf_peaks(cos, seed=20261119 + nreal); nreal += 1
    data.setdefault('realizations', {})[f] = nreal
    lam =np.array([r['lam'] for r in pk]); eg = np.array([r['e'] for r in pk]); nus = np.array([r['nu'] for r in pk])
    s = moments(cos); gam = s[1] / math.sqrt(s[0] * s[2])
    ev, w, e_a, p_a = bbks_sample(gam, nus, rng)
    med_lam = float(np.median(lam)); p01_lam = float(np.percentile(lam, 1))
    med_e_grid = float(np.median(eg)); med_e_an = float(wq(e_a, w, 0.5))
    ka2 = 0.02 <= med_lam <= 0.10
    ka4 = abs(med_e_an / med_e_grid - 1) <= 0.30
    data['ka'][f'KA2_{f}'] = {'npeaks': len(pk), 'median_lambda': med_lam, 'p01': p01_lam,
                              'p16_84': [float(np.percentile(lam, 16)), float(np.percentile(lam, 84))], 'pass': ka2}
    data['ka'][f'KA4_{f}'] = {'gamma': gam, 'median_e_grid': med_e_grid, 'median_e_analytic': med_e_an, 'pass': ka4}
    out.append(f'{f}: KA2 TTT spin from {len(pk)} nu >= 2.5 grid peaks: median lambda {med_lam:.3f} '
               f'(16-84 %: {np.percentile(lam, 16):.3f}-{np.percentile(lam, 84):.3f}; 1st pct {p01_lam:.4f}); line [0.02, 0.10] '
               f'-> {"PASS" if ka2 else "FAIL"}')
    out.append(f'{f}: KA4 BBKS shape: gamma {gam:.3f}; median e analytic {med_e_an:.3f} vs grid {med_e_grid:.3f} '
               f'(line 30 %) -> {"PASS" if ka4 else "FAIL"}')
    lam_use = (p01_lam, med_lam) if ka2 else (0.04, 0.04)
    # graded shapes at nu = 3
    ev3, w3, e3, p3 = bbks_sample(gam, 3.0, rng)
    o = np.argsort(e3); c = np.cumsum(w3[o]); c /= c[-1]
    shp = {'p01': ev3[o][np.searchsorted(c, 0.01)], 'median': ev3[o][np.searchsorted(c, 0.5)]}
    dI['shapes_nu3'] = {k: {'lam_i': v.tolist(), 'e': float((v[0] - v[2]) / (2 * v.sum())),
                            'p': float((v[0] - 2 * v[1] + v[2]) / (2 * v.sum()))} for k, v in shp.items()}

    # ---------------- reading I per mass
    for lM in L.LOGMB:
        Mb = 10 ** lM; eps = 1.0; zi = 10.0
        n_i = cos.nd(zi); Mcore = n_i * 4 / 3 * math.pi * eps ** 3
        w0sq = L.G * Mb / eps ** 3; w0 = math.sqrt(w0sq)
        tt, ff, gg, fd = L.linear_modes(cos, w0sq, zi)
        tf = L.first_root(tt, ff)
        i_f = np.searchsorted(tt, tf)
        wp = abs(fd[i_f])                                     # |f'| at the focus = v/r0 for r0 -> 0
        g_f = abs(np.interp(tf, tt, gg))
        row = {'M_core': Mcore, 't_f_Gyr': tf * L.TU, 'omega0': w0, 'fdot_f': wp, 'g_f': g_f}
        # I-a: Plummer anharmonic spread
        r0s = np.logspace(-3, math.log10(0.5), 50) * eps
        sh = np.array([L.shell(cos, Mb, eps, zi, r0) for r0 in r0s])
        t0, v0 = sh[:, 0], sh[:, 1]
        cfit = (t0[:6] - tf) / r0s[:6] ** 2
        cc = float(np.median(cfit))
        dt0 = np.gradient(t0, r0s)

        def M_Ia(R):
            lim = 4 * math.pi * n_i * R / (cc * wp)
            pos = dt0 > 0
            form = np.where(pos, 8 * math.pi * n_i * r0s ** 2 * R / (v0 * np.where(pos, dt0, 1.0)), 0.0)
            valid = pos & ((2 * R / (v0 * np.where(pos, dt0, 1.0))) <= 0.1 * r0s)
            best = max(lim, float(np.max(np.where(valid, form, 0.0))))
            return min(Mcore, best)

        # I-b: BBKS ellipsoid at nu = 3, 1st percentile roundest (graded) and median
        def M_Ib_factory(lams):
            ax = lams ** -0.5; ax = ax / np.prod(ax) ** (1 / 3) * eps
            Ai = L.ellipsoid_A(ax)
            fs = [L.linear_modes(cos, w0sq * 1.5 * A, zi)[1] for A in Ai]
            cross = []
            for i in range(3):
                for tc in L.all_roots(tt, fs[i])[:3]:
                    others = [eps * abs(np.interp(tc, tt, fs[j])) for j in range(3) if j != i]
                    cross.append(others)
            return (lambda R: min(Mcore, Mcore * max(L.frac_inside((0.0, b, c), R) for b, c in cross))), Ai

        # I-c: TTT spin, homogeneous sphere; Omega = 4.56 lambda omega0; singular values at f = 0: (0, |g| Om, |g| Om)
        def M_Ic_factory(Om):
            b = eps * g_f * Om
            return lambda R: min(Mcore, Mcore * L.frac_inside((0.0, b, b), R))

        if MUT:
            readers = {'I-a': lambda R: Mcore, 'I-b': lambda R: Mcore, 'I-c': lambda R: Mcore}
            Ai_info = {}
        else:
            Ib_p01, A01 = M_Ib_factory(shp['p01']); Ib_med, Amed = M_Ib_factory(shp['median'])
            readers = {'I-a': M_Ia, 'I-b': Ib_p01, 'I-c': M_Ic_factory(4.56 * lam_use[0] * w0),
                       'I-b_median': Ib_med, 'I-c_median': M_Ic_factory(4.56 * lam_use[1] * w0)}
            for br in (1e-2, 1e-4, 1e-6):
                readers[f'I-c_shear{br:g}'] = M_Ic_factory(br * w0)
            Ai_info = {'A_p01': A01.tolist(), 'A_median': Amed.tolist()}
        rad = {'1pc': L.PC, '0.01pc': 0.01 * L.PC}
        for M in (1e4,) + L.TARGETS:
            rad[f'Rs({M:.2e})'] = L.Rs(M); rad[f'1e3Rs({M:.2e})'] = 1e3 * L.Rs(M)
        tab = {k: {nm: fn(r) for nm, r in rad.items()} for k, fn in readers.items()}
        graded = ('I-a', 'I-b', 'I-c')
        capI = lambda R: max(readers[k](R) for k in graded)
        k4 = {}
        for C in (1e3, 1.0):
            if Mcore < 1e4:
                k4[str(C)] = {'bites': True, 'max_ratio': 0.0}
                continue
            Ms = np.logspace(4, math.log10(Mcore), 120)
            rat = np.array([capI(C * L.Rs(M)) / M for M in Ms])
            k4[str(C)] = {'bites': bool(rat.max() < 1), 'max_ratio': float(rat.max()), 'M_at_max': float(Ms[rat.argmax()])}
        # what it would take (1e4 inside 1e3 Rs(1e4)): spin and anharmonicity thresholds
        R4 = 1e3 * L.Rs(1e4); need = 1e4 / Mcore
        thr = {}
        if need < 1 and not MUT:
            lo = brentq(lambda lo: L.frac_inside((0, eps * g_f * 10 ** lo * w0, eps * g_f * 10 ** lo * w0), R4) - need,
                        -40, 2)
            thr['Omega_over_omega0_needed'] = 10 ** lo
            thr['anharmonic_c_factor_needed'] = (4 * math.pi * n_i * R4 / (cc * wp)) / 1e4
            # axes (1 - d, 1, 1 + d): at the first crossing the other two image axes scale as d, so F ~ d^-2 while
            # R < those axes; computed at d_ref = 1e-3 and scaled (checked against d = 3e-3).
            Fd = {}
            for dlt in (1e-3, 3e-3):
                ax = np.array([1 - dlt, 1.0, 1 + dlt]); ax = ax / np.prod(ax) ** (1 / 3) * eps
                Ai = L.ellipsoid_A(ax)
                mods = [L.linear_modes(cos, w0sq * 1.5 * A, zi, n_out=200001) for A in Ai]
                t2 = mods[0][0]
                tc = L.first_root(t2, mods[0][1])
                others = [eps * abs(np.interp(tc, t2, mods[j][1])) for j in (1, 2)]
                Fd[dlt] = (L.frac_inside((0.0, others[0], others[1]), R4), others)
            thr['axis_ratio_deviation_needed'] = 1e-3 * math.sqrt(Fd[1e-3][0] / need)
            thr['scaling_check_F(3e-3)/F(1e-3)*9'] = Fd[3e-3][0] / Fd[1e-3][0] * 9
        row.update({'c_anharm': cc, 'Ai': Ai_info, 'table': tab, 'K4': k4, 'thresholds': thr})
        dI[str(lM)] = row

    # ---------------- report
    out.append(f'{f}: graded BBKS shapes at nu 3: 1st pct roundest e {dI["shapes_nu3"]["p01"]["e"]:.3f}, '
               f'median e {dI["shapes_nu3"]["median"]["e"]:.3f}; lambda used {lam_use[0]:.4f} (1st pct) / {lam_use[1]:.3f}')
    for lM in L.LOGMB:
        r = dI[str(lM)]
        out.append(f'  log M_b {lM}: M_core {r["M_core"]:.3e}, t_f {r["t_f_Gyr"]:.4f} Gyr; anharmonic c {r["c_anharm"]:.3e}; '
                   f'K4 (C 1e3 / 1) max M_cap/M {r["K4"]["1000.0"]["max_ratio"]:.1e} / {r["K4"]["1.0"]["max_ratio"]:.1e} '
                   f'-> bites {r["K4"]["1000.0"]["bites"]}')
        if lM == 10.45:
            cols = ['1pc', '0.01pc', 'Rs(1.00e+04)', '1e3Rs(1.00e+04)', f'1e3Rs({10**6.9:.2e})', f'1e3Rs({10**7.7:.2e})']
            out.append('    M inside 1 pc | 0.01 pc | Rs(1e4) | 1e3 Rs(1e4) | 1e3 Rs(10^6.9) | 1e3 Rs(10^7.7):')
            for k, v in r['table'].items():
                out.append(f'    {k:14s} ' + ' | '.join(f'{v[c]:.2e}' for c in cols))
            if r['thresholds']:
                t = r['thresholds']
                out.append(f'    to put 1e4 Msun inside 1e3 Rs(1e4) one would need: Omega/omega0 <= {t["Omega_over_omega0_needed"]:.1e}; '
                           f'axis-ratio deviation <= {t["axis_ratio_deviation_needed"]:.1e}; anharmonic spread smaller by '
                           f'{1 / t["anharmonic_c_factor_needed"]:.1e}')
    dI['K4_bites'] = bool(dI['10.45']['K4']['1000.0']['bites'])
    out.append(f'  K4 in I (graded at log M_b 10.45) bites: {dI["K4_bites"]}; all masses bite: '
               f'{all(dI[str(l)]["K4"]["1000.0"]["bites"] for l in L.LOGMB)}')
    out.append('')

ka_ok = all(v['pass'] for v in data['ka'].values())
data['ka_all_pass'] = ka_ok
data['seconds'] = time.time() - T0
out += [f'known answers all pass: {ka_ok}', f'wall time {data["seconds"]:.1f} s', '', L.HEAD]
L.write('s2_shape_spin' + ('_MUTATE' if MUT else ''), out, data)
print('\n'.join(out))
