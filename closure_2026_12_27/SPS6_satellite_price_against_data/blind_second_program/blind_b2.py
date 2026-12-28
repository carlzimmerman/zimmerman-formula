"""SPS6 blind: known answers (Kepler) and B2 small orbit runs.
python3 -I blind_b2.py out_b2_input.json OUTPREFIX [--priceoff]"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from blind_common import *

inp, pref = sys.argv[1], sys.argv[2]
PRICEOFF = '--priceoff' in sys.argv
tag = '_priceoff' if PRICEOFF else ''
NST = 2000
out = []
P = out.append
GYR = 1000.0 / TU_MYR       # 1 Gyr in time units


def leapfrog(x, v, acc, dt, nstep):
    a = acc(x)
    for _ in range(nstep):
        v = v + 0.5 * dt * a
        x = x + dt * v
        a = acc(x)
        v = v + 0.5 * dt * a
    return x, v


# ---------------- known answers ----------------
if not PRICEOFF:
    P('Known answers')
    for c, lab in [(0.0, 'Newton'), (1.0, 'law, canonical')]:
        hst = Host(1.5e11, A0['canonical'], c)
        r0 = 100.0
        vc = np.sqrt(r0 * hst.acc_mag(r0))
        apo = hst.apocentre(r0, 1e-7, vc)
        P('  circular orbit apocentre (%s): r0 = %.6f, apocentre = %.8f, rel err %.2e (line 1e-4) %s' % (
            lab, r0, apo, abs(apo / r0 - 1), 'PASS' if abs(apo / r0 - 1) < 1e-4 else 'FAIL'))
    hst = Host(1.5e11, A0['canonical'], 0.0)
    x = np.array([[100.0, 0, 0]]); vc = np.sqrt(G * 1.5e11 / 100.0)
    v = np.array([[0, vc * 0.8, 0.0]])
    acc = lambda X: -G * 1.5e11 * X / np.linalg.norm(X, axis=1)[:, None] ** 3
    E0 = 0.5 * np.sum(v ** 2) - G * 1.5e11 / 100.0
    dt = GYR / 20000
    x1, v1 = leapfrog(x, v, acc, dt, 20000)
    E1 = 0.5 * np.sum(v1 ** 2) - G * 1.5e11 / np.linalg.norm(x1)
    P('  integrator energy over 1 Gyr (Newton, eccentric orbit, 20000 steps): rel err %.2e (line 1e-6) %s' % (
        abs(E1 / E0 - 1), 'PASS' if abs(E1 / E0 - 1) < 1e-6 else 'FAIL'))


# ---------------- B2 ----------------
def halo_model(s, deq):
    rc = 0.5 * s['r12']
    Mh = s['M12'] - 0.5 * s['Ms']
    shape = lambda r: r - rc * np.arctan(r / rc)
    K = Mh / shape(s['r12']) if Mh > 0 else 0.0     # = 4 pi rho0 rc^2
    Mcut = K * shape(deq)

    def M(r):
        return np.where(r < deq, K * shape(np.minimum(r, deq)), Mcut)
    rho0 = K / (4 * np.pi * rc ** 2)
    return M, rho0, Mh


def sample_stars(s, M, rng):
    a = s['Rp']
    u = rng.uniform(0, 1, NST) * (1000 / (1000 + 1)) ** 1.5   # truncate Plummer at r = 10 a... see below
    # Plummer: m(<r)/m = r^3/(r^2+a^2)^1.5 ; truncated at 10 a
    mmax = 10 ** 3 / (10 ** 2 + 1) ** 1.5
    u = rng.uniform(0, mmax, NST)
    r = a / np.sqrt(u ** (-2.0 / 3.0) - 1)
    d = rng.standard_normal((NST, 3)); d /= np.linalg.norm(d, axis=1)[:, None]
    X = r[:, None] * d
    # Jeans, isotropic
    rr = np.exp(np.linspace(np.log(a * 1e-3), np.log(a * 300), 6000))
    nu = (1 + (rr / a) ** 2) ** -2.5
    integ = nu * G * M(rr) / rr ** 2
    cum = np.concatenate([[0], np.cumsum(0.5 * (integ[1:] + integ[:-1]) * np.diff(rr))])
    tail = cum[-1] - cum
    sig2 = tail / nu
    sr = np.sqrt(np.interp(r, rr, sig2))
    V = sr[:, None] * rng.standard_normal((NST, 3))
    return X, V


def measures(X, V, hc):
    cen = np.median(X, axis=0)
    rh = np.median(np.linalg.norm(X - cen, axis=1))
    sig = np.sqrt(np.mean(np.var(V - np.median(V, axis=0), axis=0)))
    off = np.linalg.norm(cen - hc)
    return cen, rh, sig, off


def run(s, deq, fo, mode, f_spec, T, rng_seed):
    """mode 'alone' or 'host'. f_spec: number, or 'a3:<eps>'. Returns dict of measures at T (and start)."""
    rng = np.random.default_rng(rng_seed)
    M, rho0, Mh = halo_model(s, deq)
    Tcore = 2 * np.pi / np.sqrt(4 * np.pi * G * rho0 / 3)
    nstep = int(np.ceil(T / (Tcore / 200)))
    nstep = max(nstep, 2000)
    dt = T / nstep
    Xs, Vs = sample_stars(s, M, rng)
    a0 = A0[fo]
    Mb = MB['mw']['nom']
    c_halo = 1.0 if PRICEOFF else s['sstar'] * 1.0

    def halo_acc(dX):
        r = np.linalg.norm(dX, axis=1)
        r = np.maximum(r, 1e-8)
        return -G * M(r)[:, None] * dX / r[:, None] ** 3

    def host_acc(X, cmode):
        r = np.linalg.norm(X, axis=1)
        y = G * Mb / r ** 2
        hh = hfun(y, a0)
        if isinstance(cmode, str):
            gam = 1 + 1 / float(cmode.split(':')[1])
            x = law(y, a0) / a0
            f = 1 - 1 / (3 - 2 * gam / ((1 + x) ** 2 + gam - 1))
        else:
            f = cmode
        return -((y + f * hh) / r)[:, None] * X

    hc0 = np.zeros(3); hv0 = np.zeros(3)
    if mode == 'host':
        # halo centre: today's place, integrated back T on the price orbit (c = s_* f, f = 1; price off: 1)
        hx = np.array([s['pos']]); hv = np.array([s['vel']])
        hstep = int(np.ceil(T / (GYR / 20000)))
        hx, hv = leapfrog(hx, hv, lambda X: host_acc(X, c_halo), -T / hstep, hstep)
        hc0, hv0 = hx[0], hv[0]
    X = Xs + hc0; V = Vs + hv0
    _, rh0, sig0, _ = measures(Xs, Vs, np.zeros(3))
    hc = hc0.copy(); hv = hv0.copy()
    star_f = 1.0 if PRICEOFF else f_spec

    def acc_all(Xall):
        hcx = Xall[-1:]
        Xst = Xall[:-1]
        a_st = halo_acc(Xst - hcx)
        if mode == 'host':
            a_st = a_st + host_acc(Xst, star_f)
            a_h = host_acc(hcx, c_halo)
        else:
            a_h = np.zeros((1, 3))
        return np.vstack([a_st, a_h])

    Xall = np.vstack([X, hc[None]]); Vall = np.vstack([V, hv[None]])
    Xall, Vall = leapfrog(Xall, Vall, acc_all, dt, nstep)
    hcT = Xall[-1]
    Xst, Vst = Xall[:-1], Vall[:-1]
    cen, rh, sig, off = measures(Xst, Vst, hcT)
    within = np.mean(np.linalg.norm(Xst - hcT, axis=1) < 3 * s['r12'])
    endpos_err = np.linalg.norm(hcT - np.array(s['pos'])) if mode == 'host' else 0.0
    return dict(rh0=rh0, sig0=sig0, rh=rh, sig=sig, off=off, within=within, nstep=nstep,
                Mh=Mh, endpos_err=endpos_err)


B2 = json.load(open(inp))
t0 = time.time()
P('')
P('B2 runs%s. Columns: T, run, half-light (3D median radius about median centre, pc), ratio to alone at T, '
  'offset of star centre from halo centre (pc and in r_1/2), share within 3 r_1/2, broken flag' % (
      ' PRICE OFF (stars and halo feel the same host law)' if PRICEOFF else ''))
summary = {}
for key_vf in B2:
    ver, fo = key_vf.split('|')
    sats = B2[key_vf]
    if not sats:
        P('== %s %s: no B2 satellites' % (ver, fo)); continue
    if PRICEOFF:
        fset = [('priceoff', 1.0)]
    elif ver == 'a1':
        fset = [('f=2/3 (vote)', 2.0 / 3.0), ('f=1 (row)', 1.0)]
    else:
        eps = float(ver.split('eps')[1])
        fset = [('f=a3 sphere estimate (vote%s)' % ('' if eps in (0.1, 1.0) else '; eps outside page'), 'a3:%g' % eps),
                ('f=2/3 (row)', 2.0 / 3.0)]
    P('== version %s footing %s: %d satellites' % (ver, fo, len(sats)))
    for T_gyr in [1.0, 0.5]:
        T = T_gyr * GYR
        for lab, fs in fset:
            nb = 0; alone_ok = True
            rows = []
            for i, s in enumerate(sats):
                if s['M12'] - 0.5 * s['Ms'] <= 0:
                    rows.append('   %-18s halo mass <= 0: skipped' % s['key']); continue
                seed = 1000 + i
                al = run(s, s['deq'], fo, 'alone', 0.0, T, seed)
                ho = run(s, s['deq'], fo, 'host', fs, T, seed)
                ok_al = abs(al['rh'] / al['rh0'] - 1) < 0.25 and abs(al['sig'] / al['sig0'] - 1) < 0.25
                alone_ok &= ok_al
                ratio = ho['rh'] / al['rh']
                broken = ratio > 2 or ho['within'] < 0.5
                nb += broken
                rows.append('   %-18s alone rh %.1f->%.1f sig %.2f->%.2f [%s] | host rh %.1f ratio %.3f off %.1f pc = %.3f r12 '
                            '(alone off %.1f pc) within %.3f %s | halo-centre return err %.3f kpc' % (
                                s['key'], al['rh0'] * 1e3, al['rh'] * 1e3, al['sig0'], al['sig'], 'ok' if ok_al else 'ALONE FAILS 25%',
                                ho['rh'] * 1e3, ratio, ho['off'] * 1e3, ho['off'] / s['r12'], al['off'] * 1e3,
                                ho['within'], 'BROKEN' if broken else 'intact', ho['endpos_err']))
                summary.setdefault(key_vf, []).append(dict(T=T_gyr, f=lab, key=s['key'], ratio=ratio, off_r12=ho['off'] / s['r12'],
                                                           alone_off_r12=al['off'] / s['r12'], within=ho['within'], broken=bool(broken),
                                                           alone_ok=bool(ok_al)))
            n = len([r for r in rows if 'skipped' not in r])
            if not alone_ok:
                word = 'CANNOT TELL (alone run outside 25 per cent)'
            elif nb >= 3 and nb >= 0.5 * n:
                word = 'EXCLUDED'
            elif nb == 2 or (nb >= 3):
                word = 'STRAINED'
            else:
                word = 'says nothing (offsets: CANNOT TELL)'
            P(' -- T = %.1f Gyr, %s: broken %d of %d -> %s' % (T_gyr, lab, nb, n, word))
            for r in rows:
                P(r)
            sys.stdout.flush()
P('wall time %.1f s' % (time.time() - t0))
open(pref + tag + '_b2.txt', 'w').write('\n'.join(out) + '\n')
json.dump(summary, open(pref + tag + '_b2.json', 'w'), indent=1)
print('done', tag)
