#!/usr/bin/env python3
"""SHO17: gate G0b recounted. What amount of the cold component arrives inside R_3, against what the law needs there.
Independent of SHO6's script. Reads only CSD1's raw shell files. Information only; adopts nothing. kappa = 1/2 and 5.41 FITTED;
footings never pooled.   python3 sho17.py [--mutate] [--rounds 1,2,...]"""
import json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, '..', '..', '..'))
CSD = os.path.join(REPO, 'closure_2026_11_14', 'CSD1_charge_delivery_at_the_caustic', 'runs')
MUT = '--mutate' in sys.argv
RND = sys.argv[sys.argv.index('--rounds') + 1].split(',') if '--rounds' in sys.argv else ['1', '2', '3', '4', '5']
G = 4.30091e-6; TU = 0.977792; X = 5.41                     # kpc, km/s, Msun; time unit in Gyr
A0 = {'canonical': 9.3603e-11 * 3.0857e19 / 1e6, 'alt': 1.1312e-10 * 3.0857e19 / 1e6}
COS = {'canonical': (0.6740779913310114, 0.12094000633665247, 0.02235817066393584),
       'alt': (0.6739978899187015, 0.12092857774222121, 0.022349855508931912)}     # h, omega_cold, omega_b (KD1 settings)
FT = ('canonical', 'alt'); LM = (8.0, 9.0, 10.0, 10.7, 11.5)
bad = 0


def chk(name, ok, msg=''):
    global bad
    bad += (not ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name} {msg}", flush=True)


def ser(f, tag):
    d = json.load(open(os.path.join(CSD, f'csd1_{f}_M{tag}.json')))
    s = np.array(d['series'], float); c = d['series_cols']
    return {k: s[:, c.index(k)] for k in ('z', 'R_3_kpc', 'D_k3', 'Claw_k3')}


def claw(R, M, a0):
    """law's own amount inside R: solve g^2/(a0+g) = gN, softening 1 kpc as in the record"""
    gN = G * M * R / (R * R + 1) ** 1.5
    g = 0.5 * (gN + np.sqrt(gN * gN + 4 * a0 * gN)) if not MUT else np.sqrt(gN * a0)
    return R * R * (g - gN) / G


NEED, R3 = {}, {}


def section1():
    print('== 1. the two corrections, from the raw shell files and the law (log M_b 10.75, z 0.3)')
    for f in FT:
        at = lambda s, k, z: float(np.interp(z, s['z'][::-1], s[k][::-1]))
        a, b = ser(f, '10.45_N2400_A11.3'), ser(f, '11.5_N2400_A11.3'); w = (10.75 - 10.45) / 1.05; u = 0.3 / 2.2
        mix = lambda k, z, n=0: (1 - w) * at(a, k, z) / 10 ** (10.45 * n) + w * at(b, k, z) / 10 ** (11.5 * n)
        # (a) as the record does it: a straight line in z between z = 0 and z = 2.2
        D = (1 - u) * mix('D_k3', 0) + u * mix('D_k3', 2.2); C = (1 - u) * mix('Claw_k3', 0, 1) + u * mix('Claw_k3', 2.2, 1)
        print(f"  {f} (a) the record's straight line from z 0 to z 2.2: need {C:.4f}, inside {D*C:.4f}, shortfall {C-D*C:.4f}, need/share {C/X:.4f}, F_b <= {X/C:.4f}")
        chk('SHO6 correction 1 reproduced with the same inputs (0.77; 8.20 / 9.13)', abs(D*C - 0.769) < 0.002 and abs(C - D*C - {'canonical': 8.20, 'alt': 9.13}[f]) < 0.006)
        chk('SHO6 correction 2 reproduced with the same inputs (1.6577 / 1.8299)', abs(C/X - {'canonical': 1.6577, 'alt': 1.8299}[f]) < 2e-4)
        # (b) the shell files' own output at z = 0.3; R_3 and D_3 interpolated in log M_b; the law evaluated there
        R = math.exp((1 - w) * math.log(at(a, 'R_3_kpc', 0.3)) + w * math.log(at(b, 'R_3_kpc', 0.3)))
        Db = math.exp((1 - w) * math.log(at(a, 'D_k3', 0.3)) + w * math.log(at(b, 'D_k3', 0.3)))
        Cb = claw(R, 10 ** 10.75, A0[f]) / 10 ** 10.75
        lo, hi = ser(f, '10.7_N2400'), ser(f, '10.825_N2400')
        br = at(hi, 'Claw_k3', 0.3) / 10 ** 10.825, at(lo, 'Claw_k3', 0.3) / 10 ** 10.7
        print(f"  {f} (b) the files' own z = 0.3 outputs: R_3 = {R:.2f} kpc, need {Cb:.4f}, inside {Db*Cb:.4f}, shortfall {Cb-Db*Cb:.4f}, need/share {Cb/X:.4f}, F_b <= {X/Cb:.4f}; Q_req = {Cb-X:.4f}")
        chk('(b) need lies between the runs at log M_b 10.825 and 10.7', br[0] < Cb < br[1], f'{br[0]:.4f} < {Cb:.4f} < {br[1]:.4f}')
        print(f'     the record overstates the need by {C/Cb-1:+.3f}')
        for m in LM:
            s = ser(f, f'{m:g}_N2400'); r = s['R_3_kpc'][-1]; R3[f, m] = r
            NEED[f, m] = claw(r, 10 ** m, A0[f]) / 10 ** m
            chk(f'need at log M_b {m:g}, z 0', abs(NEED[f, m] / (s['Claw_k3'][-1] / 10 ** m) - 1) < 2e-3, f'{NEED[f, m]:.4f} at R_3 = {r:.2f} kpc')
        sl = np.polyfit(LM, [math.log10(NEED[f, m]) for m in LM], 1)[0]
        print(f'     trend of the need: M_b^{sl:+.3f}', flush=True)


TR = [0]


def verdict(cid, f, amt, note=''):
    """amt: dict m -> amount/M_b inside the record's R_3"""
    D = np.array([amt[m] / NEED[f, m] for m in LM]); sp = D.max() / D.min()
    sl = np.polyfit(LM, np.log10([amt[m] for m in LM]), 1)[0]
    w = ('REACHED' if D.min() >= 1 else 'NOT REACHED') + ', trend ' + ('MATCHES' if sp <= 1.26 else 'MISSES') + \
        ', level ' + ('MATCHES' if np.abs(np.log10(D)).max() <= 0.1 else 'MISSES')
    print(f'  {cid} {f:9s} amount ' + ' / '.join(f'{amt[m]:.2f}' for m in LM) + '  D ' + ' / '.join(f'{x:.3f}' for x in D)
          + f'  max/min {sp:.2f}, amount ~ M_b^{sl:+.3f}: {w} {note}', flush=True)
    return D


# published detected baryon fraction, McGaugh et al. 2010 (arXiv:0911.2700) Table 2, disks: log M_b, f_d, its error
FB = np.array([[7.28, .042, .019], [8.24, .056, .032], [8.62, .057, .007], [9.21, .11, .02], [9.31, .10, .05], [9.79, .15, .01],
               [9.85, .12, .01], [10.00, .16, .01], [10.26, .19, .03], [10.63, .25, .02], [10.99, .32, .03], [11.32, .38, .07]])
PB = np.polyfit(FB[:, 0], np.log10(FB[:, 1]), 1, w=FB[:, 1] / FB[:, 2])
fb = lambda m: float(10 ** np.polyval(PB, m))


def round1():
    print('== round 1: budget only'); TR[0] += 3
    print(f'  F_b(M_b) fit to Table 2: log F_b = {PB[0]:.3f} log M_b {PB[1]:+.3f}; at the five masses ' + ' / '.join(f'{fb(m):.3f}' for m in LM))
    for f in FT:
        verdict('E1', f, {m: X for m in LM})
        verdict('E2', f, {m: X / fb(m) for m in LM}, '(upper limit)')
        verdict('E3', f, {m: X / 0.07 for m in LM}, '(upper limit)')
        print(f'     {f}: F_b needed at most ' + ' / '.join(f'{X/NEED[f, m]:.3f}' for m in LM) + '; fraction of E2 that must be inside R_3 '
              + ' / '.join(f'{NEED[f, m]*fb(m)/X:.3f}' for m in LM))


class Cos:
    def __init__(s, f):
        h, oc, ob = COS[f]; s.h = h; s.H0 = 0.1 * h; s.Oc, s.Ob = oc / h**2, ob / h**2; s.Om = s.Oc + s.Ob; s.OL = 1 - s.Om
        rc = 3 * s.H0**2 / (8 * math.pi * G); s.nc, s.nb = s.Oc * rc, s.Ob * rc
        s.k = 1.5 * math.sqrt(s.OL) * s.H0
    def a(s, t): return (s.Om / s.OL) ** (1/3) * np.sinh(s.k * t) ** (2/3)
    def t(s, a): return math.asinh(math.sqrt(s.OL / s.Om * a**3)) / s.k
    def H(s, a): return s.H0 * math.sqrt(s.Om * a**-3 + s.OL)


C = {f: Cos(f) for f in FT}


def ramp(t):
    x = np.clip(t * TU, 0, 1)
    return x * x * (3 - 2 * x)


def shells(f, m, kind, eps=1.0, N=700, delta=None, zf=0.0, count=False, f_dt=0.05, umax=15.0, umin=0.1,
           zi=10.0, a0x=1.0, share=1.0, zon=None):
    """Cold shells from z = 10. kind: dust | clock | lawpull | lawtotal. count: shells are sorted for the enclosed mass and
    share one step; otherwise each shell keeps its Lagrangian mass and has its own step. Returns r, dM, passes."""
    c = C[f]; Mb = 10 ** m; a0 = A0[f] * a0x; XM = (Mb / (4 * math.pi / 3 * c.nc)) ** (1/3)
    x = XM * np.logspace(math.log10(umin), math.log10(umax), N)
    nc = c.nc * share; cold = 4 * math.pi / 3 * c.nc * (1 - share)      # share < 1: the removed part stays as a smooth background
    MX = 4 * math.pi / 3 * nc * x**3; dM = np.diff(np.concatenate([[0], MX]))
    d = np.zeros(N) if delta is None else np.minimum(delta(MX), 0.6)
    ai = 1 / (1 + zi); ti = c.t(ai); te = c.t(1 / (1 + zf))
    r = x * ai * (1 - d/3); v = c.H(ai) * r * (1 - d/3)
    t = np.full(N, ti); nh = np.zeros(N, int)

    TI = ti if zon is None else c.t(1 / (1 + zon))           # when the baryon lump starts to appear

    def enc(r):
        if not count:
            return MX
        o = np.argsort(r); cs = np.cumsum(dM[o]) - 0.5 * dM[o]; e = np.empty(N); e[o] = cs
        return e

    def acc(t, r):
        a = c.a(t); M = Mb * ramp(t - TI); re3 = (r*r + eps*eps) ** 1.5
        nb = 4 * math.pi / 3 * a**-3; lam = c.OL * c.H0**2 * r; bb = nb * c.nb * G * r; gb = G * M * r / re3; m0 = enc(r)
        bb = bb + cold * a**-3 * G * r
        if kind == 'dust':
            return -gb - bb - G * m0 * r / re3 + lam
        ex = m0 - nb * nc * r**3; cm = nb * nc * G * r
        if kind == 'clock':
            y = np.clip(G * ex / r**2, -0.999 * a0, 0.999 * a0)
            return -gb - y + a0 * y / (a0 - np.abs(y)) - bb - cm + lam
        s = gb if kind == 'lawpull' else gb + np.maximum(G * ex * r / re3, 0)
        return -0.5 * (s + np.sqrt(s*s + 4 * a0 * s)) - bb - cm + lam

    A = acc(t, r); n = 0
    if count:                                             # shared step
        while t[0] < te * (1 - 1e-12):
            re = np.sqrt(r*r + eps*eps)
            dt = float((f_dt * np.minimum(np.sqrt(re / np.maximum(np.abs(A), 1e-9)), re / np.maximum(np.abs(v), 1e-3))).min())
            dt = min(dt, 0.05, te - t[0])
            vh = v + 0.5 * dt * A; r = r + dt * vh; t = t + dt
            hit = r < 0; r = np.abs(r); vh = np.where(hit, -vh, vh); nh += hit
            A = acc(t, r); v = vh + 0.5 * dt * A
        return r, dM, nh
    R_, N_ = np.empty(N), np.zeros(N, int); idx = np.arange(N); full = MX
    while len(idx):
        re = np.sqrt(r*r + eps*eps)
        dt = f_dt * np.minimum(np.sqrt(re / np.maximum(np.abs(A), 1e-9)), re / np.maximum(np.abs(v), 1e-3))
        dt = np.minimum(np.minimum(dt, 0.05), te - t); r0, v0 = r, v
        vh = v + 0.5 * dt * A; r = r + dt * vh; t = t + dt
        if kind == 'clock':
            ex = np.maximum(MX - 4 * math.pi / 3 * c.a(t)**-3 * nc * r**3, 0)
            rw = np.maximum(1.2 * np.sqrt(G * ex / a0), 0.3); hit = r < rw; r = np.where(hit, 2 * rw - r, r)
            A = acc(t, r); v = np.where(hit, 0, vh + 0.5 * dt * A)
            if hit.any():                                 # outgoing speed from the energy at the start of the step
                dV = -(r - r0) * (acc(t, r0) + 4 * acc(t, 0.5 * (r + r0)) + A) / 6
                v = np.where(hit, np.sqrt(np.maximum(v0*v0 - 2 * dV, 0)), v)
        else:
            hit = r < 0; r = np.abs(r); vh = np.where(hit, -vh, vh); A = acc(t, r); v = vh + 0.5 * dt * A
        nh = nh + hit; n += 1
        if n % 50 == 0 or (t >= te * (1 - 1e-12)).all():
            done = t >= te * (1 - 1e-12)
            R_[idx[done]] = r[done]; N_[idx[done]] = nh[done]; k = ~done
            idx, r, v, t, A, nh, MX = idx[k], r[k], v[k], t[k], A[k], nh[k], MX[k]
    return R_, dM, N_


def read(out, f, m, R=None, a0x=1.0):
    r, dM, nh = out; R = R or R3[f, m]; Mb = 10 ** m; ok = (nh >= 3).any()
    q = float(dM[r < R].sum()) / Mb
    if not ok:
        return q, float('nan'), float('nan')
    R3o = float(r[nh >= 3].max())
    return q, R3o, float(dM[r < R3o].sum()) / claw(R3o, Mb, A0[f] * a0x)


def lane(cid, f, kind, note='', **kw):
    amt, own = {}, []
    for m in LM:
        k = dict(kw)
        for a in ('delta', 'eps'):
            if a in k and callable(k[a]):
                k[a] = k[a](m)
        q, ro, do = read(shells(f, m, kind, **k), f, m); amt[m] = q; own.append((ro, do))
    D = verdict(cid, f, amt, note)
    print('       own third-passage radius ' + ' / '.join(f'{a:.0f}' for a, _ in own) + ' kpc; D there ' + ' / '.join(f'{b:.3f}' for _, b in own), flush=True)
    return D


def EPS(f, x=0.02):
    return lambda m: x * R3[f, m]


def turned(f, m, zi):
    """cold mass whose shell is falling or has passed the centre today, over M_b (law pull): last shell with r(today) below its
    value a short time earlier"""
    a = shells(f, m, 'lawpull', eps=0.02 * R3[f, m], N=300, umin=1.0, zi=zi); b = shells(f, m, 'lawpull', eps=0.02 * R3[f, m], N=300, umin=1.0, zi=zi, zf=0.005)
    fall = (a[0] < b[0]) | (a[2] > 0)
    return float(np.cumsum(a[1])[np.where(fall)[0].max()]) / 10 ** m


def implied(lab, f, zi):
    F = [X / turned(f, m, zi) for m in LM]
    print(f'     {lab} {f}: retained fraction implied by the turned-round mass ' + ' / '.join(f'{x:.3f}' for x in F) + '; published '
          + ' / '.join(f'{fb(m):.3f}' for m in LM) + '; ratio ' + ' / '.join(f'{x/fb(m):.2f}' for x, m in zip(F, LM)), flush=True)


def round2():
    print('== round 2: arrival from the expansion, seed = baryons only'); TR[0] += 3
    f = 'canonical'                                       # control: the record's seeded device at its own mass
    q, ro, do = read(shells(f, 10.45, 'clock', delta=lambda M: np.minimum(11.3 * 10**10.45 / M, 0.3), N=1500), f, 10.45, 74.853)
    chk('control: rebuilt clock device, seeded, log M_b 10.45, z 0, against CSD1 (R_3 74.85 kpc, D_3 0.0782)',
        abs(ro/74.853 - 1) < 0.1 and abs(do/0.0782 - 1) < 0.15, f'R_3 {ro:.1f}, D_3 {do:.4f}')
    for f in FT:
        lane('E4', f, 'dust', eps=EPS(f, 0.05), count=True, N=400, f_dt=0.1)
        lane('E5', f, 'clock')
        lane('E6', f, 'lawpull', eps=EPS(f), N=2000)
        lane('  (start z 50)', f, 'lawpull', eps=EPS(f), N=2000, zi=50.0)
        implied('E6', f, 10.0); implied('E6 (start z 50)', f, 50.0)
    checks_E6()


def checks_E6():
    print('== checks on E6 (not new candidates); D at the candidate\'s own third-passage radius, canonical, log M_b 10.7')
    f, m = 'canonical', 10.7; e = 0.02 * R3[f, m]
    def one(lab, **kw):
        q, ro, do = read(shells(f, m, 'lawpull', **{**dict(eps=e, N=700), **kw}), f, m, a0x=kw.get('a0x', 1.0))
        print(f'  {lab:44s} inside record R_3 {q:6.2f} M_b, D {q/NEED[f, m]:.3f}; own radius {ro:4.0f} kpc, D {do:.3f}', flush=True)
        return q / NEED[f, m], do
    b = one('base')
    v = [one('V1 N 2100', N=2100), one('V1 step halved', f_dt=0.025), one('V1 softening halved', eps=e/2)]
    chk('V1 converged: D inside the record radius within 10 %', max(abs(x[0]/b[0] - 1) for x in v) < 0.1)
    for z in (5.0, 20.0, 50.0):
        one(f'V2 start z = {z:g}', zi=z)
    for z in (0.3, 2.0):
        one(f'V3 read at z = {z:g} (first D uses the z 0 radius)', zf=z)
    p = one('V4 a0 x 4 (first D uses the old need)', a0x=4.0)
    print(f'     V4: own D changes by {p[1]/b[1]-1:+.3f} when a0 is multiplied by 4')
    h = one('V5 half the cold density, same expansion', share=0.5)
    print(f'     V5: own D is multiplied by {h[1]/b[1]:.3f} when the cold density is halved')


def spectrum(f):
    """covariance of the linear density at z = 0 between spheres of cold mass M and Mp; no-wiggle transfer function of
    Eisenstein & Hu 1998; amplitude and tilt from the record's CMB settings"""
    c = C[f]; h, oc, ob = COS[f]; As, ns = (2.1373678e-9, 0.9674237) if f == 'canonical' else (2.1367511e-9, 0.9674352)
    om = oc + ob; k = np.logspace(-5, 3, 6000)                  # 1/Mpc
    s = 44.5 * math.log(9.83 / om) / math.sqrt(1 + 10 * ob ** 0.75)
    al = 1 - 0.328 * math.log(431 * om) * ob / om + 0.38 * math.log(22.3 * om) * (ob / om) ** 2
    Gam = om / h * (al + (1 - al) / (1 + (0.43 * k * s) ** 4)); q = k / h * (2.7255 / 2.7) ** 2 / Gam
    L = np.log(2 * math.e + 1.8 * q); T = L / (L + (14.2 + 731 / (1 + 62.5 * q)) * q * q)
    g0 = 2.5 * c.Om / (c.Om ** (4/7) - c.OL + (1 + c.Om/2) * (1 + c.OL/70))          # growth suppression today
    H = h / 2997.92458
    d2 = (4/25) * As * (k / 0.05) ** (ns - 1) * (k * k * T / (H * H * c.Om)) ** 2 * g0 ** 2
    def W(M):
        x = k * (3 * M / (4 * math.pi * c.nc)) ** (1/3) / 1e3
        return np.where(x < 1e-2, 1 - x*x/10, 3 * (np.sin(x) - x * np.cos(x)) / np.maximum(x, 1e-2) ** 3)
    lk = np.log(k)
    cov = lambda M, Mp: float(np.sum(d2 * W(M) * W(Mp)) * (lk[1] - lk[0]))
    return cov, g0


def peak(f, m, nu):
    """linear overdensity at z = 10 inside cold mass M, for a nu-sigma peak smoothed on the mass the region needs at F_b"""
    cov, g0 = SPEC[f]; Mp = X * 10 ** m / fb(m); sp = math.sqrt(cov(Mp, Mp))
    lm = np.linspace(m - 4, m + 5, 60); y = np.array([cov(10 ** q, Mp) for q in lm]) / sp * nu / (11 * g0)
    return lambda M: np.interp(np.log10(M), lm, y)


SPEC = {}


def round3():
    print("== round 3: the seed is the measured spectrum"); TR[0] += 3
    for f in FT:
        SPEC[f] = spectrum(f); cov = SPEC[f][0]; R8 = 8e3 / COS[f][0]; M8 = 4 * math.pi / 3 * C[f].nc * R8 ** 3
        s8 = math.sqrt(cov(M8, M8)); chk(f'sigma_8 of the spectrum used {f}', abs(s8 / 0.82 - 1) < 0.05, f'{s8:.3f}')
        lane('E7', f, 'dust', eps=EPS(f, 0.05), count=True, N=400, f_dt=0.1, delta=lambda m: peak(f, m, 1.0))
        lane('  (nu = 2)', f, 'dust', eps=EPS(f, 0.05), count=True, N=400, f_dt=0.1, delta=lambda m: peak(f, m, 2.0))
        lane('E8', f, 'clock', delta=lambda m: peak(f, m, 1.0))
        lane('E9', f, 'lawtotal', eps=EPS(f, 0.05), count=True, N=400, f_dt=0.1)


def round4():
    print('== round 4: one premise changed in each'); TR[0] += 3
    for f in FT:
        cov, g0 = SPEC.get(f) or SPEC.setdefault(f, spectrum(f))

        def closed(m):
            Mp = X * 10 ** m / fb(m); p = peak(f, m, 1.0)
            return lambda M: np.where(M <= Mp, p(M), p(np.array(Mp)) * Mp / M)
        lane('E10', f, 'dust', eps=EPS(f, 0.05), count=True, N=400, f_dt=0.1, delta=closed)
        amt = {}; zs = []
        for m in LM:
            Mp = X * 10 ** m / fb(m); s0 = math.sqrt(cov(Mp, Mp)) / g0             # matter-era extrapolation, s0/(1+z) = 1.686
            gr = lambda z: s0 / (1 + z) * (lambda O, L: 2.5 * O / (O ** (4/7) - L + (1 + O/2) * (1 + L/70)))(
                C[f].Om * (1+z)**3 / (C[f].Om * (1+z)**3 + C[f].OL), C[f].OL / (C[f].Om * (1+z)**3 + C[f].OL))
            z = np.linspace(0, 9.9, 2000); up = [q for q in z if gr(q) >= 1.686]
            zs.append(max(up) if up else float('nan'))
            amt[m] = read(shells(f, m, 'lawpull', eps=0.02 * R3[f, m], N=1000, zon=zs[-1]), f, m)[0] if up else 1e-9
        verdict('E11', f, amt, '(collapse at z = ' + ' / '.join(f'{q:.2f}' for q in zs) + ')')
        lane('E12', f, 'lawpull', eps=EPS(f), N=1500, zi=1089.0, umin=0.3)
        implied('E12', f, 1089.0)


def conv():
    print('== checks on the dust runs (sorted shells)')
    f = 'canonical'
    for m in (8.0, 10.7):
        Mp = X * 10 ** m / fb(m); SPEC.get(f) or SPEC.setdefault(f, spectrum(f)); p = peak(f, m, 1.0)
        d = lambda M: np.where(M <= Mp, p(M), p(np.array(Mp)) * Mp / M)
        q = [read(shells(f, m, 'dust', eps=0.05 * R3[f, m], count=True, N=n, f_dt=dt, delta=d), f, m)[0] for n, dt in ((400, 0.1), (800, 0.1), (400, 0.05))]
        print(f'  E10 log M_b {m:g}: N 400 / N 800 / half step: ' + ' / '.join(f'{x:.2f}' for x in q) + f' M_b; largest change {max(abs(x/q[0]-1) for x in q):.0%}', flush=True)


if __name__ == '__main__':
    if len(RND) == 5 and not MUT:                          # full run: two processes side by side, printed in order
        import subprocess
        P = [subprocess.Popen([sys.executable, '-B', os.path.abspath(__file__), '--rounds', k], stdout=subprocess.PIPE, text=True) for k in ('1,2', '3,4')]
        T = [q.communicate()[0] for q in P]
        print(T[0][:T[0].index('trials:')] + T[1][T[1].index('== round 3'):T[1].index('trials:')], end='')
        bad = sum(q.returncode != 0 for q in P); TR[0] = 12
    else:
        section1()
        for k in RND:
            g = globals().get('round' + k)
            if g:
                g()
        if '4' in RND:
            conv()
    print(f'trials: {TR[0]}')
    print('RESULT', 'FAIL' if bad else 'PASS', f'({bad} failed)' + (' [MUTATE: the need taken as sqrt(gN a0) - gN, a wrong law]' if MUT else ''))
    sys.exit(1 if bad else 0)
