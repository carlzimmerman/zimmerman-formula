#!/usr/bin/env python3
"""OSP1: the whole barotropic cold-term class (cold term any function of Q alone) against the record's forest cap.

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Cold dark energy (a gravitating field component, never a particle). Footings never pooled.
Criteria: FROZEN_CRITERIA.md (committed alone first). Run from the repo root:
    python3 -B closure_2026_12_10/OSP1_one_stiffness_barotrope_class/osp1.py            -> osp1.out / osp1.json
    python3 -B closure_2026_12_10/OSP1_one_stiffness_barotrope_class/osp1.py --mutate   -> osp1_MUTATE.out / .json, exit 1
"""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import quad, cumulative_trapezoid
from scipy.optimize import brentq

MUTATE = '--mutate' in sys.argv
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
TAG = '_MUTATE' if MUTATE else ''
LINES = []


def out(s=''):
    print(s)
    LINES.append(s)


# ------------------------------------------------------------------ constants (SI)
G = 6.67430e-11
MSUN = 1.988409870698051e30
KPC = 3.0856775814913673e19
MPC = 1e3 * KPC
KMS = 1e3
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
X = 5.41                                   # FITTED
C_FOREST = 13.0 * KMS                      # record: FLH1 FROZEN_CRITERIA.md:52 (census_A R13)
C0 = C_FOREST * (100.0 if MUTATE else 1.0)  # the cap used in T1-T4 (MUTATE: x 100)
VS = [30, 50, 80, 120, 190, 300]
NE_MULT = [1, 10, 100]
ZMAX = [1100, 30, 3400]
ETAS = [0.1, 1.0]
R_IN = 1.0 * KPC

KD1 = json.load(open(REPO / 'closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json'))['footings']
RES = {'lane': 'OSP1', 'mutate': MUTATE,
       'criteria_sha256': hashlib.sha256((HERE / 'FROZEN_CRITERIA.md').read_bytes()).hexdigest(),
       'header': "Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. "
                 "kappa = 1/2, 5.41 and L* FITTED."}
out('OSP1 ' + RES['header'] + (' MUTATE run (cap c0 x 100).' if MUTATE else ''))
out(f"criteria sha256 {RES['criteria_sha256']}")


def n2_of(f):
    """mean cold density at z = 2 from KD1's footing omega_d (as FLH1 flh1_numbers.py:122-128, 244)."""
    od = KD1[f]['setting']['omega_d']
    rho0 = od * 3 * (1e5 / MPC) ** 2 / (8 * math.pi * G)
    return 27.0 * rho0, rho0, od


# ------------------------------------------------------------------ galaxy model
class Gal:
    def __init__(self, v, a0, r_in=None, r_in_frac=None):
        self.v = v
        self.R3 = (1 + X) * v ** 2 / a0
        self.Mb = v ** 4 / (G * a0)
        self.Mph = X * self.Mb
        self.r_in = r_in if r_in is not None else r_in_frac * self.R3
        self.ok = self.r_in < self.R3
        self.L = math.log(self.R3 / self.r_in) if self.ok else float('nan')

    def D(self, r):
        if r >= self.r_in:
            return self.v ** 2 * math.log(self.R3 / r)
        return self.v ** 2 * (self.L + 0.5 * (1 - (r / self.r_in) ** 2))

    def Dmax(self):
        return self.v ** 2 * (self.L + 0.5)

    def r_of_D(self, Dv):
        """radius where D = Dv (D decreasing in r); None if Dv >= D(0); R3 if Dv <= 0."""
        if Dv >= self.Dmax():
            return None
        if Dv <= 0:
            return self.R3
        if Dv <= self.v ** 2 * self.L:
            return self.R3 * math.exp(-Dv / self.v ** 2)
        x2 = 1 - 2 * (Dv / self.v ** 2 - self.L)
        return self.r_in * math.sqrt(max(x2, 0.0))


def mass_excess(gal, nfun, ne, breaks=()):
    pts = sorted({gal.r_in, *[b for b in breaks if b is not None and 0 < b < gal.R3]})
    f = lambda r: 4 * math.pi * r * r * (nfun(gal.D(r)) - ne)
    tot = 0.0
    edges = [0.0] + pts + [gal.R3]
    for a, b in zip(edges[:-1], edges[1:]):
        if b > a:
            tot += quad(f, a, b, limit=400, epsabs=0, epsrel=1e-10)[0]
    return tot


# ------------------------------------------------------------------ cap-saturating fluid (closed form)
def n_capsat(Dv, ne, n2, nmax, c0=None):
    c0 = C0 if c0 is None else c0
    y = (ne / n2) ** (1 / 3) + Dv / (3 * c0 ** 2)
    return min(n2 * y ** 3, nmax)


def D_sat(ne, n2, nmax, c0=None):
    c0 = C0 if c0 is None else c0
    return 3 * c0 ** 2 * ((nmax / n2) ** (1 / 3) - (ne / n2) ** (1 / 3))


def cell_capsat(gal, ne, n2, nmax):
    nf = lambda Dv: n_capsat(Dv, ne, n2, nmax)
    rs = gal.r_of_D(D_sat(ne, n2, nmax))
    Mc = mass_excess(gal, nf, ne, (rs,))
    Mtot = Mc + ne * 4 * math.pi / 3 * gal.R3 ** 3
    return dict(n_center=nf(gal.Dmax()), Mc=Mc, Mtot=Mtot, ratio=Mc / gal.Mph, ratio_total=Mtot / gal.Mph,
                r_sat_kpc=(rs / KPC if rs is not None else None))


# ------------------------------------------------------------------ general enthalpy solver (any c_s^2(n))
class Baro:
    """tabulates h(n) = Int_{ne}^{n} c_s^2 dln n on a log grid and inverts it. Rigid above n_hi if rigid_top."""

    def __init__(self, cs2, ne, n_hi, npts=200001):
        self.lnn = np.linspace(math.log(ne), math.log(n_hi), npts)
        self.h = cumulative_trapezoid(cs2(np.exp(self.lnn)), self.lnn, initial=0.0)
        self.ne = ne

    def n(self, Dv):
        if Dv >= self.h[-1]:
            return math.exp(self.lnn[-1])
        return math.exp(np.interp(Dv, self.h, self.lnn))


# ------------------------------------------------------------------ controls K0, K0b
ctrl = {}
mu = 1e9 / MPC
v200, r10 = 200 * KMS, 10 * KPC
Dk0 = v200 ** 2 * math.log(2.0)
ne_k0 = 1e-60
nexp = mu ** 2 * Dk0 / (4 * math.pi * G)
b = Baro(lambda n: 4 * math.pi * G * n / mu ** 2, ne_k0, 10 * nexp)
nk0 = b.n(Dk0)
lawden = v200 ** 2 / (4 * math.pi * G * r10 ** 2)
k0 = dict(n_solver=nk0, n_FLH1_formula=nexp, rel=abs(nk0 / nexp - 1), ratio_law=nk0 / lawden, JSS1=6.9e13)
k0['ok'] = bool(k0['rel'] < 0.01 and abs(k0['ratio_law'] / 6.9e13 - 1) < 0.01)
ctrl['K0'] = k0
out(f"K0 quadratic c_s^2 = 4 pi G n/mu^2 via the general solver: n = {nk0:.6e} kg/m^3 vs FLH1 mu^2 dPhi/(4 pi G) = "
    f"{nexp:.6e} (rel {k0['rel']:.1e}); in units of the law's own density {k0['ratio_law']:.4e} vs JSS1 6.9e13: "
    + ('PASS' if k0['ok'] else 'FAIL'))
k0b = {}
for f in A0:
    n2, rho0, od = n2_of(f)
    muF = math.sqrt(4 * math.pi * G * n2) / C_FOREST * MPC
    k0b[f] = dict(muF=muF, record=17.0, ok=bool(abs(muF / 17.0 - 1) < 0.01))
    out(f"K0b [{f}] omega_d {od:.6f} (KD1): rho_cold,0 = {rho0:.5e} kg/m^3, n_2 = {n2:.5e} kg/m^3 "
        f"= {n2 / (MSUN / KPC ** 3):.2f} Msun/kpc^3; forest mu_F(z 2, 13 km/s) = {muF:.3f} per Mpc vs FLH1 17.0: "
        + ('PASS' if k0b[f]['ok'] else 'FAIL'))
ctrl['K0b'] = k0b

# ------------------------------------------------------------------ envelope lemma, numerical check
rng = np.random.default_rng(20261210)
viol, npairs = 0, 400
maxrel = 0.0
for i in range(npairs):
    ne = 10 ** rng.uniform(-28, -24)
    nhi = ne * 1e12
    knots = np.linspace(math.log(ne), math.log(nhi), rng.integers(3, 12))
    vb = 10 ** rng.uniform(2, 11, size=knots.size)                   # (m/s)^2
    dv = np.where(rng.uniform(size=knots.size) < 0.3, 0.0, 10 ** rng.uniform(0, 11, size=knots.size))
    cb = lambda n, vb=vb, knots=knots: np.interp(np.log(n), knots, vb)
    ca = lambda n, vb=vb, dv=dv, knots=knots: np.interp(np.log(n), knots, vb + dv)
    Ba, Bb = Baro(ca, ne, nhi, 20001), Baro(cb, ne, nhi, 20001)
    for Dv in 10 ** rng.uniform(0, math.log10(Bb.h[-1]) - 1e-6, size=50):
        na, nb = Ba.n(Dv), Bb.n(Dv)
        if na > nb * (1 + 1e-9):
            viol += 1
            maxrel = max(maxrel, na / nb - 1)
ctrl['envelope'] = dict(pairs=npairs, depths_per_pair=50, violations=viol, max_rel=maxrel, ok=bool(viol == 0))
out(f"Envelope lemma check: {npairs} random pairs (c_a^2 >= c_b^2 pointwise) x 50 depths: violations {viol} "
    f"(max rel {maxrel:.1e}): " + ('PASS' if viol == 0 else 'FAIL'))


def word(r, eta):
    return 'GATHERS' if r > eta else 'ABSENT'


# ------------------------------------------------------------------ T1, K0c, K1
T1, K0c_max, K1_bad = {}, 0.0, []
for f, a0 in A0.items():
    n2 = n2_of(f)[0]
    out(f"\n[{f}] a0 = {a0:.4e} m/s^2; c0 = {C0 / KMS:g} km/s; n_2 = {n2:.4e} kg/m^3")
    for zm in ZMAX:
        nmax = n2 * ((1 + zm) / 3) ** 3
        for rlab, kw in (('rin1kpc', dict(r_in=R_IN)), ('rin0.1R3', dict(r_in_frac=0.1))):
            prim = (zm == 1100 and rlab == 'rin1kpc')
            if prim:
                out(f"[{f}] T1 PRIMARY (r_in 1 kpc, z_max 1100, n_max = {nmax / n2:.4e} n_2, enthalpy to n_max "
                    f"{D_sat(n2, n2, nmax) / KMS ** 2:.4e} (km/s)^2)")
                out('   v   n_e/n2   R3[kpc]   M_ph[Msun]   n(0)/n2     M_c[Msun]   M_c/M_ph  (total/M_ph)  eta0.1   eta1')
            else:
                out(f"[{f}] T1 beside ({rlab}, z_max {zm}):")
            for v in VS:
                gal = Gal(v * KMS, a0, **kw)
                for m in NE_MULT:
                    key = f'{f}|{rlab}|z{zm}|v{v}|ne{m}'
                    if not gal.ok:
                        T1[key] = dict(na=True, R3_kpc=gal.R3 / KPC)
                        out(f"  {v:4d} {m:6d}   R3 = {gal.R3 / KPC:.3f} kpc <= r_in: n/a")
                        continue
                    ne = m * n2
                    c = cell_capsat(gal, ne, n2, nmax)
                    c.update(R3_kpc=gal.R3 / KPC, Mph_Msun=gal.Mph / MSUN, Mb_Msun=gal.Mb / MSUN,
                             w01=word(c['ratio'], 0.1), w1=word(c['ratio'], 1.0))
                    if prim:
                        # K0c: general solver on the same cell
                        cs2 = lambda n, n2=n2: C0 ** 2 * (n / n2) ** (1 / 3)
                        B = Baro(cs2, ne, nmax, 400001)
                        Mg = mass_excess(gal, B.n, ne, (gal.r_of_D(B.h[-1]),))
                        rel = abs(Mg / c['Mc'] - 1) if c['Mc'] > 0 else 0.0
                        K0c_max = max(K0c_max, rel)
                        c['K0c_rel'] = rel
                    if True:
                        # K1: planted rigid, every T1 cell
                        cr = 1e4 * KMS
                        B1 = Baro(lambda n: cr ** 2 + 0 * n, ne, ne * math.exp(1.01 * gal.Dmax() / cr ** 2) * 1.0001, 20001)
                        M1 = mass_excess(gal, B1.n, ne)
                        c['K1_ratio'] = M1 / gal.Mph
                        if word(c['K1_ratio'], 0.1) != 'ABSENT' or word(c['K1_ratio'], 1.0) != 'ABSENT':
                            K1_bad.append(key)
                    T1[key] = c
                    rs = f"{c['r_sat_kpc']:.2f}" if c['r_sat_kpc'] else '-'
                    out(f"  {v:4d} {m:6d}  {gal.R3 / KPC:8.3f}  {gal.Mph / MSUN:11.4e}  {c['n_center'] / n2:10.4e}  "
                        f"{c['Mc'] / MSUN:11.4e}  {c['ratio']:9.4e}  ({c['ratio_total']:.3e})  {c['w01']:8s} {c['w1']:8s}"
                        f" r_sat {rs}")
ctrl['K0c'] = dict(max_rel=K0c_max, ok=bool(K0c_max < 1e-3))
ctrl['K1'] = dict(bad_cells=K1_bad, ok=bool(not K1_bad))
out(f"\nK0c closed form vs general solver, all primary cells: max rel {K0c_max:.2e} (line 1e-3): "
    + ('PASS' if ctrl['K0c']['ok'] else 'FAIL'))
k1max = max(v['K1_ratio'] for v in T1.values() if 'K1_ratio' in v)
out(f"K1 planted rigid c_s = 1e4 km/s: max M_c/M_ph over all T1 cells {k1max:.3e}; non-ABSENT cells {len(K1_bad)}: "
    + ('PASS' if ctrl['K1']['ok'] else 'FAIL'))
RES['T1'] = T1


# ------------------------------------------------------------------ T2 v_crit
def ratio_v(vkms, f, ne_mult, zm=1100):
    n2 = n2_of(f)[0]
    gal = Gal(vkms * KMS, A0[f], r_in=R_IN)
    return cell_capsat(gal, ne_mult * n2, n2, n2 * ((1 + zm) / 3) ** 3)['ratio']


T2 = {}
out('\nT2 v_crit (cap-saturating fluid, r_in 1 kpc, z_max 1100); scan starts where R3 > r_in')
for f, a0 in A0.items():
    vmin = math.sqrt(a0 * R_IN / (1 + X)) / KMS * 1.0001
    vs = np.geomspace(max(10.0, vmin), 3000.0, 200)
    for m in NE_MULT:
        rr = np.array([ratio_v(v, f, m) for v in vs])
        for eta in ETAS:
            s = np.sign(rr - eta)
            idx = np.where(s[:-1] != s[1:])[0]
            roots = [brentq(lambda v: ratio_v(v, f, m) - eta, vs[i], vs[i + 1], xtol=1e-6) for i in idx]
            mono = bool(np.all(np.diff(rr) > 0))
            T2[f'{f}|ne{m}|eta{eta:g}'] = dict(v_crit=roots, monotone=mono, v_scan_min=float(vs[0]))
            out(f"[{f}] n_e = {m:3d} n_2, eta {eta:g}: v_crit = " + (', '.join(f'{r:.3f}' for r in roots) or 'none')
                + f" km/s (ratio monotone in v on scan: {mono}; scan from {vs[0]:.2f} km/s)")
RES['T2'] = T2

# ------------------------------------------------------------------ T3 static loophole
T3 = {}
out('\nT3 static loophole (edge below n_2; H alone puts no cap below n_2)')


def n_twostage(Dv, ne, n2, nmax, cs_low):
    Hlow = cs_low ** 2 * math.log(n2 / ne)
    if Dv <= Hlow:
        return ne * math.exp(Dv / cs_low ** 2)
    return min(n2 * (1 + (Dv - Hlow) / (3 * C0 ** 2)) ** 3, nmax)


def cL2(n, n2):
    return 4 * math.pi * G * n / (3 * (n / n2) ** (1 / 3) / MPC) ** 2


def n_L(Dv, ne, n2, nmax):
    hL = lambda n: 3 * (cL2(n, n2) - cL2(ne, n2))
    Hlow = hL(n2)
    if Dv <= Hlow:
        c2 = Dv / 3 + cL2(ne, n2)                      # c_L^2 at n, c_L^2 propto n^(1/3)
        return n2 * (c2 / cL2(n2, n2)) ** 3
    return min(n2 * (1 + (Dv - Hlow) / (3 * C0 ** 2)) ** 3, nmax)


for f, a0 in A0.items():
    n2, rho0, _ = n2_of(f)
    n0 = rho0
    nmax = n2 * (1101 / 3) ** 3
    g300 = Gal(300 * KMS, a0, r_in=R_IN)
    gcl = Gal(1000 * KMS, a0, r_in_frac=1 / 50)
    Dcl_brief = (1000 * KMS) ** 2 * math.log(50)
    t = {}
    for elab, ne in (('n0', n0), ('n2/8', n2 / 8)):
        for dlab, Dm in (('v300', g300.Dmax()), ('cluster_brief', Dcl_brief)):
            cmin = math.sqrt(Dm / math.log(n2 / ne))
            t[f'a|{elab}|{dlab}'] = dict(D_max=Dm, c_min_kms=cmin / KMS)
            out(f"[{f}] (a) edge {elab}: D_max {Dm / KMS ** 2:.4e} (km/s)^2 ({dlab}) -> c_min = {cmin / KMS:.1f} km/s "
                f"(record R7 beside: cosmic c_s today <= 270-330 km/s)")
    for glab, gal in (('v300', g300), ('cluster', gcl)):
        ne = n0
        rat = lambda c: mass_excess(gal, lambda Dv: n_twostage(Dv, ne, n2, nmax, c), ne) / gal.Mph - 0.1
        lo, hi = 1.0 * KMS, 1e5 * KMS
        cb = brentq(rat, lo, hi, xtol=1e-3) if rat(lo) > 0 > rat(hi) else None
        t[f'b|{glab}'] = dict(c_eta01_kms=(cb / KMS if cb else None), R3_kpc=gal.R3 / KPC, Dmax=gal.Dmax())
        out(f"[{f}] (b) {glab} (R3 {gal.R3 / KPC:.1f} kpc, D(0) {gal.Dmax() / KMS ** 2:.4e} (km/s)^2), edge n_0: least "
            f"constant c_s on [n_0, n_2] with M_c/M_ph = 0.1: " + (f"{cb / KMS:.1f} km/s" if cb else 'no root'))
    for clab in ('v300', 'cluster_brief'):
        cmin = t[f'a|n0|{clab}']['c_min_kms'] * KMS
        for zlab, n, z in (('z0', n0, 0), ('z1', 8 * n0, 1)):
            kJ = math.sqrt(4 * math.pi * G * n) / cmin
            lam = 2 * math.pi / kJ
            t[f'c|{clab}|{zlab}'] = dict(kJ_phys_perMpc=kJ * MPC, lambda_phys_Mpc=lam / MPC,
                                         lambda_comov_Mpc=lam * (1 + z) / MPC)
            out(f"[{f}] (c) c_min({clab}) {cmin / KMS:.1f} km/s at the mean density {zlab}: k_J = {kJ * MPC:.4f} per Mpc "
                f"(physical), Jeans length 2 pi/k_J = {lam / MPC:.2f} Mpc physical, {lam * (1 + z) / MPC:.2f} Mpc comoving")
    out(f"[{f}] (d) ASSUMPTION L cap: c_L(n_0) = {math.sqrt(cL2(n0, n2)) / KMS:.2f}, c_L(n_2/8) = "
        f"{math.sqrt(cL2(n2 / 8, n2)) / KMS:.2f}, c_L(n_2^-) = {math.sqrt(cL2(n2, n2)) / KMS:.2f} km/s; enthalpy n_0 -> n_2 "
        f"under L {3 * (cL2(n2, n2) - cL2(n0, n2)) / KMS ** 2:.4e} (km/s)^2")
    Lw = {}
    for glab, gal in (('v300', g300), ('cluster', gcl)):
        Mc = mass_excess(gal, lambda Dv: n_L(Dv, n0, n2, nmax), n0)
        Lw[glab] = dict(ratio=Mc / gal.Mph, word=word(Mc / gal.Mph, 0.1))
        out(f"[{f}] (d) L + H, edge n_0, {glab}: M_c/M_ph = {Mc / gal.Mph:.4e} -> {Lw[glab]['word']} (eta 0.1)")
    t['d_L'] = Lw
    t['L_closes'] = bool(all(v['word'] == 'GATHERS' for v in Lw.values()))
    mem = {}
    for glab, gal in (('v300', g300), ('cluster', gcl)):
        Mc = mass_excess(gal, lambda Dv: n_twostage(Dv, n0, n2, nmax, 1e4 * KMS), n0)
        mem[glab] = dict(ratio=Mc / gal.Mph, word=word(Mc / gal.Mph, 0.1))
        out(f"[{f}] T3 member (c_s 1e4 km/s below n_2, H above, edge n_0), {glab}: M_c/M_ph = {Mc / gal.Mph:.4e} -> "
            f"{mem[glab]['word']}")
    t['member'] = mem
    t['member_absent'] = bool(all(v['word'] == 'ABSENT' for v in mem.values()))
    T3[f] = t
RES['T3'] = T3

# ------------------------------------------------------------------ T4 formation under F
T4 = {}
out('\nT4 formation under ASSUMPTION F (mass X M_b inside R3, support needs c_s >= v/sqrt 2)')
for f, a0 in A0.items():
    n2 = n2_of(f)[0]
    for zm in ZMAX:
        nmax = n2 * ((1 + zm) / 3) ** 3
        for v in VS:
            gal = Gal(v * KMS, a0, r_in=R_IN)
            ntr = gal.Mph / (4 * math.pi / 3 * gal.R3 ** 3)
            need = v * KMS / math.sqrt(2)
            if ntr < n2:
                ratio, note = None, 'no cap under H (n_trap < n_2)'
            elif ntr > nmax:
                ratio, note = float('inf'), 'rigid (n_trap > n_max)'
            else:
                ratio, note = C0 * (ntr / n2) ** (1 / 6) / need, ''
            nstar = n2 * (need / C0) ** 6
            rstar = math.sqrt(gal.Mph / (4 * math.pi * gal.R3 * nstar))
            if nstar > nmax:
                rstar_note = 'n_* > n_max: rigid core where n > n_max'
            else:
                rstar_note = ''
            T4[f'{f}|z{zm}|v{v}'] = dict(n_trap=ntr, n_trap_over_n2=ntr / n2, c_cap_kms=(C0 * (ntr / n2) ** (1 / 6) / KMS),
                                         need_kms=need / KMS, ratio=ratio, note=note, r_star_kpc=rstar / KPC,
                                         R3_kpc=gal.R3 / KPC, unsupported_frac=max(0.0, 1 - rstar / gal.R3),
                                         rstar_note=rstar_note)
            if zm == 1100 or v == 80:
                rt = f'{ratio:.4f}' if ratio is not None and ratio != float('inf') else str(ratio)
                out(f"[{f}] z_max {zm} v {v:3d}: n_trap = {ntr:.4e} kg/m^3 = {ntr / n2:.4e} n_2; c_cap(n_trap) = "
                    f"{C0 * (ntr / n2) ** (1 / 6) / KMS:.2f} km/s; v/sqrt2 = {need / KMS:.2f}; ratio {rt} {note}; "
                    f"r_* = {rstar / KPC:.3f} kpc of R3 {gal.R3 / KPC:.2f} (unsupported shell mass fraction "
                    f"{max(0.0, 1 - rstar / gal.R3):.3f}) {rstar_note}")
RES['T4'] = T4
RES['controls'] = ctrl

# ------------------------------------------------------------------ word
ctrl_ok = all(ctrl[k]['ok'] for k in ('K0', 'K0c', 'K1', 'envelope')) and all(v['ok'] for v in ctrl['K0b'].values())
passes, fails = [], []
for f in A0:
    for v in VS:
        if v < 80:
            continue
        k = f'{f}|rin1kpc|z1100|v{v}|ne1'
        (passes if T1[k]['w01'] == 'GATHERS' else fails).append(f'T1 {k}')
        r = T4[f'{f}|z1100|v{v}']['ratio']
        (passes if (r is not None and r < 1) else fails).append(f'T4 {f}|v{v} ratio {r}')
closed = not fails
loophole = all(T3[f]['member_absent'] for f in A0)
if not ctrl_ok:
    W = 'NOT EVALUABLE (a control failed)'
elif closed:
    W = 'BAROTROPIC CLASS CLOSED (conditional on H and F)' + (' + STATIC LOOPHOLE NAMED' if loophole else '')
else:
    W = 'OPEN' + (' + STATIC LOOPHOLE NAMED' if loophole else '')
RES['word'] = dict(word=W, controls_ok=ctrl_ok, passing=passes, failing=fails, loophole_named=loophole,
                   L_closes={f: T3[f]['L_closes'] for f in A0})
out(f"\nControls all pass: {ctrl_ok}")
out(f"Word conditions failing: {fails if fails else 'none'}")
out(f"Loophole member ABSENT on both footings: {loophole}; ASSUMPTION L closes it: "
    + ', '.join(f'{f} {T3[f]["L_closes"]}' for f in A0))
out(f"WORD: {W}")

rc = 0
if MUTATE:
    main = json.load(open(HERE / 'osp1.json'))['T1']
    changed = [k for k in T1 if 'w01' in T1[k] and k in main and 'w01' in main[k]
               and (T1[k]['w01'] != main[k]['w01'] or T1[k]['w1'] != main[k]['w1'])]
    RES['mutate_changed_cells'] = changed
    out(f"MUTATE: {len(changed)} T1 cells changed word vs the main run:")
    for k in changed:
        out(f"  {k}: main {main[k]['w01']}/{main[k]['w1']} -> mutant {T1[k]['w01']}/{T1[k]['w1']}")
    out('MUTATE BITES' if changed else 'MUTATE DOES NOT BITE')
    rc = 1
(HERE / f'osp1{TAG}.out').write_text('\n'.join(LINES) + '\n')
(HERE / f'osp1{TAG}.json').write_text(json.dumps(RES, indent=1, default=lambda o: None))
sys.exit(rc)
