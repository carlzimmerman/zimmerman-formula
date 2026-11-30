#!/usr/bin/env python3
"""NEON09 Q3-D: a local outward force on cleared dust off spherical symmetry, for a Yukawa (Proca / potential) mediator.
Criteria: CRITERIA.md section 3 (T-Q3), A0 item 6.
  nice -n 10 python3 -I -B neon09_disc.py   -> neon09_disc.out / .json
Units G = M_b = r_M = a0 = 1 (K = 4 pi). Miyamoto-Nagai disc, a_MN = 3 kpc, b_MN = 1.5 kpc, log M_b = 10.45, both
footings (r_M differs). The law's field in the QUMOND approximation: g = g_N + g_ph, rho_ph = -div[(nu - 1) g_N]/K,
nu(y) = (1 + sqrt(1 + 4/y))/2. Cleared dust (N_d = 0): f_d = g - eta g_ph^Y.
Written by Claude (Opus) as a follow-up to NEON07 on an opening named in round 3 to Gemini's Neon; not Neon's work.
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import hashlib, json, math, time
from pathlib import Path
import numpy as np
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
T0 = time.time(); LOG = []; RES = {'lane': 'NEON09', 'script': 'neon09_disc.py'}
def out(s=''):
    LOG.append(str(s)); print(s, flush=True)
RES['criteria_sha256'] = hashlib.sha256((HERE / 'CRITERIA.md').read_bytes()).hexdigest()
out('NEON09 Q3-D disc. kappa = 1/2 and 5.41 FITTED. Adopts nothing.')
G = 6.67430e-11; MPC = 3.0856775814913673e22; KPC = MPC / 1e3; MSUN = 1.98847e30
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
RR = json.load(open(ROOT / 'closure_2026_11_21/RRG1_rearrangement_budget/rrg1_budget.json'))['rows']
KU = 4 * np.pi

# ---------------- analytic fields (sympy -> numpy)
x, y, z, a_, b_ = sp.symbols('x y z a b', real=True)
zeta = sp.sqrt(z**2 + b_**2)
PhiN = -1 / sp.sqrt(x**2 + y**2 + (a_ + zeta)**2)
gN = [-sp.diff(PhiN, v) for v in (x, y, z)]
gmag = sp.sqrt(sum(c**2 for c in gN))
nu1 = (sp.sqrt(1 + 4 / gmag) - 1) / 2                    # nu - 1
Fv = [nu1 * c for c in gN]
divF = sum(sp.diff(Fv[i], v) for i, v in enumerate((x, y, z)))
rho_ph = -divF / KU
rho_b = sum(sp.diff(PhiN, v, 2) for v in (x, y, z)) / KU
f_rhoph = sp.lambdify((x, y, z, a_, b_), rho_ph, 'numpy')
f_rhob = sp.lambdify((x, y, z, a_, b_), rho_b, 'numpy')
f_gN = sp.lambdify((x, y, z, a_, b_), gN, 'numpy')

def grid_density(fun, N, L, a, b, rcut):
    h = L / N
    c = -L / 2 + (np.arange(N) + 0.5) * h
    sub = (np.array([-1, 0, 1]) / 3.0) * h
    rho = np.zeros((N, N, N))
    Y, Z = np.meshgrid(c, c, indexing='ij')
    for i in range(N):
        acc = np.zeros((N, N))
        for dx in sub:
            for dy in sub:
                for dz in sub:
                    acc += fun(c[i] + dx, Y + dy, Z + dz, a, b)
        rho[i] = acc / 27.0
    X3, Y3, Z3 = np.meshgrid(c, c, c, indexing='ij')
    rho[np.sqrt(X3**2 + Y3**2 + Z3**2) > rcut] = 0.0
    return rho, c, h

def potential(rho, h, m):
    N = rho.shape[0]; P = 2 * N
    idx = np.arange(P); d = h * np.minimum(idx, P - idx)
    DX, DY, DZ = np.meshgrid(d, d, d, indexing='ij')
    s = np.sqrt(DX**2 + DY**2 + DZ**2)
    with np.errstate(divide='ignore'):
        ker = np.where(s > 0, np.exp(-m * s) / s, 0.0)
    ker[0, 0, 0] = 2.3800772 / h                      # cell average of 1/s over a cube of side h
    del DX, DY, DZ, s
    pad = np.zeros((P, P, P)); pad[:N, :N, :N] = rho
    phi = np.fft.irfftn(np.fft.rfftn(pad) * np.fft.rfftn(ker), s=(P, P, P))[:N, :N, :N]
    return -(KU / (4 * np.pi)) * phi * h**3               # attractive: Phi = -(K/4 pi) sum rho G h^3

def field(phi, h):
    gs = []
    for ax in range(3):
        f2 = np.roll(phi, -2, ax); f1 = np.roll(phi, -1, ax); b1 = np.roll(phi, 1, ax); b2 = np.roll(phi, 2, ax)
        gs.append(-(-f2 + 8 * f1 - 8 * b1 + b2) / (12 * h))   # g = -grad Phi (edges invalid; not used)
    return np.stack(gs)

def plummer_check(N, L, bP, m, rcut):
    h = L / N
    c = -L / 2 + (np.arange(N) + 0.5) * h
    X3, Y3, Z3 = np.meshgrid(c, c, c, indexing='ij')
    r3 = np.sqrt(X3**2 + Y3**2 + Z3**2)
    # cell-averaged Plummer density by 3^3 sub-points
    rho = np.zeros_like(r3)
    for dx in (np.array([-1, 0, 1]) / 3.0) * h:
        for dy in (np.array([-1, 0, 1]) / 3.0) * h:
            for dz in (np.array([-1, 0, 1]) / 3.0) * h:
                rr = np.sqrt((X3 + dx)**2 + (Y3 + dy)**2 + (Z3 + dz)**2)
                rho += 3 / (4 * np.pi * bP**3) * (1 + rr**2 / bP**2)**(-2.5)
    rho /= 27.0; rho[r3 > rcut] = 0.0
    g = field(potential(rho, h, m), h)
    res = []
    se = np.logspace(-4, math.log10(rcut), 40001); sm = np.sqrt(se[1:] * se[:-1])
    dM = 3 / (4 * np.pi * bP**3) * (1 + sm**2 / bP**2)**(-2.5) * 4 * np.pi * sm**2 * np.diff(se)
    for rq in (0.5, 1.0, 2.0):
        inner = sm < rq
        sI = sm[inner]; sO = sm[~inner]
        fI = dM[inner] * (np.exp(m * (sI - rq)) - np.exp(-m * (sI + rq))) / (2 * m * sI) * (1 + m * rq) / rq**2
        eA = np.exp(m * (rq - sO)); eB = np.exp(-m * (rq + sO))
        fO = -dM[~inner] / sO * (m * rq * (eA + eB) / 2 - (eA - eB) / 2) / (m * rq**2)
        exact = (KU / (4 * np.pi)) * (fI.sum() + fO.sum())    # inward magnitude
        # grid: the point on the +x axis nearest rq (cell centres), radial inward component interpolated linearly
        j0 = N // 2
        xs = c[j0:]
        gin = -(g[0, j0:, j0, j0] * xs + g[1, j0:, j0, j0] * c[j0] + g[2, j0:, j0, j0] * c[j0]) / np.sqrt(xs**2 + 2 * c[j0]**2)
        rq_grid = np.sqrt(xs**2 + 2 * c[j0]**2)
        val = float(np.interp(rq, rq_grid, gin))
        res.append(dict(r=rq, exact=float(exact), grid=val, rel=float(abs(val / exact - 1))))
    return res

RUN = {}
for N in (128, 96):
    for f in ('canonical', 'alt'):
        tag = f'{f}|N{N}'
        rMk = math.sqrt(G * 10**10.45 * MSUN / A0[f]) / KPC
        R3 = RR[f'{f}|z0.0|k3|10.45']['R_k_kpc']
        a, b = 3.0 / rMk, 1.5 / rMk
        L = 16.0; rcut = 7.5
        t1 = time.time()
        rph, c, h = grid_density(f_rhoph, N, L, a, b, rcut)
        rb, _, _ = grid_density(f_rhob, N, L, a, b, rcut)
        X3, Y3, Z3 = np.meshgrid(c, c, c, indexing='ij')
        r3 = np.sqrt(X3**2 + Y3**2 + Z3**2)
        ev = (r3 >= 2 * h) & (r3 <= 4.0)
        gNa = np.stack(f_gN(X3, Y3, Z3, a, b))
        # KA7a: Newtonian FFT field of the gridded baryons vs analytic g_N
        gb = field(potential(rb, h, 0.0), h)
        relb = np.sqrt(((gb - gNa)**2).sum(0))[ev] / np.sqrt((gNa**2).sum(0))[ev]
        ka7a = float(relb.max())
        del gb, rb
        gph = field(potential(rph, h, 0.0), h)
        g = gNa + gph
        g2 = (g**2).sum(0)
        xh = np.stack([X3, Y3, Z3]) / np.maximum(r3, 1e-30)
        row = dict(r_M_kpc=rMk, R3_kpc=R3, a_MN_rM=a, b_MN_rM=b, h_rM=h, KA7a_max_rel_err=ka7a,
                   phantom_mass_in_box=float(rph.sum() * h**3), phantom_negative_fraction=float((rph < 0).mean()),
                   min_rho_ph=float(rph.min()))
        cosgg = ((g * gNa).sum(0) / np.sqrt(g2 * (gNa**2).sum(0)))[ev]
        row['min_cos_g_gN'] = float(cosgg.min())
        row['g_outward_points'] = int(((g * xh).sum(0)[ev] > 0).sum())
        ms = {'m=0': 0.0, 'm=1/R3': rMk / R3, 'm=3/R3': 3 * rMk / R3, 'm=1/rM': 1.0, 'm=3/rM': 3.0}
        res_m = {}
        for lab, m in ms.items():
            gY = gph if m == 0 else field(potential(rph, h, m), h)
            dotY = (g * gY).sum(0)[ev]
            pos = dotY > 0
            eta1 = np.where(pos, g2[ev] / np.where(pos, dotY, 1), np.inf)
            gYx = (gY * xh).sum(0)[ev]; gx = (g * xh).sum(0)[ev]
            neg = (gYx < 0) & (gx < 0)
            eta2 = np.where(neg, gx / np.where(neg, gYx, 1), np.inf)
            i1 = int(np.argmin(eta1)); i2 = int(np.argmin(eta2))
            pts = np.stack([X3[ev], Y3[ev], Z3[ev]], 1)
            res_m[lab] = dict(m_rM=m, min_eta_crit_O1=float(eta1[i1]), at_O1=[float(v) for v in pts[i1]],
                              min_eta_crit_O2=float(eta2[i2]), at_O2=[float(v) for v in pts[i2]],
                              O1_for_some_eta_below_1=bool(eta1[i1] < 1), O2_for_some_eta_below_1=bool(eta2[i2] < 1))
            if m != 0:
                del gY
        row['by_m'] = res_m
        # KA7b: Plummer Yukawa check (b = 0.5 r_M, m = 1 r_M^-1)
        if N == 128 and f == 'canonical':
            row['KA7b_plummer'] = plummer_check(N, L, 0.5, 1.0, rcut)
        row['seconds'] = time.time() - t1
        RUN[tag] = row
        out(f"[{tag}] r_M {rMk:.4f} kpc, a_MN {a:.4f}, b_MN {b:.4f} r_M, h {h:.4f} r_M; KA7a max rel err {ka7a:.4f}; "
            f"phantom mass in box {row['phantom_mass_in_box']:.3f} M_b; negative phantom cells {row['phantom_negative_fraction']:.4f} (min {row['min_rho_ph']:.3e}); "
            f"min cos(g, g_N) {row['min_cos_g_gN']:.5f}; points with outward total g {row['g_outward_points']}")
        for lab, v in res_m.items():
            out(f"[{tag}]   {lab} (m r_M = {v['m_rM']:.4f}): min eta_crit O1 {v['min_eta_crit_O1']:.4f} at {np.round(v['at_O1'], 3).tolist()}; "
                f"O2 {v['min_eta_crit_O2']:.4f} at {np.round(v['at_O2'], 3).tolist()}")
        if 'KA7b_plummer' in row:
            out(f"[{tag}] KA7b Plummer Yukawa (m r_M = 1): " + '; '.join(f"r {d['r']}: exact {d['exact']:.5f} grid {d['grid']:.5f} rel {d['rel']:.4f}" for d in row['KA7b_plummer']))
        out(f"[{tag}] {row['seconds']:.0f} s")
        del rph, gph, g, gNa, X3, Y3, Z3, r3, xh
RES['runs'] = RUN
ka7 = all(RUN[f'{f}|N128']['KA7a_max_rel_err'] <= 0.03 for f in ('canonical', 'alt')) and all(d['rel'] <= 0.03 for d in RUN['canonical|N128']['KA7b_plummer'])
RES['KA7_pass'] = bool(ka7)
words = {}
for f in ('canonical', 'alt'):
    r = RUN[f'{f}|N128']['by_m']
    hit = [lab for lab, v in r.items() if v['O1_for_some_eta_below_1']]
    words[f] = ('NOT EVALUABLE (KA7 failed)' if not ka7 else
                (f'LOCAL OUTWARD FORCE POSSIBLE (CANDIDATE): ' + ', '.join(f"{lab} for eta in ({r[lab]['min_eta_crit_O1']:.3f}, 1)" for lab in hit)) if hit
                else 'NO LOCAL OUTWARD FORCE IN THE TESTED CONFIGURATIONS')
RES['word_Q3D'] = words
out(f"KA7 pass: {ka7}")
out(f"Q3-D words (O1, N = 128): {json.dumps(words, indent=1)}")
RES['runtime_s'] = time.time() - T0
out(f"runtime {RES['runtime_s']:.0f} s")
(HERE / 'neon09_disc.out').write_text('\n'.join(LOG) + '\n')
(HERE / 'neon09_disc.json').write_text(json.dumps(RES, indent=1))
