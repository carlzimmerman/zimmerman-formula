"""DBI1 T2: record well depths against the DBI depth bound of T1 (DBI1.lean, depth_bound).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41, L* FITTED.
Usage: python3 -B dbi1.py [MUTATE]   (MUTATE: c_F x 100; every well must read HOLDS; exit 1)."""
import hashlib, json, math, sys, resource
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
MUTATE = len(sys.argv) > 1 and sys.argv[1] == 'MUTATE'
TAG = '_num_MUTATE' if MUTATE else ''
LINES = []
def out(s=''):
    print(s); LINES.append(s)

G = 6.67430e-11; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; KMS = 1e3
A0 = {'canonical': 9.3603e-11, 'alt': 1.1312e-10}
X = 5.41                                        # FITTED
C_F = 13.0 * KMS * (100.0 if MUTATE else 1.0)   # record forest cap (FLH1 FROZEN_CRITERIA.md:52)
R_PRIMARY = 27.0                                # ASSUMPTION E: edge = today's mean, n_F = z 2 mean
R_BESIDE = 27.0 / 1.1 ** 3                      # KiDS low edge z = 0.1
ROWS = {'KiDS': {'canonical': 1.00, 'alt': 0.765}, 'SPARC': {'canonical': 7.08, 'alt': 5.62}}  # MK1 via OSP2 T1
VS = [30, 50, 80, 120, 190, 300]
KIDS_BINS = [9.4, 10.45, 10.7, 10.9]           # CODEX mixed_clock RESULT.md table (log10 M_b / Msun)
INPUTS = ['closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json',
          'closure_2026_12_02/CODEX_rule6_dynamics/mixed_clock/results.json',
          'closure_2026_12_10/DBI1_saturating_cold_wall/FROZEN_CRITERIA.md']
sha = {p: hashlib.sha256((REPO / p).read_bytes()).hexdigest() for p in INPUTS}
KD1 = json.load(open(REPO / INPUTS[0]))['footings']
COD = json.load(open(REPO / INPUTS[1]))['footings']
RES = {'lane': 'DBI1', 'mutate': MUTATE, 'sha256': sha, 'c_F_kms': C_F / KMS,
       'header': "Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. "
                 "kappa = 1/2, 5.41 and L* FITTED."}
out('DBI1 ' + RES['header'] + (' MUTATE run (c_F x 100).' if MUTATE else ''))
for p, h in sha.items(): out(f'sha256 {p} {h}')

def bound(R, cF=C_F):                       # T1: c_F^2 (R^2 - 1)/2, in (km/s)^2
    return (cF / KMS) ** 2 * (R * R - 1) / 2

s = lambda w: w / np.sqrt(1 + w * w)
def ds(a, b):   # s(a) - s(b) without cancellation: (a^2 - b^2)/[sqrt(1+a^2) sqrt(1+b^2)(a sqrt(1+b^2) + b sqrt(1+a^2))]
    A, B = np.sqrt(1 + a * a), np.sqrt(1 + b * b)
    return (a - b) * (a + b) / (A * B * (a * B + b * A))

# ---- T1 grid check, record exact form, cap saturated: c^2 eps = c_F^2 (1+eps s_F)(1+w_F^2)^(3/2)/w_F
rng = np.random.default_rng(20261210)
N = 100000
eps = 10 ** rng.uniform(-8, 2, N); wF = 10 ** rng.uniform(-3, 4, N); R = 10 ** rng.uniform(np.log10(1.01), 3, N)
we = wF / R
c2eps = (1 + eps * s(wF)) * (1 + wF ** 2) ** 1.5 / wF          # in units of c_F^2
depth = c2eps / eps * np.log1p(eps * ds(wF, we) / (1 + eps * s(we)))
ratio = depth / ((R * R - 1) / 2)
i = int(np.argmax(ratio))
RES['T1_grid'] = dict(n=N, max_ratio=float(ratio.max()), at=dict(eps=float(eps[i]), wF=float(wF[i]), R=float(R[i])),
                      ok=bool(ratio.max() < 1))
out(f'T1 grid (record exact form, cap saturated, {N} points): max depth/bound = {ratio.max():.10f} at eps {eps[i]:.3e}, '
    f'w_F {wF[i]:.3e}, R {R[i]:.3f} -> ' + ('OK (< 1)' if ratio.max() < 1 else 'VIOLATED'))
out(f'T1 bound: B(27) = {bound(27):.1f} (km/s)^2 = ({math.sqrt(bound(27)):.1f} km/s)^2; '
    f'B(20.29) = {bound(R_BESIDE):.1f} = ({math.sqrt(bound(R_BESIDE)):.1f} km/s)^2')

# ---- B2's own pair: rho_* = 2 rho_c0 -> u_F = 13.5, u_e = 0.5
uF, ue = 13.5, 0.5
b2 = (1 + uF ** 2) * (1 - s(ue) / s(uF))                         # eps -> 0 form, units c_F^2
eg = 10 ** np.linspace(-8, 4, 2001)
ex = ((1 + eg * s(uF)) * (1 + uF ** 2) ** 1.5 / uF) / eg * np.log1p(eg * ds(uF, ue) / (1 + eg * s(ue)))
RES['B2_pair'] = dict(u_F=uF, u_e=ue, depth_eps0_cF2=float(b2), depth_eps0_kms2=float(b2 * (C_F / KMS) ** 2),
                      depth_exact_max_over_eps_cF2=float(ex.max()), depth_exact_max_kms2=float(ex.max() * (C_F / KMS) ** 2))
out(f'B2 own pair (rho_* = 2 rho_c0): held depth before n_F, eps -> 0: {b2:.2f} c_F^2 = {b2 * (C_F / KMS) ** 2:.0f} '
    f'(km/s)^2 = ({math.sqrt(b2) * C_F / KMS:.1f} km/s)^2; record exact form, max over eps 1e-8..1e4: {ex.max():.2f} c_F^2 '
    f'= ({math.sqrt(ex.max()) * C_F / KMS:.1f} km/s)^2')

# ---- footings
class Gal:  # OSP1 osp1.py:65-81 (flat curve to R3, harmonic core inside r_in = 1 kpc)
    def __init__(s_, v, a0):
        s_.v = v; s_.R3 = (1 + X) * v ** 2 / a0; s_.L = math.log(s_.R3 / KPC)
    def Dmax(s_): return s_.v ** 2 * (s_.L + 0.5)

RES['footings'] = {}
anycross = False
for f in ['canonical', 'alt']:
    od = KD1[f]['setting']['omega_d']
    rho0 = od * 3 * (1e5 / MPC) ** 2 / (8 * math.pi * G); nF = 27 * rho0
    muF = math.sqrt(4 * math.pi * G * nF) / C_F * MPC
    need = {k: math.sqrt(4 * math.pi * G * nF) / (v / MPC) / KMS for k, v in
            [('KiDS', ROWS['KiDS'][f]), ('SPARC', ROWS['SPARC'][f])]}
    out(f'\n[{f}] K0: n_F = n_2 = {nF:.5e} kg/m^3 (OSP1 6.1335e-26 / 6.1329e-26); mu(n_F) at c_F = {muF:.3f} per Mpc '
        f'(record 17.0); the well rows need c_s(n_F) >= {need["KiDS"]:.1f} km/s (KiDS, mu <= {ROWS["KiDS"][f]}) and '
        f'>= {need["SPARC"]:.1f} km/s (SPARC, mu <= {ROWS["SPARC"][f]}) against c_s(n_F) <= {C_F / KMS:g} km/s')
    wells = []
    drops = COD[f]['KR1_D0']['EW2_host_potential_drops_km2_s2_in_bin_order']
    for lm, D in zip(KIDS_BINS, drops):
        wells.append(('KiDS', f'EW2 host log M_b {lm}', D))
    for v in VS:
        g = Gal(v * KMS, A0[f])
        if g.R3 > KPC:
            wells.append(('SPARC', f'OSP1 flat curve v {v} km/s', g.Dmax() / KMS ** 2))
    rows = []
    for row, lab, D in wells:
        w27 = 'CROSSES' if D >= bound(27) else 'HOLDS'
        w20 = 'CROSSES' if D >= bound(R_BESIDE) else 'HOLDS'
        Rn = math.sqrt(1 + 2 * D / (C_F / KMS) ** 2)
        rows.append(dict(row=row, well=lab, D_kms2=D, word_R27=w27, word_R20=w20, R_need=Rn, edge_need_over_n0=27 / Rn))
        anycross |= (w27 == 'CROSSES')
        out(f'[{f}] {row:5s} {lab:28s} D = {D:11.1f} (km/s)^2: R 27 {w27:7s} | R 20.3 {w20:7s} | rescue needs edge '
            f'<= {27 / Rn:.3f} x today\'s mean cold density (R_need {Rn:.1f})')
    RES['footings'][f] = dict(n_F=nF, rho_c0=rho0, mu_F=muF, cs_need_kms=need, B27=bound(27), B20=bound(R_BESIDE),
                              wells=rows)

# ---- K1 planted
k1 = 'HOLDS' if 0.5 * bound(27) < bound(27) else 'CROSSES'
out(f'\nK1 planted well D = 0.5 B(27): {k1} (must read HOLDS)')
word1 = 'COVERED BY OSP1/OSP2' if (RES['T1_grid']['ok'] and anycross) else 'EVADES'
overall = ('EXCLUDED (rows: the KiDS host-well and SPARC well rows that read CROSSES, against the forest cap; '
           'conditional on E and OSP2\'s well reading)') if word1.startswith('COVERED') else 'step 2 (FROZEN_CRITERIA_A1)'
RES.update(K1=k1, step1_word=word1, overall=overall,
           gates={g: 'NOT EVALUABLE (lane stopped at step 1)' for g in ['BBN', 'CMB', 'forest', 'G11a', 'G13a',
                                                                       'spiral collapse']} if word1.startswith('COVERED') else None)
out(f'STEP 1 WORD: {word1}')
out(f'OVERALL: {overall}')
RES['peak_rss_MB'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6
out(f'peak RSS {RES["peak_rss_MB"]:.0f} MB')
json.dump(RES, open(HERE / f'dbi1{TAG}.json', 'w'), indent=1)
open(HERE / f'dbi1{TAG}.out', 'w').write('\n'.join(LINES) + '\n')
if MUTATE:
    flipped = word1 == 'EVADES'
    print('MUTATE', 'BITES (word flipped to EVADES)' if flipped else 'DID NOT BITE'); raise SystemExit(1)
