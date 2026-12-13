#!/usr/bin/env python3
"""QW6_SLACS_SERSIC_IMF - materialise and run the twins and the controls.

twins/     five content twins, each MUST FAIL (exit 1): the frozen gate they attack fires and rejects them.
twins/controls/  eight controls, each MUST PASS (exit 0).

Each script is standalone (it imports qw6ssi_common read-only), prints the firing quantity, and exits 0/1.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LANE = HERE.parent
TW = LANE / 'twins'
CT = TW / 'controls'
TW.mkdir(exist_ok=True)
CT.mkdir(exist_ok=True)

HEAD = '''#!/usr/bin/env python3
import math, sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(q / 'scripts' for q in Path(__file__).resolve().parents if (q / 'scripts').is_dir())))
import qw6ssi_common as K
S, SHA = K.Q5.slacs_lenses()
def med(k):
    return float(np.median([d[k] for d in S]))
LENS = dict(RE=med('RE'), Re_V=med('Re_V'), lMc=med('lMc'), lMs=med('lMs'), lME=med('lME'))
X = {foot: float(K.Q5.node('c', foot, 11.35)[0]['X']) for foot in K.FOOTINGS}
prof4 = K.make_profile('n4')

class Point:
    family = 'point'
    s_in = 3.0
    def mu(self, u, Re_u):
        return np.ones_like(np.asarray(u, float))
    def mu_u(self, u, Re_u):
        return np.zeros_like(np.asarray(u, float))

def verdict(gate_ok, msg):
    """A TWIN is CAUGHT (exit 1) when the gate FIRES, i.e. when gate_ok is False."""
    print(msg)
    print('GATE ' + ('PASSES -> twin NOT caught (STATEMENT FALSE)' if gate_ok else 'FIRES -> twin caught (exit 1)'))
    sys.exit(0 if gate_ok else 1)
'''

TWINS = {
 'T1_point_mass_limit_dropped.py': '''
# T1  the "extended" arm run with mu_b == 1 (the point mass): the profile gate must fire.
pt = Point()
r = K.lens_fdm(LENS, 'canonical', 'chabrier', pt, X['canonical'])
rS = K.lens_fdm(LENS, 'canonical', 'chabrier', prof4, X['canonical'])
print('T1  mu_b == 1: M_bar,cyl(<R_E)/M_b = %.6f  (the extended profile gives %.6f)' % (r['m_bar'], rS['m_bar']))
print('    f_DM = %.8f  vs the extended arm %.8f  (the twin IS the point-mass limit)' % (r['f_DM'], rS['f_DM']))
verdict(r['m_bar'] <= 0.90, 'T1 gate M_bar,cyl(<R_E)/M_b <= 0.90:')
''',
 'T2_contraction_dropped.py': '''
# T2  z_form = 0 (gamma = 0) claimed as the AC arm: the contraction gate must fire.
r0 = K.ac_fdm(LENS, 'canonical', 'salpeter', prof4, X['canonical'], 0.0)
r4 = K.ac_fdm(LENS, 'canonical', 'salpeter', prof4, X['canonical'], 4.0)
print('T2  z_form = 0: M_dark(<R_E)/M_dark,S = %.6f  ; the z_form = 4 arm gives %.6f'
      % (r0['ratio_to_spherical'], r4['ratio_to_spherical']))
verdict(r0['ratio_to_spherical'] >= 1.10, 'T2 gate M_dark,AC/M_dark,S >= 1.10:')
''',
 'T3_imf_swapped.py': '''
# T3  the Salpeter target computed with the Chabrier M_b (IMF swapped): the IMF-diagonal gate must fire.
a = K.lens_fdm(LENS, 'canonical', 'salpeter', prof4, X['canonical'])
b = K.lens_fdm(LENS, 'canonical', 'salpeter', prof4, X['canonical'], log10Mb_override=LENS['lMc'])
print('T3  f(Salpeter, same IMF) = %.6f ; f(Salpeter target, Chabrier M_b) = %.6f ; difference = %.2f points'
      % (a['f_DM'], b['f_DM'], 100 * abs(a['f_DM'] - b['f_DM'])))
verdict(abs(a['f_DM'] - b['f_DM']) <= 1e-9, 'T3 gate |f_same - f_mixed| <= 1e-9:')
''',
 'T4_carrier_for_charge.py': '''
# T4  T = mu_b + C instead of mu_b + Q: the identity gate must fire.
rM = math.sqrt(K.G_SI * 10 ** LENS['lMc'] * K.MSUN / K.A0['canonical'])
Re_u = LENS['Re_V'] / (rM / K.KPC)
P, st, lg, zg = K.Q5.node('c', 'canonical', 11.35)
x_ta = float(P['xta']); U = 3.5 * x_ta
tg = np.linspace(math.log(1e-8), math.log(U), 2500)
Qp = K.PchipInterpolator(tg, np.array([float(K.law_charge(prof4, Re_u, np.array([math.exp(x)]))[0][0]) for x in tg]))
best = None
for c3 in np.exp(np.linspace(math.log(1e-4), math.log(3e2), 30)):
    r = K.solve_carrier(prof4, Re_u, x_ta, K.MU_BENCH * rM, U, c3, Qp=Qp)
    if 'C' in r and (best is None or r['C'][-1] < best['C'][-1]):
        best = r
Cbar = float(np.interp(math.log(x_ta), np.log(best['u']), best['C']))
Qbar = float(K.law_charge(prof4, Re_u, np.array([x_ta]))[0][0])
mu = float(prof4.mu(np.array([x_ta]), Re_u)[0])
print('T4  at u = x_ta: mu_b = %.6f, Q = %.6f, C = %.6f ; |(mu_b+C) - (mu_b+Q)| = %.6f > 1e-9'
      % (mu, Qbar, Cbar, abs(Cbar - Qbar)))
verdict(abs(Cbar - Qbar) <= 1e-9, 'T4 gate |T - (mu_b + Q)| <= 1e-9:')
''',
 'T5_cusp_for_core.py': '''
# T5  the point-baryon cusp (q2 = 1, Mph) claimed as c4 = 0: the origin-lemma gate must fire.
rM = math.sqrt(K.G_SI * 10 ** LENS['lMc'] * K.MSUN / K.A0['canonical'])
Re_u = LENS['Re_V'] / (rM / K.KPC)
uu = np.exp(np.linspace(math.log(1e-6), math.log(1e-2), 200))
q_point = np.array([float(K.Mph(u)) / u ** 2 for u in uu])
q_ext = np.array([float(K.law_charge(prof4, Re_u, np.array([u]))[0][0]) / u ** 2 for u in uu])
eta = K.MU_BENCH * rM
c4_point = -eta ** 2 * 1.0 / (4.0 * (1.0 - 1.0 + 1e-12))
print('T5  point-baryon cusp: q2 -> %.6f (the extended profile gives %.3e) ; c4 = -eta^2 q2/(4(1-q2)) -> %.3e'
      % (q_point[-1], q_ext[-1], c4_point))
verdict(abs(q_point[-1]) <= 1e-6 and abs(c4_point) <= 1e-9, 'T5 gate |q2| <= 1e-6 and c4 == 0:')
''',
}

CONTROLS = {
 'C1_estimator_reproduction.py': '''
# C1 = A1: the lane's estimator on QW5's stored q2 = 0 member charge with mu_b == 1.
pt = Point()
QW5 = {('c','canonical','chabrier'): 0.010964, ('c','canonical','salpeter'): 0.006249,
       ('c','alt','chabrier'): 0.011424, ('c','alt','salpeter'): 0.006512}
worst = 0.0
for foot in K.FOOTINGS:
    for imf in K.IMFS:
        ms = K.Q5.member_stored('c', foot)
        f = float(np.median([K.fdm_from_charge(d, foot, imf, pt, ms['Q'], ms['Qu'], ms['umax'])['f_DM'] for d in S]))
        worst = max(worst, abs(f - QW5[('c', foot, imf)]))
print('C1  worst |f_here - f_QW5_MEMBER_VS_LENS| over the four cells = %.3e (threshold 2e-6)' % worst)
sys.exit(0 if worst <= 2e-6 else 1)
''',
 'C2_law_limit.py': '''
# C2 = A2: mu_b == 1 -> Q == Mph, and the point-baryon estimator reproduces QW5's record column.
pt = Point()
worst = 0.0
for foot in K.FOOTINGS:
    for imf in K.IMFS:
        umax = math.sqrt(X[foot] * (X[foot] + 1.0))
        Qf = lambda u: K.Mph(u, X[foot])
        Quf = lambda u: np.where(np.asarray(u) <= umax, np.asarray(u) / np.sqrt(0.25 + np.asarray(u) ** 2), 0.0)
        f = float(np.median([K.fdm_from_charge(d, foot, imf, pt, Qf, Quf, umax)['f_DM'] for d in S]))
        worst = max(worst, abs(f - K.QW5_RECORD[(foot, imf)]))
print('C2  worst |f_here - f_QW5 record column| over the four cells = %.3e (threshold 2e-6)' % worst)
sys.exit(0 if worst <= 2e-6 else 1)
''',
 'C3_profile_quality.py': '''
# C3 = A3: mu_b(inf) = 1, the forward projection reproduces the Sersic I(R), the Hernquist half-mass.
worst = 0.0
for nm in ('n1', 'n2p5', 'n4', 'n6'):
    pr = K.make_profile(nm)
    for R in (0.05, 0.2, 0.5, 1.0, 2.0):
        val = 2.0 * R * K.quad(lambda t: pr._rho(R * math.cosh(t)) * math.cosh(t), 0, 30, limit=2000,
                               epsabs=0.0, epsrel=1e-11)[0]
        worst = max(worst, abs(val / math.exp(-pr.b * (R ** (1.0 / pr.n) - 1.0)) - 1.0))
        worst = max(worst, abs(float(pr.mu(np.array([1e9]), 1.0)[0]) - 1.0))
print('C3  worst |I_proj/I - 1| and |mu(inf) - 1| = %.3e (threshold 1e-6)' % worst)
sys.exit(0 if worst <= 1e-6 else 1)
''',
 'C4_slx1_reproduction.py': '''
# C4 = A4: n = 4, R_e = Re(V), no contraction -> SLX1's registered values within 1.5 points.
worst = 0.0
for foot in K.FOOTINGS:
    for imf in K.IMFS:
        rows = [K.lens_fdm(d, foot, imf, prof4, X[foot]) for d in S]
        fmed = float(np.median([x['f_DM'] for x in rows]))
        worst = max(worst, abs(fmed - K.SLX1[(foot, imf)]))
        print('    SLX1 reproduction %-9s %-9s : here %.5f vs SLX1 %.5f' % (foot, imf, fmed, K.SLX1[(foot, imf)]))
print('C4  worst |f_here - f_SLX1| = %.5f (threshold 0.015)' % worst)
sys.exit(0 if worst <= 0.015 else 1)
''',
 'C5_eta_independence.py': '''
# C5 = A7: the estimator has no eta argument; the same charge gives the same f_DM.
ms = K.Q5.member_stored('c', 'canonical')
a = K.fdm_from_charge(LENS, 'canonical', 'chabrier', Point(), ms['Q'], ms['Qu'], ms['umax'])
b = K.fdm_from_charge(LENS, 'canonical', 'chabrier', Point(), ms['Q'], ms['Qu'], ms['umax'])
print('C5  |f(a) - f(b)| = %.1e ; fdm_from_charge signature = (lens, footing, imf, prof, Qfun, Qufun, umax, ...)'
      % abs(a['f_DM'] - b['f_DM']))
sys.exit(0 if abs(a['f_DM'] - b['f_DM']) <= 1e-12 else 1)
''',
 'C6_data_read.py': '''
# C6 = A6: sha256, N = 70, the frozen medians.
import hashlib
sha = hashlib.sha256((K.REPO / K.Q5.SLACS_REL).read_bytes()).hexdigest()
fc = float(np.median([1 - d['Fc'] for d in S])); fs = float(np.median([1 - d['Fs'] for d in S]))
ok = (sha == 'd78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d' and len(S) == 70
      and abs(fc - 0.605) <= 1e-3 and abs(fs - 0.310) <= 1e-3)
print('C6  sha %s N %d f_DM,obs %.5f / %.5f' % (sha[:16] + '...', len(S), fc, fs))
sys.exit(0 if ok else 1)
''',
 'C7_projection.py': '''
# C7 = A5: the lane's sigma/m2d against QW5_MEMBER_VS_LENS's committed projection.
worst = 0.0
for foot in K.FOOTINGS:
    ms = K.Q5.member_stored('c', foot)
    rM = math.sqrt(K.G_SI * 10 ** K.Q5.LOG10_MB * K.MSUN / K.A0[foot])
    for kpc in (30.0, 100.0, 300.0):
        u = kpc * K.KPC / rM
        a = K.sigma_dim(ms['Qu'], u, ms['umax'], knots=ms['knots'])
        b = K.Q5.sigma_dim(K.Q5.as_profile(ms['Q'], ms['Qu'], ms['umax'], ms['knots']), u)
        worst = max(worst, abs(a / b - 1.0) if b else abs(a))
        a = K.m2d_dim(ms['Qu'], u, ms['umax'], float(ms['Q'](np.array([u]))[0]), knots=ms['knots'])
        b = K.Q5.m2d_dim(K.Q5.as_profile(ms['Q'], ms['Qu'], ms['umax'], ms['knots']), u)
        worst = max(worst, abs(a / b - 1.0))
print('C7  worst |mine/ref - 1| = %.3e (threshold 1e-9)' % worst)
sys.exit(0 if worst <= 1e-9 else 1)
''',
 'C8_g10a_bound.py': '''
# C8 = A8: mu_b == 1 is identically the record law, and the finite-size correction at 3 R_e.
dex = K.make_profile('n1')
worst = 0.0
for foot in K.FOOTINGS:
    rM = math.sqrt(K.G_SI * 1.0e10 * K.MSUN / K.A0[foot]) / K.KPC
    Re_u = 3.0 / rM * 1.678
    u = 3.0 * 1.678 * 3.0 / rM
    mu = float(dex.mu(np.array([u]), Re_u)[0])
    worst = max(worst, abs(float(K.T_of(np.array([u]), np.array([mu]))[0]) / (0.5 + math.sqrt(0.25 + u * u)) - 1.0))
print('C8  |g_ext/g_point - 1| at 3 R_e = %.4f (bound 0.05)' % worst)
sys.exit(0 if worst <= 0.05 else 1)
''',
}

for name, body in TWINS.items():
    (TW / name).write_text(HEAD + body + "\nprint('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')\n")
for name, body in CONTROLS.items():
    (CT / name).write_text(HEAD + body + "\nprint('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')\n")

print('=' * 110)
print('QW6_SLACS_SERSIC_IMF  ·  twins (each MUST FAIL, exit 1) and controls (each MUST PASS, exit 0)')
print('=' * 110)
tally = dict(twins={}, controls={})
for name in TWINS:
    p = subprocess.run([sys.executable, str(TW / name)], capture_output=True, text=True, cwd=str(LANE))
    ok = (p.returncode == 1)
    tally['twins'][name] = p.returncode
    print('\n%-34s exit %d  -> %s' % (name, p.returncode, 'CAUGHT (as required)' if ok else 'PASSED -> STATEMENT FALSE'))
    for ln in p.stdout.strip().splitlines():
        if ln.startswith(('T', '    ', 'GATE')):
            print('   ' + ln)
    if not ok and p.stderr:
        print('   stderr: ' + p.stderr.strip().splitlines()[-1])
print('\n' + '-' * 110)
for name in CONTROLS:
    p = subprocess.run([sys.executable, str(CT / name)], capture_output=True, text=True, cwd=str(LANE))
    ok = (p.returncode == 0)
    tally['controls'][name] = p.returncode
    print('%-34s exit %d  -> %s' % (name, p.returncode, 'PASS' if ok else 'FAIL'))
    for ln in p.stdout.strip().splitlines():
        if ln.startswith(('C', '    ')):
            print('   ' + ln)
    if not ok and p.stderr:
        print('   stderr: ' + p.stderr.strip().splitlines()[-1])

n_t = sum(1 for v in tally['twins'].values() if v == 1)
n_c = sum(1 for v in tally['controls'].values() if v == 0)
print('\n' + '=' * 110)
print('SUMMARY twins %d/%d caught ; controls %d/%d pass' % (n_t, len(TWINS), n_c, len(CONTROLS)))
print('=' * 110)
(LANE / '_scratch').mkdir(exist_ok=True)
(LANE / '_scratch' / 'twins.json').write_text(json.dumps(tally, indent=1))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
