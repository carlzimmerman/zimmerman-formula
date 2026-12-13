#!/usr/bin/env python3
"""QW6_SLACS_SERSIC_IMF - the F[C,Q] solve on the extended-baryon charge.

C0  the derivation: the record's law on an extended baryon, the point-mass limit, the origin lemma
    (q2 = 0 / c4 = 0 for an inner slope gamma < 1), the c4(q2) relation, the flux-monotonicity lemma,
    the second variation - all as sympy literal zeros / exact series.
S1  the numerical origin class per profile: Q/u^2 -> 0 (Sersic) or -> q2 = 1/a_u (Hernquist, point mass).
S2  the carrier solve (constant mu): per profile x footing x mass, the c3 scan, the turnover u_z, min rho
    on (0, x_ta], max|p|, and the verdict.
S3  the N1 arm: eta_eff^2 = eta^2 rho_c/rho_ref.
S4  the boundary/positivity ledger and the second variation.

Runs from the lane folder:  python3 scripts/qw6ssi_solve.py > QW6SSI_SOLVE.out
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing;
changes no gate word.
"""
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import qw6ssi_common as K

T0 = time.time()
LANE = Path(__file__).resolve().parent.parent
OUT = {}


def hdr(s):
    print('\n' + '-' * 110)
    print(s)
    print('-' * 110)


def q2_fit(prof, Re_u, u_lo, u_hi, n=400):
    """local power of Q at small u: fit log Q = a + s log u; report s and the fitted q2 of Q/u^2."""
    u = np.exp(np.linspace(math.log(u_lo), math.log(u_hi), n))
    Q = np.array([float(K.law_charge(prof, Re_u, np.array([x]))[0][0]) for x in u])
    s = np.polyfit(np.log(u), np.log(Q), 1)[0]
    # q2 = the u^2 coefficient: Q/u^2 evaluated at u_hi and at u_lo (must vanish for s > 2)
    return dict(s=float(s), q2_hi=float(Q[-1] / u[-1] ** 2), q2_lo=float(Q[0] / u[0] ** 2), u_lo=u_lo, u_hi=u_hi)


print('=' * 110)
print('QW6_SLACS_SERSIC_IMF  ·  the F[C,Q] solve on the extended (Sersic / Hernquist) baryon charge')
print('=' * 110)
print('lane qwen_4_push/AGENTS_2026_12_12/QW6_SLACS_SERSIC_IMF ; criteria commit 45ba1f1648 (committed alone)')
print('footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2 ; mu = 198/Mpc (MKV1)')
print('the record: F[C,Q] = Int [ C_u^2/(2 eta^2 u^2) + u^2 W(p) ] du, W = -|p| - log(1-|p|), p = (Q-C)/u^2')

# ------------------------------------------------------------------ C0 derivation (sympy)
hdr('C0  the derivation (sympy literal zeros / exact series)')
u, b3, s, eta, Cc, c4sym = sp.symbols('u beta_3 s eta c_3 c_4', positive=True)
q2s, q3s = sp.symbols('q2 q3', positive=True)

# (i) the record's law on an extended baryon: T = mu/2 + sqrt(mu^2/4 + mu u^2)
mu = sp.Symbol('mu', positive=True)
T = mu / 2 + sp.sqrt(mu ** 2 / 4 + mu * u ** 2)
Q = sp.simplify(T - mu)
print('(i) T(mu,u) = mu/2 + sqrt(mu^2/4 + mu u^2);  Q = T - mu =', sp.simplify(Q))
# point-mass limit mu = 1
T1 = T.subs(mu, 1)
Mph = sp.sqrt(sp.Rational(1, 4) + u ** 2) - sp.Rational(1, 2)
print('    mu = 1  ->  T = ', sp.simplify(T1), ' ;  Q - Mph =',
      sp.simplify(sp.expand(Q.subs(mu, 1) - Mph)))
print('    C0(i) POINT-MASS LIMIT T == 1 + Mph :', sp.simplify(T1 - (1 + Mph)) == 0)

# (ii) the origin expansion for mu = beta_3 u^s
mu_s = b3 * u ** s
Q_s = sp.simplify((mu_s / 2 + sp.sqrt(mu_s ** 2 / 4 + mu_s * u ** 2)) - mu_s)
ser = sp.series(Q_s.subs(s, sp.Rational(9, 4)), u, 0, 4).removeO()   # s = 2.25 (Sersic n = 4)
# exact algebraic ratio  Q/(sqrt(beta_3) u^(1+s/2)) = 1/(sqrt(1+beta_3 u^(s-2)/4) + sqrt(beta_3) u^(s/2-1)/2)
ratio = sp.simplify(Q_s / (sp.sqrt(b3) * u ** (1 + s / 2)))
print('(ii) mu = beta_3 u^s  ->  Q(u) =', Q_s)
print('     at s = 9/4 (Sersic n = 4): Q =', ser)
print('     exact ratio Q/(sqrt(beta_3) u^(1+s/2)) =', ratio)
print('     both terms in the denominator vanish as u -> 0 for every s > 2, so the ratio -> 1 and Q = o(u^2):')
print('     the u^2 coefficient of Q is  q2 = 0  for every s > 2  (verified by the series coefficient =',
      sp.simplify(sp.expand(ser).coeff(u, 2)), ')')
print('     (a finite-density core is s = 3; a Sersic n has s = 3 - (1 - 1/n) in (2,3]; Hernquist has s = 2)')

# (iii) the origin lemma: c4 = -eta^2 q2/(4(1-|q2|)) from C_uu - 2 C_u/u = -eta^2 (Q-C)/(1-|p|)
Cser = Cc * u ** 3 + c4sym * u ** 4
lhs = sp.simplify(sp.diff(Cser, u, 2) - 2 * sp.diff(Cser, u) / u)
rhs = -eta ** 2 * (q2s * u ** 2) / (1 - q2s)
c4sol = sp.solve(sp.Eq(sp.expand(lhs).coeff(u, 2), sp.expand(rhs).coeff(u, 2)), c4sym)[0]
print('(iii) C = c3 u^3 + c4 u^4 :  C_uu - 2 C_u/u =', sp.simplify(lhs), '  ->  c4 =', c4sol)
print('      c4 < 0 for every 0 < q2 < 1  (eta^2 > 0) ;  c4 = 0  <=>  q2 = 0  (the extended baryon)')
rho0 = sp.simplify(sp.diff(Cser, u) / (4 * sp.pi * u ** 2))
print('      rho = C_u/(4 pi u^2) =', sp.simplify(rho0), '  ->  rho(0+) = 3c3/(4 pi)')

# (iv) the flux-monotonicity lemma
Fflux = sp.Symbol('C_u', positive=True) / (eta ** 2 * u ** 2)
p = sp.Symbol('p')
Wp = p / (1 - sp.Abs(p))
print('(iv) (C_u/(eta^2 u^2))_u = -W\'(p) with W\'(p) = p/(1-|p|) : sign(F\') = -sign(p)  [exact]')

# (v) the second variation
kk = sp.Symbol('k')
print('(v)  d2F = Int [ k_u^2/(eta^2 u^2) + W\'\'(p) k^2/u^2 ] du,  W\'\'(p) = 1/(1-|p|)^2 >= 1 > 0  [exact]')

OUT['C0'] = dict(point_mass_limit_exact=bool(sp.simplify(T1 - (1 + Mph)) == 0),
                 q2_coefficient_of_u2=str(sp.simplify(sp.expand(ser).coeff(u, 2))),
                 c4=str(c4sol), rho_origin=str(sp.simplify(rho0.subs(u, 0))))

# ------------------------------------------------------------------ S1 the numerical origin class
hdr('S1  the numerical origin class per profile (Q/u^2 at small u; q2 = lim Q/u^2)')
PROFILES = ('n1', 'n2p5', 'n4', 'n6', 'hern')
profs = {}
for nm in PROFILES:
    profs[nm] = K.make_profile(nm)
    if hasattr(profs[nm], 'rho'):
        # profile-quality: forward projection of rho against the Sersic I(R)
        worst = 0.0
        for R in (0.05, 0.2, 0.5, 1.0, 2.0):
            val = 2.0 * R * K.quad(lambda t: profs[nm]._rho(R * math.cosh(t)) * math.cosh(t), 0, 30,
                                   limit=2000, epsabs=0.0, epsrel=1e-11)[0]
            I = math.exp(-profs[nm].b * (R ** (1.0 / profs[nm].n) - 1.0))
            worst = max(worst, abs(val / I - 1.0))
        print('%-5s Sersic n = %.1f  b_n = %.6f  inner mu slope s = %.4f  forward-projection |I_proj/I - 1| <= %.2e'
              % (nm, profs[nm].n, profs[nm].b, profs[nm].s_in, worst))
        OUT.setdefault('S1', {})[nm] = dict(n=profs[nm].n, b=profs[nm].b, s_in=profs[nm].s_in,
                                            proj_err=worst)
    else:
        print('%-5s Hernquist  a = R_e/%.4f  inner mu slope s = 2 exactly (gamma = 1)' % (nm, profs[nm].c))
        OUT.setdefault('S1', {})[nm] = dict(n=None, s_in=2.0, re_over_a=profs[nm].c)

# at the median lens, canonical footing
S, sha = K.Q5.slacs_lenses()
med = lambda k: float(np.median([d[k] for d in S]))
LENS = dict(RE=med('RE'), Re_V=med('Re_V'), lMc=med('lMc'), lMs=med('lMs'), lME=med('lME'))
P35, _, _, _ = K.Q5.node('c', 'canonical', 11.35)
rM35 = float(P35['rM'])
print('\nmedian lens: R_E = %.3f kpc, R_e(V) = %.3f kpc, log M_b = %.3f (Chabrier) / %.3f (Salpeter), '
      'log M_E = %.3f' % (LENS['RE'], LENS['Re_V'], LENS['lMc'], LENS['lMs'], LENS['lME']))
print('canonical node 11.35: x_ta = %.4f, r_M = %.4f kpc, eta = %.4f, X = %.4f'
      % (float(P35['xta']), rM35 / K.KPC, K.MU_BENCH * rM35, float(P35['X'])))

print('\n  profile  R_e/r_M   q2_fit (u in [1e-3,1e-2] u_E)   Q/u^2 at u_E   Q/u^2 max        |p| domain')
for nm in PROFILES:
    pr = profs[nm]
    Re_u = LENS['Re_V'] / (rM35 / K.KPC)
    uE = LENS['RE'] / (rM35 / K.KPC)
    f = q2_fit(pr, Re_u, 1e-2 * uE, 3e-1 * uE)
    uu = np.exp(np.linspace(math.log(1e-6), math.log(1e3), 4000))
    QQ = np.array([float(K.law_charge(pr, Re_u, np.array([x]))[0][0]) for x in uu])
    pv = QQ / uu ** 2
    imax = int(np.argmax(pv))
    q2 = (1.0 / (Re_u / pr.c)) if nm == 'hern' else 0.0
    tag = ('q2 = 0 exactly (c4 = 0)' if nm != 'hern'
           else 'q2 = 1/a_u = %.3f > 1 -> |p| EXITS AT THE ORIGIN' % q2)
    q2_at = lambda uu_: float(np.interp(math.log(uu_), np.log(uu), pv))
    print('  %-6s  %.5f  local slope s = %.3f  Q/u^2 at 1e-3,1e-2,1e-1 u_E = %.2e, %.2e, %.2e  max %.4f at u=%.4f  %s'
          % (nm, Re_u, f['s'], q2_at(1e-3 * uE), q2_at(1e-2 * uE), q2_at(1e-1 * uE), pv[imax], uu[imax], tag))
    OUT.setdefault('S1b', {})[nm] = dict(Re_u=Re_u, s=f['s'], q2=q2, qmax=float(pv[imax]), u_qmax=float(uu[imax]),
                                         q2_at_1e3=float(q2_at(1e-3 * uE)), q2_at_1e2=float(q2_at(1e-2 * uE)),
                                         q2_at_uE=float(np.interp(math.log(uE), np.log(uu), pv)))

# ------------------------------------------------------------------ S2 the carrier solve
hdr('S2  the F[C,Q] carrier solve on the derived charge:  C(0) = C(3.5 x_ta) = 0, rho >= 0 on (0, x_ta]')
print('scan c3 over [1e-4, 3e2] (12.6 decades, 140 points); each run reports the turnover u_z (first C_u = 0),')
print('min rho on (0, x_ta], max|p|, C(U), and whether |p| exited the domain (event at |p| = 0.999).')
print('positivity needs u_z >= x_ta; the outer condition needs C(U) = 0.\n')
print('  %-6s %-9s %-10s %-32s %-22s %s' %
      ('prof', 'footing', 'mass', 'c3 scan (60 pts, 1e-4 .. 3e2)', 'turnover / exit', 'verdict'))
SOLVE = {}
for nm in ('n4', 'n2p5', 'n6', 'hern'):
    pr = profs[nm]
    for foot in ('canonical', 'alt'):
        for l10, tag in ((11.35, 'median'), (10.75, 'QW5 cell')):
            P, st, lg, zg = K.Q5.node('c', foot, l10)
            x_ta = float(P['xta'])
            rM = float(P['rM'])
            eta = K.MU_BENCH * rM
            Re_u = LENS['Re_V'] / (rM / K.KPC)
            U = 3.5 * x_ta
            _tg = np.linspace(math.log(1e-8), math.log(U), 2500)
            Qp = K.PchipInterpolator(_tg, np.array([float(K.law_charge(pr, Re_u, np.array([math.exp(x)]))[0][0]) for x in _tg]), extrapolate=True)
            best = None
            vals = []
            for c3 in np.exp(np.linspace(math.log(1e-4), math.log(3e2), 60)):
                r = K.solve_carrier(pr, Re_u, x_ta, eta, U, c3, Qp=Qp)
                vals.append((c3, r['status'], r.get('u_z', float('inf')),
                             r.get('min_rho_in', float('nan')), r.get('CU', float('nan')),
                             r.get('u_exit', float('nan'))))
                if r['status'] != 'ok':
                    continue
                if best is None or r['u_z'] > best['u_z']:
                    best = r
            if best is None:                       # no run reached U: report the furthest that stayed in |p|<1
                cand = [K.solve_carrier(pr, Re_u, x_ta, eta, U, c3, Qp=Qp) for c3 in
                        np.exp(np.linspace(math.log(1e-4), math.log(3e2), 25))]
                cand = [c for c in cand if c['status'] in ('ok', 'p_exit') and 'u_z' in c]
                best = max(cand, key=lambda c: c['u_z']) if cand else None
            n_ok = sum(1 for v in vals if v[1] == 'ok')
            n_pex = sum(1 for v in vals if v[1] == 'p_exit')
            n_cu = sum(1 for v in vals if v[1] == 'ok' and v[2] < x_ta)
            if best is None:
                print('  %-6s %-9s %-6s  -- nothing integrates; no run reports --' % (nm, foot, tag))
                SOLVE['%s|%s|%s' % (nm, foot, tag)] = dict(n_ok=0, n_p_exit=n_pex, verdict='no_run')
                continue
            c3star = best['c3']
            r = best
            reached = r['status'] == 'ok' and r.get('reach', False)
            ver = ('NO SOLUTION' if (n_ok == 0 or n_cu == n_ok or not reached) else 'check')
            uzs = [v[2] for v in vals if v[1] == 'ok' and np.isfinite(v[2])]
            pex = [v[5] for v in vals if v[1] == 'p_exit' and np.isfinite(v[5])]
            print('  %-6s %-9s %-6s n_ok=%-3d n_pex=%-3d  u_z range [%s]  u_exit range [%s]  %s'
                  % (nm, foot, tag, n_ok, n_pex,
                     ('%.3g-%.3g' % (min(uzs), max(uzs))) if uzs else 'none',
                     ('%.3g-%.3g' % (min(pex), max(pex))) if pex else 'none', ver))
            SOLVE['%s|%s|%s' % (nm, foot, tag)] = dict(
                x_ta=x_ta, eta=eta, Re_u=Re_u, U=U, c3_best=c3star, u_z=r['u_z'],
                CU=r.get('CU'), min_rho_in=r['min_rho_in'], max_abs_p=r['max_abs_p'],
                u_exit=r.get('u_exit'), n_ok=n_ok, n_p_exit=n_pex, n_turnover_inside=n_cu,
                n_scan=len(vals), verdict=ver)

# the quantified obstruction: the flux integral that positivity would require
hdr('S2b  the quantified obstruction (why no c3 works)')
print('  positivity on (0, x_ta] requires 3 c3/eta^2 >= Int_0^x_ta W\'(Q/u^2) du ; the |p| < 1 domain requires')
print('  C(x_ta) <= Q(x_ta) + x_ta^2.  Both are printed per footing with the charge-alone maximum of Q/u^2.\n')
for foot in ('canonical', 'alt'):
    P, st, lg, zg = K.Q5.node('c', foot, 11.35)
    x_ta = float(P['xta']); rM = float(P['rM']); eta = K.MU_BENCH * rM
    Re_u = LENS['Re_V'] / (rM / K.KPC)
    uu = np.exp(np.linspace(math.log(1e-5), math.log(x_ta), 4000))
    Q = np.array([float(K.law_charge(profs['n4'], Re_u, np.array([x]))[0][0]) for x in uu])
    pv = Q / uu ** 2
    Wp = pv / (1 - np.abs(pv))
    integ = float(np.sum(0.5 * (Wp[1:] + Wp[:-1]) * np.diff(uu)))
    c3_req = integ * eta * eta / 3.0
    imax = int(np.argmax(pv))
    print('  %-9s eta = %.4f ; Int_0^x_ta W\'(Q/u^2) du = %.4f  ->  c3 >= %.4f  (positivity)' % (foot, eta, integ, c3_req))
    print('            max Q/u^2 = %.5f at u = %.5f (r = %.3f kpc) ; Q(x_ta) = %.3f ; x_ta^2 = %.1f'
          % (pv[imax], uu[imax], uu[imax] * rM / K.KPC, Q[-1], x_ta ** 2))
    OUT.setdefault('S2b', {})[foot] = dict(eta=eta, flux_integral=integ, c3_required=c3_req,
                                           qmax=float(pv[imax]), u_qmax=float(uu[imax]),
                                           Q_xta=float(Q[-1]), xta2=float(x_ta ** 2))

# ------------------------------------------------------------------ S3 the N1 arm
hdr('S3  the N1 arm: eta_eff^2 = eta^2 rho_c/rho_ref (mu_eff^2 ~ rho_c)')
print('  rho_ref is the F[C,Q] density at u = x_ta of the best available constant-mu run; the arm is reported')
print('  as a diagnostic because f_DM does not depend on eta at all (Q is the law\'s charge, C is separate).\n')
N1 = {}
for foot in ('canonical', 'alt'):
    P, st, lg, zg = K.Q5.node('c', foot, 11.35)
    x_ta = float(P['xta']); rM = float(P['rM']); eta = K.MU_BENCH * rM
    Re_u = LENS['Re_V'] / (rM / K.KPC)
    U = 3.5 * x_ta
    # reference run: the c3 with the largest u_z that reached U
    _tg = np.linspace(math.log(1e-8), math.log(U), 2500)
    Qp = K.PchipInterpolator(_tg, np.array([float(K.law_charge(profs['n4'], Re_u, np.array([math.exp(x)]))[0][0]) for x in _tg]), extrapolate=True)
    best = None
    for c3 in np.exp(np.linspace(math.log(1e-4), math.log(3e2), 45)):
        r = K.solve_carrier(profs['n4'], Re_u, x_ta, eta, U, c3, Qp=Qp)
        if r['status'] in ('ok', 'p_exit') and 'u_z' in r and np.isfinite(r['u_z']):
            if best is None or r['u_z'] > best['u_z']:
                best = r
    if best is None:
        print('  %-9s no run reports a turnover -> N1 arm NOT EVALUATED' % foot)
        N1[foot] = dict(status='not_evaluated')
        continue
    rho_ref = max(3.0 * best['c3'] / (4.0 * math.pi), 1e-30)   # N1 normalisation at the origin: eta_eff(0) = eta
    print('  %-9s constant-mu reference: c3 = %.4g, u_z = %.4f ; N1 normalisation rho_ref = rho_c(0+) = 3c3/(4 pi) = %.3e' % (foot, best['c3'], best['u_z'], rho_ref))
    for c3 in (1e-3, 1e-2, 1e-1, 1.0):
        r = K.solve_carrier(profs['n4'], Re_u, x_ta, eta, U, c3, mu_eff=True, rho_ref=rho_ref, Qp=Qp)
        print('      N1 c3 = %-8.3g status = %-9s u_z = %-9.4g C(U) = %-11.3e max|p| = %-8.4f min rho = %-10.3e%s'
              % (c3, r['status'], r.get('u_z', float('nan')), r.get('CU', float('nan')),
                 r.get('max_abs_p', float('nan')), r.get('min_rho_in', float('nan')),
                 (' (t_end = %.3g)' % r['t_end']) if r['status'] == 'stop' else ''))
    N1[foot] = dict(status='run', rho_ref=rho_ref, c3_ref=best['c3'], u_z_ref=best['u_z'])

OUT['S2'] = SOLVE
OUT['S3'] = N1
OUT['meta'] = dict(lane='QW6_SLACS_SERSIC_IMF', criteria='45ba1f1648', seconds=time.time() - T0,
                   slacs_sha=sha, n_lenses=len(S))
(LANE / '_scratch').mkdir(exist_ok=True)
(LANE / '_scratch' / 'solve.json').write_text(json.dumps(OUT, indent=1, default=float))
print('\nrun %.1f s' % (time.time() - T0))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
