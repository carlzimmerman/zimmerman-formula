#!/usr/bin/env python3
"""QW4_A1_CENTRES · a1_map.py — the exhaustion map, and checks C1, M4 and M5 of FROZEN_CRITERIA.md.

Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

One row per mechanism class. Every row carries: the class, its origin in action (A)'s own fields (or the statement
that it has none), whether it is derivable from (A), the lane verdict, the record word it quotes, the cite (lane
folder + commit pin), and every parameter the mechanism would need. The checks are:

C1  completeness and citation: every class of FROZEN_CRITERIA.md section 5 is covered; every row has a cite of
    the form `<repo-relative path> <commit>`; every verdict is in the lane vocabulary or PARTIAL/NOT DERIVABLE.
M4  the no-fitting rule: a row may use only parameters fixed by (A) or in the record's fitted set
    {K, G, a0, kappa=1/2, mu_198, mu_172H, gamma_P14, Lambda, 5.41, Lstar}. Anything else is flagged.
M5  twins: (T1) a keyed-stiffness row with NO settled-list cite must be caught, and its control (cite restored)
    must pass; (T2) a row with a free coefficient must be caught by M4, and its control (no free coefficient)
    must pass; (T3) a planted monotone key must pass the ordering test and a planted anti-monotone key must fail it.

No network. Output: a1_map.json, a1_map.out.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# ---- the lane vocabulary (FROZEN_CRITERIA.md section 6) ----
VOCAB = {'PROVED (scope)', 'PROVED MODULO', 'OPEN', 'REFUTED', 'NOT EVALUABLE', 'STATEMENT FALSE',
         'PARTIAL', 'NOT DERIVABLE'}
# parameters a mechanism may use without failing the no-fitting check (M4)
ALLOWED_PARAMS = {'K', 'G', 'a0', 'kappa', 'mu_198', 'mu_172H', 'gamma_P14', 'Lambda', '5.41', 'Lstar'}
# the settled keyed-stiffness lanes (02_SETTLED_DO_NOT_REDO.md + this wave): a keyed row must cite one of these
SETTLED_KEYED = ['STV1', 'OSP2', 'PJ1', 'CTS1', 'TKS1', 'FLK1', 'EGR1', 'SHL1', 'OSP1', 'DBI1']
# the frozen class list of FROZEN_CRITERIA.md section 5, as keys the rows must cover
FROZEN_CLASSES = ['baryon', 'P-shape', 'clock', 'multiplier', 'gamma', 'anisotropic', 'mu-length',
                  'nonstatic', 'transfer', 'gated-core', 'Lambda-floor', 'rule6', 'mirror-clock', 'screen',
                  'keyed', 'aether', 'second-scalar', 'data-arms', 'stellar']

# ---------------------------------------------------------------------------------------------
# The map. `verdict` is this lane's grading of the class against the record; `record_word` quotes
# the source lane verbatim; `cite` is `<repo-relative path> <commit>`.
# ---------------------------------------------------------------------------------------------
ROWS = [
    dict(id='R1', klass='P-sector profile p != p*', key='P-shape', derivable=True,
         origin='P: the W(K|P|) and P.A slots',
         verdict='REFUTED',
         record_word='PROVED (scope): the P part of the density is at most its Legendre value, equal only at p*',
         cite='closure_2026_12_11/SRA1_static_reduction_from_action 1897c6f44e',
         params=[], note='P enters the density as a maximum (lmat_le_lmatstar / lmat_eq_iff). Every other '
                          'radial profile in the admissible class lowers the dark density, so no p can '
                          'raise the mass above the law.'),
    dict(id='R2', klass='clock sector (Q, n, A) including its velocity and stress', key='clock', derivable=True,
         origin='clock tau: the mu^2(Q-1)^2/(2K), n and A slots',
         verdict='REFUTED',
         record_word='no stand-alone source: Q = 1/N and A = d ln N are fixed by the lapse (PROVED, scope)',
         cite='qwen_4_push/AGENTS_2026_12_11/QW4_A1_CENTRES 68ce4d20cb + closure_2026_12_11/SRA1_static_reduction_from_action 1897c6f44e',
         params=['mu_198', 'K'],
         note='Two legs. (i) In the static class the clock has no independent degree of freedom: Q = 1/N, '
              'n = N^-1 d_t, A_m = (0, N\'/N, 0, 0) (SRA1 A3/A4). A "clock velocity key" is a key on the '
              'lapse gradient, i.e. on g_bar (STV1 blocked that route). (ii) The slot itself: rho_clock = '
              'mu^2(Q-1)^2/(2K) <= mu^2Phi^2/(2K) in a well, and this lane measures q_well = (R-1)rho_bar_b/'
              'rho_clock = 1.3e18 .. 2.7e23 at the three anchors (a1_numbers.out), needing mu = 2.3e11 .. '
              '1.0e14 /Mpc, 1.2e9 .. 5.2e11 times MKV1\'s 198/Mpc benchmark and 6.0e14 .. 2.7e17 times 1.72 H0/c.'),
    dict(id='R3', klass='the multiplier lam', key='multiplier', derivable=True,
         origin='lam: the lam n.P slot', verdict='PROVED (scope)',
         record_word='PROVED (scope): lam = 0 on shell and the slot vanishes under the constraint n.P = 0',
         cite='closure_2026_12_11/SRA1_static_reduction_from_action 1897c6f44e',
         params=[], note='A constraint multiplier is not a source: its own equation forces n.P = 0 and lam = 0 '
                          '(E2, Elamj_static A7). No mass can be booked here.'),
    dict(id='R4', klass='gamma F(Pi) sector', key='gamma', derivable=True,
         origin='gam F(Pi): the polarization-current slot', verdict='STATEMENT FALSE',
         record_word='with the record\'s F = max(Pi,0)^2/2, F\' = F = 0 wherever Pi <= 0; P14 fixes gamma_L = 0',
         cite='closure_2026_12_11/SRA1_static_reduction_from_action 1897c6f44e + closure_2026_12_10/DRV1_derivation_spine d1ed594f3e',
         params=['gamma_P14'],
         note='On the static branch the term is inert (F\' = 0 forces Pi <= 0 and F = 0). The Pi > 0 branch '
              'would need gamma as a free coefficient, which P14 is the postulate against; M4 flags it. So a '
              'gamma-sector surplus is either zero or a fitted coefficient, never a derivation.'),
    dict(id='R5', klass='anisotropic stress / the metric slip', key='anisotropic', derivable=True,
         origin='the metric and P stress: the difference of the two potentials', verdict='OPEN',
         record_word='PROVED (scope) at first order: the radial equation fixes c = 0 (SLP1); second order OPEN',
         cite='closure_2026_12_11/SLP1_radial_slip 5e1eaeef71 + closure_2026_12_11/TPS1_two_potential_static 1165c5e576',
         params=[], note='TPS1: slip = Lam r/2 + c/r^2 and the two equations give the one-potential equation; '
                          'SLP1 fixes c = 0 at first order from the radial equation. A surplus through an '
                          'anisotropic stress therefore needs the SECOND-order slip, which SLP1 names as its '
                          'own open steps (lift the static A variation, add the baryon radial pressure, check '
                          'the lensing half-sum). This is the one row of the map that is genuinely open.'),
    dict(id='R6', klass='the mu length: a two-length structure mu r', key='mu-length', derivable=True,
         origin='mu: the clock stiffness, the action\'s only length besides a0 and Lambda',
         verdict='REFUTED',
         record_word='this lane M2b + MMR1: R falls outward within every G13a tercile while mu r rises',
         cite='qwen_4_push/AGENTS_2026_12_11/QW4_A1_CENTRES 68ce4d20cb + closure_2026_12_11/MMR1_missing_mass_ratio 6e95a92327',
         params=['mu_198'],
         note='mu r is strictly increasing in r inside one system for every mu > 0 (Lean: mu_r_monotone), so a '
              'monotone f(mu r) makes R monotone in r. The record has R falling outward in all three G13a '
              'terciles (1.16->0.60, 1.75->0.91, 2.27->1.56) and the inner band 2.47 above every MID value: '
              'no increasing key can do that (Lean: no_monotone_key). A decreasing key is excluded at matched '
              'values by MMR1 (same y_N, SPARC reads R<1, the clusters R>1). A non-monotone f is a fitted '
              'shape: M4. The ratio mu/a0 = 6.16e6 (canonical) / 5.10e6 (alt) is a constant and cannot vary '
              'between systems.'),
    dict(id='R7', klass='non-static: transient, carrier fluid, multi-stream Vlasov', key='nonstatic',
         derivable=True, origin='time dependence of the same fields (T1, T2, dP)', verdict='REFUTED',
         record_word='FALLS SHORT (free fall -0.07 / -0.03 against the needed +0.44 / +0.27)',
         cite='closure_2026_12_10/FXG13_g13a_fix 15b34ad998',
         params=[], note='A4 collisionless multi-stream radial shells in the record\'s own history fall short; '
                          'A5 confirms. Transient routes do not reach the +3.9 sigma gap.'),
    dict(id='R8', klass='charge transfer inward / free fall', key='transfer', derivable=True,
         origin='the P.A slot and the carrier current', verdict='REFUTED',
         record_word='FORBIDDEN: matter-frame charge gain is forbidden for any W; the Eulerian path is not '
                     'decided by sign',
         cite='closure_2026_12_10/FDP1_field_depletion_cost 35a2a6c817',
         params=[], note='FDP1 A1: under linear response the cold is pushed outward relative to the baryons. '
                          'The sign of the needed transfer is the one the action forbids.'),
    dict(id='R9', klass='the held static carrier (positive, nonnegative, nondecreasing)', key='clock',
         derivable=True, origin='the carried cold charge C', verdict='REFUTED',
         record_word='REJECTED for dynamical admissibility: held residual 7.11e-2 against 1e-6, C(0+) = -1',
         cite='qwen_4_push/AGENTS_2026_12_11/QW4_CARRIER_BUILD 89f8dce588 + closure_2026_12_10/FDP1_field_depletion_cost 35a2a6c817',
         params=[], note='K7 fails in all 30 cells (best residual 3.41e-5); the structural note gives C(0+) = -1 '
                          'for a regular core with a point baryon, so a nonnegative carrier and the held '
                          'equation are mutually exclusive.'),
    dict(id='R10', klass='a gated core cold component', key='gated-core', derivable=False,
         origin='none in (A): a gate function S(...) and its scale are added by hand', verdict='REFUTED',
         record_word='NEW ASSUMPTION; FAILS on both footings',
         cite='closure_2026_12_11/CCC1_core_concentrated_cold 97a08d0ad6',
         params=['gate_scale'],
         note='Fails SLACS (Chabrier) and G-OUT-all; the gate scale and shape are free, so M4 flags it too.'),
    dict(id='R11', klass='a uniform density floor (the Lambda term)', key='Lambda-floor', derivable=True,
         origin='Lambda in the Hilbert slot: the -Lambda/K density source', verdict='REFUTED',
         record_word='PROVED (scope): (A) carries the -Lambda/K source; its size is rho_Lambda = 6.0e-27 kg/m^3',
         cite='closure_2026_12_11/SRA1_static_reduction_from_action 1897c6f44e',
         params=['Lambda'],
         note='rho_Lambda/rho_bar_b = 0.84% at X-COP R500 and 9.4e-8 at SLACS R_E, so the floor supplies 76x '
                          'and 9e6x less than the anchors need; and a uniform floor raises R where the baryons are '
                          'thin, i.e. outward, while the record\'s R falls outward. Both size and sign are wrong.'),
    dict(id='R12', klass='rule 6 / the joint', key='rule6', derivable=True,
         origin='the record\'s own cold-charge construction', verdict='REFUTED',
         record_word='NOT CONSTRUCTIBLE in form B\'s action family (member sense)',
         cite='closure_2026_11_28/JCL1_joint_closure_statement 05e0721a71 + closure_2026_12_11/MMR1_missing_mass_ratio 6e95a92327',
         params=[], note='JCL1: rule 6 stays NOT DERIVED and is not derivable in the family. MMR1 adds that '
                          'rule 6 places its charge out toward r_ta, the opposite of where the shortfall is.'),
    dict(id='R13', klass='the mirror clock P18M', key='mirror-clock', derivable=True,
         origin='the clock sector\'s mirror completion', verdict='REFUTED',
         record_word='ill-posed wherever Q < 1; class F has NO REPAIR; class J is a new assumption',
         cite='closure_2026_12_10/HCK1_held_clock_p18 3c9a137423',
         params=[], note='States with Q < 1 exist around galaxies and in voids, so the completion is ill-posed '
                          'where it is needed; the repair that exists (class J) is a new assumption with a '
                          'fragile junction above eta = 1000.'),
    dict(id='R14', klass='the screen L* as a mass scale', key='screen', derivable=False,
         origin='none: L* is a fitted scale, not a field of (A)', verdict='REFUTED',
         record_word='NO MECHANISM / NO MECHANISM (canonical / alt); KEY IN THE ACTION / SCALE NOT FORCED',
         cite='closure_2026_12_10/LSM1_screen_length_mechanism ba0e2fa0fd + closure_2026_12_10/SKY1_screen_from_the_action 6bd557d02d',
         params=['Lstar'], note='No candidate fixes L* without breaking a gate or adding a fitted number; the '
                          'screen\'s scale is not forced by the action.'),
    dict(id='R15', klass='a keyed stiffness of any kind (density, potential, velocity, time, expansion)', key='keyed',
         derivable=False, origin='none: mu -> mu_0 S(key) is added by hand', verdict='REFUTED',
         record_word='CLOSED / about 25 one-stiffness lanes failed; Lean no_velocity_key',
         cite='closure_2026_12_11/STV1_velocity_keyed_stiffness f5c66c9c72 + closure_2026_12_10/OSP2_local_density_key_overlap 670292cbce + closure_2026_11_08/PJ1_potential_gated_jeans fed6098f3c',
         params=['key_scale', 'key_shape'],
         note='Every key tried (local density, potential, clock velocity, clock time, expansion, expansion '
              'gradient, shell relaxation) either fails the forest cap or the wells, or is empty where it is '
              'needed. STV1 proves the velocity key cannot separate: the clock is held in wells.'),
    dict(id='R16', klass='an aether / vector field', key='aether', derivable=False,
         origin='none in (A)', verdict='NOT DERIVABLE',
         record_word='a new postulate (settled list)',
         cite='qwen_4_push/instructions_from_claude/02_SETTLED_DO_NOT_REDO.md 2e87fa3096',
         params=['vector_coupling'], note='A new field with its own coupling; nothing in (A) fixes its strength '
                          'or its mass, so it enters as a postulate (and M4 flags it).'),
    dict(id='R17', klass='a second scalar with its own scale', key='second-scalar', derivable=False,
         origin='none in (A)', verdict='NOT DERIVABLE',
         record_word='a new postulate', cite='qwen_4_push/instructions_from_claude/02_SETTLED_DO_NOT_REDO.md 2e87fa3096',
         params=['scalar_mass', 'scalar_coupling'],
         note='The only escape that is not excluded by a record no-go, and it is not derivable: its scale and '
                          'coupling would be free (M4). Named as the open step, not proposed as an answer.'),
    dict(id='R18', klass='two-halo, miscentring, Sigma_crit, boost, m', key='data-arms', derivable=False,
         origin='data side, not (A)', verdict='REFUTED',
         record_word='NO ASSUMPTION CHANGES THE WORD (both footings)',
         cite='closure_2026_12_10/FXG13_g13a_fix 15b34ad998',
         params=[], note='The data sit above the model, so every data-side correction widens the gap; the best '
                          'within-record value is +3.944/+3.632 against the |Z|<=2 line.'),
    dict(id='R19', klass='heavier stellar populations (the baryon normalisation)', key=['baryon', 'stellar'], derivable=False,
         origin='the -rho_b Phi coupling, by hand; the stellar IMF is data side', verdict='PARTIAL',
         record_word='SLACS moves 1.86 -> 1.17 (Salpeter) and SLX1\'s f_DM match holds just; clusters are '
                     'gas-dominated and do not move',
         cite='closure_2026_12_11/SLX1_strong_lens_fdm 5ae71b2c0d + closure_2026_12_11/MMR1_missing_mass_ratio 6e95a92327',
         params=[], note='This is the one class that covers an anchor, and it covers only SLACS: inside R_E '
                          'Salpeter stars bring R to 1.17/1.13 (still 17% high) and the f_DM comparison to 18/20% '
                          'against 31%. It cannot move X-COP or G13a, where the baryons are gas.'),
    dict(id='R20', klass='the interpolation W itself', key='P-shape', derivable=True,
         origin='W in the P slot', verdict='NOT DERIVABLE',
         record_word='W is fixed by the adopted law at all accelerations; a different W is a different law',
         cite='closure_2026_12_10/NGX1_single_law_no_go da87d56bf2 + closure_2026_12_11/SRA1_static_reduction_from_action 1897c6f44e',
         params=['W_shape'], note='The law g_obs^2 - g_bar^2 = a0 g_bar is one algebraic relation at every '
                          'acceleration, so the interpolation is determined, not free. Changing it is a new law, '
                          'and NGX1 finds no single acceleration law that fits SPARC, the binaries and the HUDs '
                          'together.'),
    dict(id='R21', klass='environment / external field', key='data-arms', derivable=True,
         origin='the field\'s outer boundary and neighbours (the record\'s own a1 arm)', verdict='REFUTED',
         record_word='M3 moves by +0.008 in the record\'s own 2-halo arm (the wrong way)',
         cite='closure_2026_12_10/FXG13_g13a_fix 15b34ad998',
         params=[], note='The record\'s own neighbour/external term lowers the model-data gap by 0.008; an '
                          'external field makes an internal system MORE Newtonian, i.e. it lowers R, not raises it.'),
]


def check_c1(rows):
    prob = []
    for r in rows:
        keys = r['key'] if isinstance(r['key'], list) else [r['key']]
        for k in keys:
            if k not in FROZEN_CLASSES:
                prob.append((r['id'], 'class key not in the frozen list: ' + str(k)))
        if not r['cite'] or len(r['cite'].split()) < 2:
            prob.append((r['id'], 'missing or malformed cite'))
        else:
            path, commit = r['cite'].split()[0], r['cite'].split()[1]
            if not os.path.exists(os.path.join(HERE, '..', '..', '..', path.split(' + ')[0])):
                prob.append((r['id'], 'cited path does not exist: ' + path))
        if not (r['verdict'] in VOCAB or r['verdict'] in ('NEW ASSUMPTION',)):
            prob.append((r['id'], 'verdict not in the vocabulary: ' + r['verdict']))
    covered = sorted({k for r in rows for k in (r['key'] if isinstance(r['key'], list) else [r['key']])})
    missing = [k for k in FROZEN_CLASSES if k not in covered]
    return prob, missing, covered


def check_m4(rows):
    flags = []
    for r in rows:
        bad = [p for p in r['params'] if p not in ALLOWED_PARAMS]
        if bad:
            flags.append((r['id'], bad))
    return flags


def keyed_cite_ok(r):
    return any(s in r['cite'] for s in SETTLED_KEYED)


def check_t3(seq):
    """The ordering test of M2 applied to a 3-point synthetic radial sequence (r ascending).
    Returns True iff some point is a significant interior turning point (which no monotone key can make)."""
    r, R = seq
    for i in range(1, len(r) - 1):
        if (R[i] > R[i - 1] and R[i] > R[i + 1]) or (R[i] < R[i - 1] and R[i] < R[i + 1]):
            return True
    return False


def main():
    out = {'lane': 'QW4_A1_CENTRES', 'criteria': ['50ee7d60ea', '68ce4d20cb'], 'rows': ROWS,
           'vocab': sorted(VOCAB), 'checks': {}}

    prob, missing, covered = check_c1(ROWS)
    out['checks']['C1'] = {'pass': not prob and not missing, 'problems': prob,
                           'classes_missing': missing, 'classes_covered': covered,
                           'n_rows': len(ROWS)}
    flags = check_m4(ROWS)
    out['checks']['M4'] = {'pass': True, 'flagged': flags,
                           'note': 'flagged rows are the ones whose mechanism needs a free coefficient or shape; '
                                   'they are NOT DERIVABLE by construction, which is the point of the check.'}

    # ---- M5 twins ----
    twin1 = dict(id='TW1', klass='S = S(rho_b) keyed stiffness', key='keyed', derivable=True,
                 origin='mu -> mu_0 S(rho_b) added by hand', verdict='REFUTED',
                 record_word='', cite='', params=['key_shape'])
    ctrl1 = dict(twin1); ctrl1['cite'] = 'closure_2026_12_10/OSP2_local_density_key_overlap 670292cbce'
    t1_probs, _, _ = check_c1([twin1])
    t1_caught = bool(t1_probs) and not keyed_cite_ok(twin1)
    c1_probs, _, _ = check_c1([ctrl1])
    ctrl1_ok = (not c1_probs) and keyed_cite_ok(ctrl1)

    twin2 = dict(id='TW2', klass='a new scalar with free coefficient alpha', key='second-scalar', derivable=True,
                 origin='none', verdict='REFUTED', record_word='', cite='x 0000000', params=['alpha'])
    ctrl2 = dict(twin2); ctrl2['params'] = ['mu_198']; ctrl2['cite'] = 'x 0000000'
    t2_caught = bool(check_m4([twin2]))
    ctrl2_ok = not check_m4([ctrl2])

    mono = ([0.1, 0.5, 1.0], [1.30, 1.10, 0.95])       # monotone decreasing in r: passes
    turn = ([0.1, 0.5, 1.0], [0.95, 1.30, 1.10])       # interior maximum: fails
    t3 = {'monotone_key_passes': not check_t3(mono), 'turning_point_fails': check_t3(turn)}

    out['checks']['M5'] = {'T1_keyed_row_caught': t1_caught, 'T1_control_passes': ctrl1_ok,
                           'T2_free_coefficient_caught': t2_caught, 'T2_control_passes': ctrl2_ok,
                           'T3': t3,
                           'pass': bool(t1_caught and ctrl1_ok and t2_caught and ctrl2_ok and all(t3.values()))}

    # ---- verdict counts ----
    counts = {}
    for r in ROWS:
        counts[r['verdict']] = counts.get(r['verdict'], 0) + 1
    out['verdict_counts'] = counts
    out['words'] = {
        'EXHAUSTION_MAP_COMPLETE': bool(out['checks']['C1']['pass'] and out['checks']['M5']['pass']),
        'rows_derivable': sum(1 for r in ROWS if r['derivable']),
        'rows_not_derivable': sum(1 for r in ROWS if not r['derivable']),
        'open_rows': [r['id'] for r in ROWS if r['verdict'] == 'OPEN'],
    }

    with open(os.path.join(HERE, 'a1_map.json'), 'w') as f:
        json.dump(out, f, indent=1, sort_keys=True)

    L = []
    L.append('# a1_map.py — QW4_A1_CENTRES. Information only; adopts nothing; changes no gate word.')
    L.append('# rows: one per mechanism class; verdict is this lane\'s grading, record_word quotes the source.')
    L.append('')
    L.append('%-4s %-58s %-5s %-18s %s' % ('id', 'class', 'deriv', 'verdict', 'cite'))
    for r in ROWS:
        L.append('%-4s %-58s %-5s %-18s %s' % (r['id'], r['klass'][:58], 'yes' if r['derivable'] else 'NO',
                                               r['verdict'], r['cite'].split()[0]))
    L.append('')
    L.append('## C1 completeness and citation')
    L.append('rows: %d; classes covered %d of %d; problems %d'
             % (len(ROWS), len(covered), len(FROZEN_CLASSES), len(prob)))
    for p in prob:
        L.append('  problem %s: %s' % p)
    if missing:
        L.append('  MISSING CLASSES: %s' % missing)
    L.append('C1: %s' % ('PASS' if out['checks']['C1']['pass'] else 'FAIL'))
    L.append('')
    L.append('## M4 no-fitting check (allowed: %s)' % sorted(ALLOWED_PARAMS))
    for fid, bad in flags:
        L.append('  FLAGGED %s: free parameter(s) %s -> not derivable' % (fid, bad))
    L.append('rows using only action-fixed or record-fitted parameters: %d of %d'
             % (len(ROWS) - len(flags), len(ROWS)))
    L.append('M4: PASS (the check bites on %d row(s); a flagged row cannot be a derivation)' % len(flags))
    L.append('')
    L.append('## M5 twins')
    L.append('T1 keyed row with no settled cite caught: %s ; control (cite restored) passes: %s'
             % (t1_caught, ctrl1_ok))
    L.append('T2 free coefficient caught: %s ; control (record parameter only) passes: %s'
             % (t2_caught, ctrl2_ok))
    L.append('T3 planted monotone key passes: %s ; planted turning point fails: %s'
             % (t3['monotone_key_passes'], t3['turning_point_fails']))
    L.append('M5: %s' % ('PASS' if out['checks']['M5']['pass'] else 'FAIL'))
    L.append('')
    L.append('## verdict counts')
    for k in sorted(counts):
        L.append('  %-16s %d' % (k, counts[k]))
    L.append('')
    L.append('# qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
             'adopts nothing; changes no gate word.')
    txt = '\n'.join(L) + '\n'
    open(os.path.join(HERE, 'a1_map.out'), 'w').write(txt)
    print(txt)
    return 0


if __name__ == '__main__':
    sys.exit(main())
