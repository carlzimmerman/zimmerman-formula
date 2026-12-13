#!/usr/bin/env python3
"""QW7_G10C_IMF_CEILING - materialise and run the twins (T1-T3) and the twin controls (C8-C11).

twins/           three content twins; each MUST BE CAUGHT (exit 1) when its frozen gate fires.
twins/controls/  four controls; each MUST PASS (exit 0), so that "the check rejects everything" is excluded.

Each script is standalone and imports qw7ic_common read-only, so a twin's firing quantity is printed by
the twin itself.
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
import sys
from pathlib import Path
import numpy as np
sys.path.insert(0, str(next(q / 'scripts' for q in Path(__file__).resolve().parents if (q / 'scripts').is_dir())))
import qw7ic_common as C

LENS, SHA = C.Q5.slacs_lenses()

def verdict(gate_ok, msg):
    """A TWIN is CAUGHT (exit 1) when the frozen gate FIRES, i.e. when gate_ok is False."""
    print(msg)
    print('GATE ' + ('PASSES -> twin NOT caught (STATEMENT FALSE)' if gate_ok else 'FIRES -> twin caught (exit 1)'))
    sys.exit(0 if gate_ok else 1)
'''

TWINS = {
 'T1_imf_swapped_no_identity.py': '''
# T1  the IMF is swapped WITHOUT the identity: the record's Chabrier f = 1 ceiling (41.89%) is declared
#     IMF-independent and therefore reused as the Salpeter arm.  The naive test would CREDIT a pass
#     (41.89% >= 31.0%); the frozen identity check must reject it.
f_shared = 0.418865                      # the record's f = 1 ceiling, Chabrier column, c|canonical
naive_ok = f_shared >= C.TARGET_SAL
res = C.identity_residual(f_shared, f_shared)
print('T1  f_Salpeter := f_Chabrier = %.5f (the IMF is swapped, the identity is not applied)' % f_shared)
print('    naive test "does the Salpeter arm reach 31.0%%?": %.5f >= %.4f -> %s (would CREDIT a pass)'
      % (f_shared, C.TARGET_SAL, 'YES' if naive_ok else 'no'))
print('    frozen identity residual_A = f_Chab - (1-(1-f_Salp)/1.75) = %+0.5f (band %.2f) -> %s'
      % (res, C.BAND, C.pair_verdict(f_shared, f_shared)))
verdict(abs(res) <= C.BAND, 'T1 gate |identity residual| <= 0.05:')
''',
 'T2_f1_unconcentrated.py': '''
# T2  f = 1 with an UNCONCENTRATED profile: the whole 5.41 share is spread over the whole inner region
#     (Plummer scale = L = 0.12 x_ta) and the claim "f = 1 means f_DM = 1" must be rejected.
key = 'c|canonical'
v, foot = key.split('|')
m = C.Q5.member_stored(v, foot)
inner, der, meta = C.f1_profile(m, 1.0, scale=float(m['u1']))
R = C.radii(m, foot, 'salpeter', LENS)
f_spread = C.med(C.f_of_m(C.project_lane(m, inner, der, R)))
inner0, der0, meta0 = C.f1_profile(m, 1.0)
f_record = C.med(C.f_of_m(C.project_lane(m, inner0, der0, R)))
print('T2  f = 1, Plummer scale = L = %.4f (unconcentrated): Salpeter f_DM = %.5f' % (meta['scale'], f_spread))
print('    the same f = 1 at the record scale 1/eta = %.6f gives %.5f; |p| at the record scale %0.4f'
      % (meta0['scale'], f_record, C.TC.solve_cell(m, inner0)['grids'][-1]['max_abs_p']))
print('    "f = 1 => f_DM = 1" is FALSE: the saturating fraction is the 5.41 charge share, and the')
print('    resulting f_DM depends on WHERE inside L the charge sits (%.5f vs %.5f).' % (f_spread, f_record))
verdict(f_spread >= 0.80, 'T2 gate f_DM(unconcentrated f=1) >= 0.80, i.e. the twin claim f=1 => f_DM=1:')
''',
 'T3_chabrier_arm_physical.py': '''
# T3  the Chabrier arm 30.478% treated as a physical f_DM: the identity-floor check must reject it.
f_c = 0.30477638825728637                # QW6 alt Chabrier, n = 2.5 (the committed 30.478%)
fs = C.salp_from_chab(f_c)
print('T3  f_Chabrier = %.6f treated as physical (the QW6 alt Chabrier arm, 30.478%%)' % f_c)
print('    identity floor 1 - 1/1.75 = %.7f ; measured %.6f -> %s' % (C.FLOOR, f_c, C.floor_verdict(f_c)))
print('    the Salpeter partner it implies: f_Salpeter = 1 - 1.75(1 - f_Chab) = %+0.6f' % fs)
print('    a negative Salpeter fraction means M_*,Salpeter > M_E: no non-negative dark fraction exists.')
verdict(C.floor_verdict(f_c) == 'ABOVE-FLOOR', 'T3 gate f_Chabrier >= 1 - 1/1.75:')
''',
}

CONTROLS = {
 'C8_identity_accepts_true_pair.py': '''
# C8  the identity check must ACCEPT the true data pair: it is not a rubber stamp that rejects everything.
res = C.identity_residual(C.TARGET_CHAB, C.TARGET_SAL)
print('C8  data pair (0.605 Chabrier, 0.310 Salpeter): residual_A = %+0.7f -> %s'
      % (res, C.pair_verdict(C.TARGET_CHAB, C.TARGET_SAL)))
verdict(abs(res) <= C.BAND, 'C8 gate |residual_A| <= 0.05:')
''',
 'C9_B_relation_accepts_model_pair.py': '''
# C9  the DEFINITION-B relation must ACCEPT the model's own f = 1 pair (it is a real relation, not a stamp).
f1c, f1s = 0.418865, 0.301943
fB = C.salp_from_chab_B(f1c)
print('C9  model f = 1 pair (%.5f Chabrier, %.5f Salpeter): B image %.5f, residual %+0.5f -> %s'
      % (f1c, f1s, fB, f1s - fB, 'CONSISTENT' if abs(f1s - fB) <= C.BAND else 'INCONSISTENT'))
verdict(abs(f1s - fB) <= C.BAND, 'C9 gate |residual_B| <= 0.05:')
''',
 'C10_record_ceiling_reproduced.py': '''
# C10  the record's f = 1 ceiling reproduced through the lane's own projector (K4 in one cell).
key = 'c|canonical'
v, foot = key.split('|')
m = C.Q5.member_stored(v, foot)
inner, der, meta = C.f1_profile(m, 1.0)
R = C.radii(m, foot, 'chabrier', LENS)
got = C.med(C.f_of_m(C.project_lane(m, inner, der, R)))
ref = 0.4188649580
print('C10 f = 1 %s Chabrier: lane %.10f vs astra committed %.10f (diff %.2e)' % (key, got, ref, abs(got - ref)))
verdict(abs(got - ref) <= 1e-6, 'C10 gate |lane - astra| <= 1e-6:')
''',
 'C11_budget_bounds_class_max.py': '''
# C11  the ordering control: the budget bound must EXCEED the witnessed class maximum, and the class
#      maximum must exceed the target (a ceiling that cannot hold its own witness is a bug).
fmax = 0.823570
print('C11 budget bound 5.41/6.41 = %.6f ; witnessed class maximum (alt, m|alt s=0.070) = %.6f ; target 0.310'
      % (C.BUDGET, fmax))
print('    budget >= witnessed maximum: %s ; witnessed maximum >= target: %s'
      % (C.BUDGET >= fmax, fmax >= C.TARGET_SAL))
verdict(C.BUDGET >= fmax and fmax >= C.TARGET_SAL, 'C11 gate budget >= max >= target:')
''',
}


def materialise(base, table):
    out = {}
    for name, body in table.items():
        p = base / name
        p.write_text(HEAD + body + '\n# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.\n')
        out[name] = p
    return out


def run(paths, expect):
    res = {}
    for name, p in paths.items():
        proc = subprocess.run([sys.executable, str(p)], capture_output=True, text=True)
        caught = proc.returncode == 1 and 'GATE FIRES' in proc.stdout
        survived = proc.returncode == 0 and 'GATE PASSES' in proc.stdout
        ok = caught if expect else survived
        res[name] = dict(exit=proc.returncode, expected='1 (caught)' if expect else '0 (pass)',
                         ok=bool(ok), stdout=proc.stdout.strip().splitlines()[-2:], stderr=proc.stderr[-300:])
        print('\n%s  -> exit %d (%s) %s' % (name, proc.returncode,
                                            'CAUGHT' if caught else ('PASSED' if survived else 'ERRORED'),
                                            'OK' if ok else 'WRONG'))
        for line in proc.stdout.strip().splitlines():
            print('    ' + line)
        if not ok:
            print('    STDERR: ' + proc.stderr.strip()[-400:])
    return res


print('=' * 112)
print('QW7_G10C_IMF_CEILING  ·  twins T1-T3 (each MUST fail on content) and controls C8-C11 (each MUST pass)')
print('=' * 112)
tw = run(materialise(TW, TWINS), expect=True)
ct = run(materialise(CT, CONTROLS), expect=False)
nt = sum(1 for v in tw.values() if v['ok'])
nc = sum(1 for v in ct.values() if v['ok'])
print('\nTWINS: %d/%d caught ; CONTROLS: %d/%d pass' % (nt, len(tw), nc, len(ct)))
print('T0: every twin must exit 1 -> %s' % (nt == len(tw)))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
(LANE / '_scratch').mkdir(exist_ok=True)
(LANE / '_scratch' / 'twins.json').write_text(json.dumps(dict(twins=tw, controls=ct,
                                                              all_ok=bool(nt == len(tw) and nc == len(ct))),
                                                         indent=1))
sys.exit(0 if (nt == len(tw) and nc == len(ct)) else 1)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
