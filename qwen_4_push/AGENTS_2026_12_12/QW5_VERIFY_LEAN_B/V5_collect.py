#!/usr/bin/env python3
"""QW5_VERIFY_LEAN_B collect: sanitized rerun captures into the lane folder.

usage: python3 V5_collect.py <scratch_root> <repo_root>

Copies the rerun captures from <scratch_root> into this lane folder as V5_<tag>.out, with
the scratch root, the home directory and the repository root rewritten to <scratch>,
<home> and repo-relative text. NO number is changed by the rewrite; paths only.
Also writes V5_bridge_residuals.out (exact rational cross-interface residuals at u = 24/25).
"""
import os
import re
import sys
from fractions import Fraction as Fr

LANE = os.path.dirname(os.path.abspath(__file__))
TAGS = [('QW4_S12D_HELD', 'S12D', ['s12d_build.out', 's12d_axioms.out', 's12d_twins.out',
                                   's12d_anchors.out'], ['build', 'axioms', 'twins', 'anchors']),
        ('QW4_ELV1_CENTER', 'ELV1', ['qw4ec_build.out', 'qw4ec_axioms.out', 'qw4ec_twins.out',
                                     'qw4ec_anchors.out'], ['build', 'axioms', 'twins', 'anchors']),
        ('QW4_B7_NOVIKRUSAL', 'B7', ['qw4b7_build.out', 'qw4b7_axioms.out', 'qw4b7_twins.out',
                                     'qw4b7_anchors.out'], ['build', 'axioms', 'twins', 'anchors']),
        ('QW4_GAMMA_LIMIT', 'GL', ['qw4gl_build.out', 'qw4gl_axioms.out', 'qw4gl_twins.out',
                                   'qw4gl_anchors.out'], ['build', 'axioms', 'twins', 'anchors']),
        ('QW4_HEALTH_CONST', 'HC', ['qw4hc_build.out', 'qw4hc_axioms.out', 'qw4hc_twins.out',
                                    'qw4hc_anchors.out'], ['build', 'axioms', 'twins', 'anchors']),
        ('QW4_MOVING_ACTION', 'MOV', ['qw4_build.out', 'qw4_axioms.out', 'qw4_twins.out',
                                      'qw4_anchors.out'], ['build', 'axioms', 'twins', 'anchors']),
        ('QW4_A1_CENTRES', 'A1', ['qw4a1_build.out', 'qw4a1_axioms.out', 'qw4a1_twins.out',
                                  'qw4a1_anchors.out'], ['build', 'axioms', 'twins', 'anchors'])]


def san(t, scratch, repo):
    t = (t.replace(scratch, '<scratch>').replace(repo + '/', '')
          .replace(repo, '<repo>').replace(os.path.expanduser('~'), '<home>'))
    t = re.sub(r'/\S*?tmp\.[A-Za-z0-9]+', '<tmp>', t)   # mktemp object dir, name kept after it
    return t


def main():
    scratch, repo = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2])
    n = 0
    for L, tag, files, kinds in TAGS:
        for f, kind in zip(files, kinds):
            src = os.path.join(scratch, 'lanes', L, f)
            dst = os.path.join(LANE, 'V5_%s_%s.out' % (tag, kind))
            open(dst, 'w', encoding='utf-8').write(san(open(src, encoding='utf-8').read(),
                                                       scratch, repo))
            n += 1
    for f, tag in [('QW4_MOVING_ACTION.covariant_control.rerun.out', 'MOV_covariant_control'),
                   ('QW4_MOVING_ACTION.covariant_mutate_measure.rerun.out',
                    'MOV_covariant_mutate_measure'),
                   ('BRIDGE.check_bridge.rerun.out', 'BRIDGE_check_bridge'),
                   ('BRIDGE.bridge_examples.rerun.out', 'BRIDGE_bridge_examples'),
                   ('BRIDGE.strict_unheld.out', 'BRIDGE_strict_unheld'),
                   ('BRIDGE.strict_bridge.out', 'BRIDGE_strict_bridge'),
                   ('V5_audit.rerun.out', 'audit')]:
        src = os.path.join(scratch, 'captures', f)
        dst = os.path.join(LANE, 'V5_%s.out' % tag)
        open(dst, 'w', encoding='utf-8').write(san(open(src, encoding='utf-8').read(),
                                                   scratch, repo))
        n += 1
    # exact rational cross-interface residuals at u = 24/25 (Bridge addendum §10.5)
    u, b, x, q = Fr(24, 25), 200, 112, 118
    p = Fr(1, 1 + b * b * x * x)

    def resid(kind):
        C = q + u ** 2 / 2 if kind == 'frozen' else q + u ** 3 - u ** 4 / 4
        factor = Fr(1) if kind == 'frozen' else u ** 2
        other = u ** 2 if kind == 'frozen' else Fr(1)
        Q = C + p * x * x * factor
        return Q - C - p * x * x * other

    r1, r2 = resid('frozen'), resid('spherical')
    lines = ['# QW5_VERIFY_LEAN_B Bridge cross-interface residuals at u = 24/25 (exact rationals).',
             '# Interface "frozen" carries Q-C = p*x^2; "spherical" carries Q-C = p*x^2*u^2, s = 1-u.',
             '# Each row evaluates one interface against the OTHER interface identity: nonzero = the',
             '# two interfaces are discriminated at the frozen interior point.',
             'frozen    vs spherical identity: %s = %.6e' % (r1, float(r1)),
             'spherical vs frozen    identity: %s = %.6e' % (r2, float(r2)),
             '# both nonzero: %s' % (r1 != 0 and r2 != 0),
             'qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never',
             'pooled; adopts nothing; changes no gate word.']
    open(os.path.join(LANE, 'V5_bridge_residuals.out'), 'w', encoding='utf-8').write(
        '\n'.join(lines) + '\n')
    n += 1
    print('collected %d captures into the lane folder (paths sanitized, numbers unchanged)' % n)


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('usage: python3 V5_collect.py <scratch_root> <repo_root>')
    main()
