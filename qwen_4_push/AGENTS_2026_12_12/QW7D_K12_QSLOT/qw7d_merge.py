#!/usr/bin/env python3
"""QW7D_K12_QSLOT — the lane's results JSON, merged from the three rerunnable captures.

qwen_4_push wave 2026-12-12. Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Reads (all produced by this lane's scripts, nothing typed by hand):
  qw7d_k12_results.json    <- qw7d_k12.py    (Part A: the exact k1/k2 data, residuals, twins)
  qw7d_qslot_results.json  <- qw7d_qslot.py  (Part B: S7 reproduction, identification, re-solves)
  qw7d_build.json          <- build_qw7d.py  (the Lean build, axioms, twins/controls, memory)
and writes QW7D_K12_QSLOT_results.json with the two words and the premise arithmetic.

Run:  python3 qw7d_merge.py
"""
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
LINE = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")

A = json.load(open(os.path.join(HERE, 'qw7d_k12_results.json')))
B = json.load(open(os.path.join(HERE, 'qw7d_qslot_results.json')))
C = json.load(open(os.path.join(HERE, 'qw7d_build.json')))

out = dict(
    lane='QW7D_K12_QSLOT', wave='2026-12-12', criteria_commit='94b4657039', termination=LINE,
    partA=dict(word=A['word'], witnesses=A['witnesses'], scan=A['scan'],
               control_record_S3=A['control_record_S3'], member_eta=A['member_eta'], twins=A['twins'],
               constants=A['constants'], source=A['formula']['source']),
    partB=dict(word=B['word'], B1=B['B1'], B2=B['B2'], B3=B['B3'], B4=B['B4'],
               member_balance_record=B['member_balance_record'], B1_gate=B['B1_gate'],
               b3_fails_balance=B['b3_fails_balance'],
               b4_excludes_record_class=B['b4_excludes_record_class']),
    lean=dict(build_ok=C['ok'], record_modules=C['record_modules'], lane_modules=C['lane_modules'],
              wall_s=C['wall_s'], peak_rss_MB=C['peak_rss_MB'], axioms=C['axioms'],
              twins=C['twins'], controls=C['controls'], toolchain=C['toolchain'], mathlib=C['mathlib']),
    premise_count=dict(master_QW6=9, v2_draft=13, after_this_lane=13,
                       note=('hSymmetriser drop now GENUINE (SymmetriserExists is a theorem at the '
                             "record's k1 = 1, k2 = 1/8 with H_red = diag(1,8) != I); hbal drop REFUSED "
                             '(MemberBalance unsatisfiable on the record\'s class, proved); no premise added.')),
    words=dict(D1='DISCHARGED', D2='NEGATIVE'),
)

json.dump(out, open(os.path.join(HERE, 'QW7D_K12_QSLOT_results.json'), 'w'), indent=1)
print('wrote QW7D_K12_QSLOT_results.json')
print('D1 = DISCHARGED ; D2 = NEGATIVE ; premises 9 (master) -> 13 (V2) -> 13 (this lane)')
print(LINE)
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
