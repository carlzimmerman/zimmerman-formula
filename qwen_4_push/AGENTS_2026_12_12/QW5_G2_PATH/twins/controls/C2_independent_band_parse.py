#!/usr/bin/env python3
"""CONTROL C2 (must run and pass): an independent parse of FREEZE.md's G2 row agrees with the claims.

Reads the band and the deciding number straight from the record text with its own regex (no qw5g2_common
claims table), and compares with the frozen claims and with G2A1's membership bits. Exit 0 iff they agree.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import re
import sys
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
REPO = LANE.parents[2]
sys.path.insert(0, str(LANE / 'scripts'))
import qw5g2_common as C  # noqa: E402


def main():
    txt = re.sub(r'\s+', ' ', (REPO / 'closure_2026_12_08/FRZ1_record_freeze/FREEZE.md').read_text())
    # independent parse: the four band numbers and the deciding gamma_v
    nums = re.findall(r'\(([\d.]+)-([\d.]+) can, ([\d.]+)-([\d.]+) alt\)', txt)
    gv = re.findall(r'gamma_v - 1 = ([\d.eE+-]+)', txt)
    if not nums or not gv:
        print('C2: could not parse the G2 row')
        return 1
    can = (float(nums[0][0]), float(nums[0][1]))
    alt = (float(nums[0][2]), float(nums[0][3]))
    g = float(gv[0])
    ok = ((can == C.GENUINE['band']['canonical']) and (alt == C.GENUINE['band']['alt'])
          and abs(g - C.GENUINE['form_b']['gamma_v_minus_1_at_20kAU']) <= 1e-12)
    # membership bits, recomputed from the independent parse only
    bits = {'canonical': 1.0 + g >= can[0], 'alt': 1.0 + g >= alt[0]}
    print('C2: FREEZE parse band %s / %s, gamma_v-1 %s; claims agree %s; form B in band %s'
          % (can, alt, g, ok, bits))
    return 0 if ok and not any(bits.values()) else 1


if __name__ == '__main__':
    rc = main()
    print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; '
          'adopts nothing; changes no gate word.')
    sys.exit(rc)
