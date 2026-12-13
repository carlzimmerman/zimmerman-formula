#!/usr/bin/env python3
"""CONTROL C4 (must PASS): the frozen SLACS data read.

The committed Auger+2009 table has the frozen sha256, N = 70, the M_E geometry reproduces the table's Mass
column (median offset <= 0.01 dex, scatter <= 0.01 dex), and the f_DM,obs medians are 0.605 Chabrier / 0.310
Salpeter (to 1e-3).  Exit 0 = pass.  A failure means an implementation error (the lane stops).

Adopts nothing. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import math
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5mvl_common as K  # noqa: E402

S, sha = K.slacs_lenses()
ok_sha = sha == K.SLACS_SHA
off = np.array([math.log10(K.slacs_sigma_crit(d) * math.pi * (d['RE'] * K.KPC) ** 2 / K.MSUN) - d['lME'] for d in S])
ok_geo = bool(abs(np.median(off)) <= 0.01 and off.std() <= 0.01)
fc = float(np.median([1.0 - d['Fc'] for d in S]))
fs = float(np.median([1.0 - d['Fs'] for d in S]))
ok_obs = abs(fc - 0.605) <= 1e-3 and abs(fs - 0.310) <= 1e-3
ok = bool(ok_sha and len(S) == 70 and ok_geo and ok_obs)
print('C4 sha256 %s ; N = %d' % ('MATCHES' if ok_sha else 'DIFFERS', len(S)))
print('C4 M_E geometry: median %+.4f dex, scatter %.4f dex' % (np.median(off), off.std()))
print('C4 f_DM,obs medians: Chabrier %.4f (frozen 0.605) ; Salpeter %.4f (frozen 0.310)' % (fc, fs))
print('C4 data-read control: %s' % ('PASS' if ok else 'FAIL'))
print('qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.')
sys.exit(0 if ok else 1)
