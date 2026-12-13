#!/usr/bin/env python3
"""Control C4 · data read (MUST PASS; exit 0).

The committed Auger+2009 SLACS table carries the frozen sha256, N = 70, the M_E geometry and the frozen
f_DM,obs medians 0.605 / 0.310.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LANE = HERE.parent.parent
sys.path.insert(0, str(LANE / 'scripts'))
import qw5lq_common as L  # noqa: E402

S, sha = L.K.slacs_lenses()
ok_sha = sha == L.K.SLACS_SHA
off = np.array([math.log10(L.K.slacs_sigma_crit(d) * math.pi * (d['RE'] * L.KPC) ** 2 / L.MSUN) - d['lME'] for d in S])
ok_geo = abs(np.median(off)) <= 0.01 and off.std() <= 0.01
fobs_c = float(np.median(1.0 - np.array([d['Fc'] for d in S], float)))
fobs_s = float(np.median(1.0 - np.array([d['Fs'] for d in S], float)))
ok_obs = abs(fobs_c - 0.605) <= 1e-3 and abs(fobs_s - 0.310) <= 1e-3
ok = bool(ok_sha and len(S) == 70 and ok_geo and ok_obs)
print('C4 sha256 %s ; N = %d ; M_E median %+.4f dex scatter %.4f dex ; f_obs %.4f / %.4f -> %s'
      % ('MATCHES' if ok_sha else 'DIFFERS', len(S), np.median(off), off.std(), fobs_c, fobs_s,
         'PASS' if ok else 'FAIL'))
sys.exit(0 if ok else 2)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
