import json
from pathlib import Path
import sys
import numpy as np

repo = Path(sys.argv.pop())
source = repo / 'deepseek_push/AGENTS_2026_12_10/MUT2'
sys.path.insert(0, str(source))
import mut2_core as M

best = json.loads((source / 'member_chameleon_best.json').read_text())
committed = json.loads((source / 'mut2_final.json').read_text())
print('final keys', committed['final']['best'].keys(), flush=True)
for foot in M.FOOT:
    a0 = M.A0[foot]
    model = M.M1.g2_grade(best['scr'], foot, a0)
    probe = M.M1.g2_grade(best['scr'], foot, a0, full=False)
    assert model['chi2'] == probe['chi2']
    assert model['chi2_d'] <= 1 and model['S4_d'] <= 1 and model['EXT_d'] <= 1
    print(foot, json.dumps(model), flush=True)
print('shape-pass budget checked with committed common random numbers', flush=True)
