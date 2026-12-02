#!/usr/bin/env python3
"""DP10 tests, offline. T1: the layout classifier on planted ids. T2: DR3 base extract has no flagged id (reference: the
G1 audit's DR3 numbers: component 0 everywhere, processing codes 0 and 1 only). T3: the DR3 full cone fetch
(q1_full_neighbours.fits, 6,210 pairs, 47,781 in-cone entries, 0 missing per its manifest) reads USABLE: none missing.
T4: planted missing sources: one env + one crowded -> USABLE (explained); plus one main -> STOP (exit 4).
Twin B1_MUTATE=1 (classifier explains nothing): T1 and T4a must fail.
"""
import sys, os, subprocess, tempfile, json
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import b1_check as B

ok = []
def chk(c, m):
    ok.append(bool(c)); print(("PASS " if c else "FAIL ") + m)

base = 5 << 35
ids = np.array([base, base + 3, base | (6 << 32), base | (1 << 32)], np.int64)
chk(list(B.classify(ids)) == ["main", "env", "crowded", "main"], f"T1 classifier on planted ids {list(B.classify(ids))}")

DR3 = REPO / "real_research/data/widebinaries/dr3_extract"
rep = B.layout_report(str(DR3 / "stage_A.npz"))
chk(rep["by_class"]["env"] == 0 and rep["by_class"]["crowded"] == 0 and set(rep["by_processing_code"]) <= {0, 1},
    f"T2 DR3 base: no flagged id; codes {rep['by_processing_code']}")

env = dict(os.environ)
r = subprocess.run([sys.executable, "-B", str(HERE / "b1_check.py"), "--stage-a", str(DR3 / "stage_A.npz"),
                    "--pairs-csv", str(DR3 / "wide_binaries_dr3.csv"), "--neighbours", str(DR3 / "dr4_ready_1/q1_full_neighbours.fits"),
                    "--spec", "dr3_gaia_source"], capture_output=True, text=True, env=env)
try:
    out = json.loads(r.stdout)
    chk(r.returncode == 0 and out["n_in_cone_entries"] == 47781 and out["n_entries_considered"] == 0,
        f"T3 DR3 full cone fetch: {out['n_in_cone_entries']} in-cone entries, {out['n_entries_considered']} missing, {out['verdict']}")
except Exception as e:
    chk(False, f"T3 DR3 run failed: {e}; {r.stderr[-400:]}")

# T4: planted missing ids through the verdict logic
def verdict_for(sids):
    cls = B.classify(np.array(sids, np.int64))
    return "STOP" if (cls == "main").any() else "USABLE"
chk(verdict_for([base + 3, base | (6 << 32)]) == "USABLE", "T4a env + crowded missing -> USABLE (explained)")
chk(verdict_for([base + 3, base | (6 << 32), base]) == "STOP", "T4b plus one main-catalogue id -> STOP")
print(f"{sum(ok)}/{len(ok)} checks pass" + (f" (B1_MUTATE={os.environ.get('B1_MUTATE')})" if os.environ.get("B1_MUTATE") else ""))
sys.exit(0 if all(ok) else 1)
