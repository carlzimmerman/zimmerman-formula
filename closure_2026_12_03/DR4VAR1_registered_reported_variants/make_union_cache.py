#!/usr/bin/env python3
"""DR4VAR1: union of the on-disk DR4 stage-G correlation caches (read-only inputs) into one file in out/.
Checks that an id present in several caches carries identical values (one DR4 gaia_source value per id).
usage: python3 -I -B make_union_cache.py OUT.npz   (from the repo root)"""
import sys, glob, json
import numpy as np

COLS = ("parallax_pmra_corr", "parallax_pmdec_corr")
files = sorted(set(glob.glob("real_research/data/widebinaries/dr4_extract/**/stage_G_corr*.npz", recursive=True)
                   + glob.glob("real_research/data/widebinaries/dr4_extract_bulk/**/stage_G_corr*.npz", recursive=True)))
files = [f for f in files if "dr4cs1" not in f and "/dr3_" not in f]  # sf1 dr3_* folders hold DR3 rehearsal caches
sid, vals = [], {c: [] for c in COLS}
for f in files:
    z = np.load(f)
    sid.append(np.asarray(z["source_id"], np.int64))
    for c in COLS:
        vals[c].append(np.asarray(z[c], float))
sid = np.concatenate(sid)
v = {c: np.concatenate(vals[c]) for c in COLS}
order = np.lexsort((v[COLS[1]], v[COLS[0]], sid))
sid_s = sid[order]
u, first, counts = np.unique(sid_s, return_index=True, return_counts=True)
conflicts = 0
for c in COLS:
    vs = v[c][order]
    last = first + counts - 1
    same = (vs[first] == vs[last]) | (np.isnan(vs[first]) & np.isnan(vs[last]))
    conflicts += int((~same).sum())
out = {"source_id": u}
for c in COLS:
    out[c] = v[c][order][first]
np.savez(sys.argv[1], **out)
print(json.dumps(dict(n_files=len(files), n_rows_in=int(len(sid)), n_unique_ids=int(len(u)), value_conflicts=conflicts,
                      files=[f.split("widebinaries/")[1] for f in files]), indent=1))
