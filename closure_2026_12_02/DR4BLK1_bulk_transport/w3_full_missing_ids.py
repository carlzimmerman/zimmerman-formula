#!/usr/bin/env python3
"""DR4BLK1 W3, before the full C7 comparison: are the local-extract sources missing from the ARCHIVE neighbours file the
same (pair_id, comp, source_id) entries that DP10 classed as ESA-added for the BULK neighbours file?

Read-only. Uses DP10's own classifier (dr4_push_2026_11_05/DP10_cone_missing_check/b1_check.py, imported unmodified) and
the fetcher's own plan (plan_pairs) and in-cone list (q1_pilot_ranges.local_in_cones), exactly as b1_check.main does.
DP10 wrote counts only (DP10_check_bulk_EARLY.json), so its id list is rebuilt here by the same code on the bulk file,
and also checked against the list the bulk manifest records (local_extract_missing_ids). No network; no cut; no statistic.
TWIN (W3FM_MUTATE=1): one entry is dropped from the archive list before the comparison; the word must change.
Usage: python3 -I -B w3_full_missing_ids.py STAGE_A PAIRS_CSV ARCHIVE_FITS BULK_FITS BULK_MANIFEST OUT_JSON"""
import sys, os, json
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep" / "dr4_ready_1"))
sys.path.insert(0, str(REPO / "dr4_push_2026_11_05" / "DP10_cone_missing_check"))
import b1_check as B
MUT = os.environ.get("W3FM_MUTATE", "")


def have_set(path):
    from astropy.table import Table
    E = Table.read(path)
    return set(zip(np.asarray(E["pair_id"], np.int64).tolist(), np.asarray(E["comp"], np.int64).tolist(), np.asarray(E["source_id"], np.int64).tolist())), len(E)


def main():
    stage_a, pairs_csv, fa, fb, mb, out = sys.argv[1:7]
    import dr4_archive_fetch as F
    import q1_pilot_ranges as Q1
    spec, _ = F.load_spec("dr4_all_source")
    P = F.plan_pairs(stage_a, pairs_csv, spec)
    loc = Q1.local_in_cones(P)
    ha, na = have_set(fa)
    miss_a = set(x for x in loc if x not in ha)
    del ha
    hb, nb = have_set(fb)
    miss_b = set(x for x in loc if x not in hb)
    del hb
    if MUT == "1" and miss_a:
        miss_a.discard(sorted(miss_a)[0])
    man = set(tuple(int(v) for v in t) for t in json.loads(Path(mb).read_text())["local_extract_missing_ids"])

    def cls_counts(s):
        sid = np.array([m[2] for m in s], np.int64)
        c = B.classify(sid)
        return {k: int((c == k).sum()) for k in ("main", "env", "crowded")}, {k: int(len(np.unique(sid[c == k]))) for k in ("main", "env", "crowded")}
    ca, ua = cls_counts(miss_a); cb, ub = cls_counts(miss_b)
    ids_a = set(m[2] for m in miss_a); ids_b = set(m[2] for m in miss_b)
    same = miss_a == miss_b == man
    rep = dict(
        word="SAME ENTRIES" if same else "ENTRIES DIFFER",
        n_in_cone_entries=len(loc), archive_rows=na, bulk_rows=nb,
        archive_missing_entries=len(miss_a), bulk_missing_entries_dp10_rebuilt=len(miss_b), bulk_manifest_listed_entries=len(man),
        entries_in_common_archive_bulk=len(miss_a & miss_b), entries_archive_only=sorted(miss_a - miss_b)[:50], entries_bulk_only=sorted(miss_b - miss_a)[:50],
        n_entries_archive_only=len(miss_a - miss_b), n_entries_bulk_only=len(miss_b - miss_a),
        bulk_rebuilt_equals_bulk_manifest_list=(miss_b == man),
        unique_source_ids_archive=len(ids_a), unique_source_ids_bulk=len(ids_b), unique_source_ids_in_common=len(ids_a & ids_b),
        source_ids_archive_only=sorted(ids_a - ids_b)[:50], source_ids_bulk_only=sorted(ids_b - ids_a)[:50],
        dp10_classes_archive=dict(entries=ca, unique_ids=ua), dp10_classes_bulk=dict(entries=cb, unique_ids=ub),
        mutate=MUT or None,
        note="DP10 (b1_check.classify) applied unmodified; transport check only; no cut, no statistic, no science word")
    txt = json.dumps(rep, indent=1)
    print(txt)
    Path(out).write_text(txt + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
