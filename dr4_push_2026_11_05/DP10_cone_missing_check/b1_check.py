#!/usr/bin/env python3
"""DP10 (owner decision 2026-12-02d section 1): is a cone fetch's "missing local-extract sources" warning explained?

The fetch (`dr4_archive_fetch.run_fetch`) counts base-extract (stage A) sources inside the exact cones that the fetched
cones do not contain, and marks the fetch "do not use" if any. The owner decided: the fetch is used if EVERY missing source
is one of ESA's sources added to gaia_source from the source-environment or crowded-field processing, identified by its
source_id layout; any other missing source stops the chain at G7.

Layout (as read from ESA's DR4 gaia_source page by the G1/chain audits; ESA numbers bits from 1): component number in
bits 1-7 = source_id & 127 (nonzero for a source-environment child); processing code in bits 33-35 =
(source_id >> 32) & 7 (6 = crowded field). Confirm on the first DR4 rows (--layout-report) before applying.

  python3 -B b1_check.py --stage-a stage_A.npz --pairs-csv pairs.csv [--neighbours neighbours.fits] --out-json out.json
      --plan-only (no --neighbours): classify ALL in-cone base sources (predicts the outcome before the fetch)
  python3 -B b1_check.py --layout-report --stage-a stage_A.npz         counts of each layout class in the base extract
Exit: 0 = usable (none missing, or all explained); 4 = STOP (unexplained missing sources); 0 for plan-only / report.
B1_MUTATE=1: the classifier explains nothing (twin: must STOP on a planted explained source).
"""
import sys, os, json, argparse
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np

REPO = Path(__file__).resolve().parents[2]
READY = REPO / "prep_2026" / "gaia_dr4_prep" / "dr4_ready_1"
sys.path.insert(0, str(READY))
MUT = os.environ.get("B1_MUTATE", "")


def classify(sid):
    """'env' (source-environment child), 'crowded' (processing code 6) or 'main', per source_id (int64 array)."""
    sid = np.asarray(sid, np.int64)
    if MUT == "1":
        return np.array(["main"] * len(sid), dtype=object)
    comp = sid & 127
    code = (sid >> 32) & 7
    out = np.array(["main"] * len(sid), dtype=object)
    out[code == 6] = "crowded"
    out[comp != 0] = "env"
    return out


def layout_report(stage_a):
    S = np.load(stage_a)
    sid = S["source_id"].astype(np.int64)
    cls = classify(sid)
    code = (sid >> 32) & 7
    rep = dict(n=int(len(sid)), by_class={k: int((cls == k).sum()) for k in ("main", "env", "crowded")},
               by_processing_code={int(c): int((code == c).sum()) for c in np.unique(code)},
               pixel_min=int((sid >> 35).min()), pixel_max=int((sid >> 35).max()), level12_max=12 * 4 ** 12 - 1)
    if "ruwe" in S.files:
        r = S["ruwe"].astype(float)
        flagged = cls != "main"
        rep["flagged_with_finite_ruwe"] = int(np.isfinite(r[flagged]).sum())
        rep["note_ruwe"] = "ESA: ruwe is null for source-environment / crowded-field astrometry; flagged ids with a finite ruwe mean the masks are wrong"
    return rep


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage-a", required=True)
    ap.add_argument("--pairs-csv")
    ap.add_argument("--neighbours")
    ap.add_argument("--spec", default="dr4_all_source")
    ap.add_argument("--layout-report", action="store_true")
    ap.add_argument("--out-json")
    a = ap.parse_args(argv)
    if a.layout_report:
        rep = layout_report(a.stage_a)
        print(json.dumps(rep, indent=1))
        if a.out_json:
            Path(a.out_json).write_text(json.dumps(rep, indent=1) + "\n")
        return 0
    import dr4_archive_fetch as F
    import q1_pilot_ranges as Q1
    spec, _ = F.load_spec(a.spec)
    P = F.plan_pairs(a.stage_a, a.pairs_csv, spec)
    loc = Q1.local_in_cones(P)
    if a.neighbours:
        from astropy.table import Table
        E = Table.read(a.neighbours)
        have = set(zip(np.asarray(E["pair_id"], np.int64).tolist(), np.asarray(E["comp"], np.int64).tolist(),
                       np.asarray(E["source_id"], np.int64).tolist()))
        miss = [x for x in loc if x not in have]
        mode = "fetch"
    else:
        miss = list(loc)
        mode = "plan-only (all in-cone base sources)"
    sids = np.array([m[2] for m in miss], np.int64)
    cls = classify(sids)
    counts = {k: int((cls == k).sum()) for k in ("main", "env", "crowded")}
    uniq = {k: int(len(np.unique(sids[cls == k]))) for k in counts}
    if a.neighbours:
        verdict = "USABLE: none missing" if not miss else ("USABLE: all missing sources explained (ESA-added)" if counts["main"] == 0
                                                          else "STOP: unexplained missing sources (decision 2026-12-02d)")
    else:
        verdict = "PLAN-ONLY: a fetch would miss at most the env/crowded entries below; main entries are expected to be fetched"
    rep = dict(mode=mode, n_in_cone_entries=len(loc), n_entries_considered=len(miss), entries_by_class=counts,
               unique_ids_by_class=uniq, verdict=verdict, mutate=MUT or None,
               unexplained_examples=[int(x) for x in sids[cls == "main"][:20]] if a.neighbours else [])
    print(json.dumps(rep, indent=1))
    if a.out_json:
        Path(a.out_json).write_text(json.dumps(rep, indent=1) + "\n")
    return 4 if verdict.startswith("STOP") else 0


if __name__ == "__main__":
    sys.exit(main())
