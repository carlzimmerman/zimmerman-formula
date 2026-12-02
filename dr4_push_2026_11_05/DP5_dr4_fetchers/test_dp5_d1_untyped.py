#!/usr/bin/env python3
"""DP5 departure D1 (2026-12-02, pre-data): offline test that fetch_nss_dr4 fetches the three A17 diagnostic tables that
have no solution_type column in DR4 (nss_masses, nss_multiplicity, optical_pair) without asking for that column, and
that the files it writes go through cut12_nss_union.run_a17 with the A17 readings. No archive query.

  python3 -B dr4_push_2026_11_05/DP5_dr4_fetchers/test_dp5_d1_untyped.py      exit 0 = all pass
  DP5_D1_MUTATE=1 ...   ignore the manifest's no_solution_type_tables (the old behaviour): must exit 1
"""
import sys, os, json, tempfile
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fetch_nss_dr4 as F
U = F.U
MUT = os.environ.get("DP5_D1_MUTATE", "")

# DR4 columns as saved at G1 (release_2026_12_02/datamodel/vosi_tables.xml), trimmed to what the queries name
SCHEMA = {
    "nss_masses": {"source_id"},
    "nss_multiplicity": {"source_id"},
    "optical_pair": {"source_id", "source_id_secondary", "acceleration_flag"},
}
for t in ("nss_acceleration_astro", "nss_multiple_orbits", "nss_non_linear_spectro", "nss_two_body_orbit", "nss_vim_fl"):
    SCHEMA[t] = {"source_id", "solution_type"}
SCHEMA["nss_resolved_pair"] = {"source_id", "source_id_secondary", "solution_type"}

c12 = {
    "counted_tables": ["nss_acceleration_astro", "nss_multiple_orbits", "nss_non_linear_spectro", "nss_resolved_pair",
                       "nss_two_body_orbit", "nss_vim_fl"],
    "excluded": {"nss_epoch_flags": "DataLink-only"},
    "two_source_tables": ["nss_resolved_pair", "optical_pair"],
    "diagnostic": {"uncounted_tables": ["nss_masses", "nss_multiplicity"], "optical_pair_table": "optical_pair",
                   "optical_pair_flag_column": "acceleration_flag"},
    "no_solution_type_tables": ["nss_masses", "nss_multiplicity", "optical_pair"],
    "solution_types_recorded": {"nss_resolved_pair": ["ResolvedPairFixed", "ResolvedPairLinear", "ResolvedPairAcceleration",
                                                      "ResolvedPairJerk", "DiverseAcceleration", "DiverseJerk"]},
    "readings": {"A17_primary": {"counted_tables": ["nss_acceleration_astro", "nss_multiple_orbits", "nss_non_linear_spectro",
                                                    "nss_resolved_pair", "nss_two_body_orbit", "nss_vim_fl"],
                                 "own_pair_exempt": {"nss_resolved_pair": ["ResolvedPairFixed", "ResolvedPairLinear"]}}},
}

ok = []
def chk(cond, msg):
    ok.append(bool(cond)); print(("PASS " if cond else "FAIL ") + msg)

untyped = set() if MUT == "1" else F.untyped_tables(c12)
tabs, two, extra = F.tables_to_fetch(c12)
chk(set(tabs) == set(SCHEMA), f"T1 tables fetched = 6 counted + 3 diagnostic ({len(tabs)})")

# a fake archive: refuses a query naming a column the DR4 table lacks, as the real one does
ids = np.array([11, 12, 13, 21, 22, 31], np.int64)
DATA = {"nss_two_body_orbit": [(13, None, "Orbital")], "nss_resolved_pair": [(21, 22, "ResolvedPairLinear")],
        "nss_masses": [(13, None, None)], "nss_multiplicity": [(31, None, None)], "optical_pair": [(11, 99, None)]}
def make_sync(table):
    def sync(q):
        cols = [c.strip()[2:] for c in q.split("SELECT ")[1].split(" FROM ")[0].split(",")]
        bad = [c for c in cols if c not in SCHEMA[table]]
        if bad:
            raise RuntimeError(f"archive: {table} has no column(s) {bad}")
        idc = q.split(" WHERE t.")[1].split(" IN ")[0]
        want = {int(x) for x in q.split(" IN (")[1].rstrip(")").split(",")}
        rows = [r for r in DATA.get(table, []) if (r[0] if idc == "source_id" else r[1]) in want]
        out = {"source_id": np.array([r[0] for r in rows], np.int64)}
        if "source_id_secondary" in cols:
            out["source_id_secondary"] = np.array([r[1] if r[1] is not None else -1 for r in rows], np.int64)
        if "solution_type" in cols:
            out["solution_type"] = np.array([r[2] or "" for r in rows], dtype="U40")
        if "acceleration_flag" in cols:
            out["acceleration_flag"] = np.zeros(len(rows))
        return out
    return sync

tmp = Path(tempfile.mkdtemp())
files, failed = {}, []
for t in tabs:
    cols = F.select_cols(t in two, extra.get(t, ()), t not in untyped)
    try:
        rows, _ = F.fetch_inlist(t, cols, t in two, ids, make_sync(t))
    except RuntimeError as e:
        failed.append(t); print("   ", e); continue
    p = tmp / f"{t}_ids.fits"; F.write_table(rows, p); files[t] = str(p)
chk(not failed, f"T2 every table's query names only columns DR4 has (failed: {failed})")
chk("solution_type" not in F.select_cols(False, (), False) and "solution_type" in F.select_cols(False),
    "T3 select_cols drops solution_type only when told")
if not failed:
    man = {"cut12_nss": dict(c12, id_files=files)}
    try:
        flags, rep = U.run_a17(man, [11, 21, 13], [12, 22, 31])
        r = flags["A17_primary"]
        chk(list(map(bool, r)) == [False, False, True],
            f"T4 run_a17 reads the files: own linear pair kept, pair with an orbit star rejected ({list(map(bool, r))})")
    except Exception as e:
        chk(False, f"T4 run_a17 raised {type(e).__name__}: {e}")
else:
    chk(False, "T4 run_a17 not reached")
print(f"{sum(ok)}/{len(ok)} checks pass" + (f" (DP5_D1_MUTATE={MUT})" if MUT else ""))
sys.exit(0 if all(ok) else 1)
