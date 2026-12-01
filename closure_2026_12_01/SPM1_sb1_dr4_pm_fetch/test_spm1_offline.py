#!/usr/bin/env python3
"""SPM1 T1 (criteria 8f257831ae): offline checks of the A2.1 / A2.2 / A2.3 logic on synthetic tables. No network.
  python3 -B test_spm1_offline.py [--mutate 1|2]      (twins: each must make this exit 1)
kappa = 1/2 FITTED; not theory closed.
"""
import sys, os, math, tempfile
sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import spm1_fetch_pm as S

if "--mutate" in sys.argv: S.MUTATE = int(sys.argv[sys.argv.index("--mutate") + 1])
res = []
def check(name, ok): res.append(ok); print(f"[{'PASS' if ok else 'FAIL'}] {name}")
pm = lambda x: {k: float(x) for k in S.PM5}
nan = float("nan")
BIG = 6917528443525529728                     # a 19-digit Gaia id; float64 would change it

# A2.1
xr = {1: [(11, 5.0, 0.1), (12, 2.0, 0.3)],             # nearest wins -> 12
      2: [(21, 3.0, 0.5), (22, 3.0, -0.2)],            # tie on distance -> smallest |mag diff| -> 22
      3: [(31, 1.0, 0.2), (32, 1.0, -0.2)],            # still tied -> dropped
      4: [],                                           # no row -> dropped
      5: [(51, 0.5, 0.0)],                             # gaia_source null -> all-source
      6: [(61, 0.5, 0.0)],                             # null in both -> dropped
      7: [(BIG, 0.1, 0.0)],                            # big id survives the file and the curve's reader
      8: [(81, nan, nan), (82, nan, nan)]}             # distance from positions (fallback): 82 nearer
cur = {12: pm(1), 22: pm(2), 32: pm(3), 51: dict(pm(5), pmdec=nan), 61: dict(pm(6), pmra=nan), BIG: pm(7), 81: pm(8.1), 82: pm(8.2)}
alls = {51: pm(55), 12: pm(99), 61: dict(pm(66), pmra_error=nan)}
dfb = lambda s, c: {81: 40.0, 82: 10.0}[c]
mfb = lambda s, c: 0.0
rows, st = S.build(list(xr), xr, cur, alls, False, dfb, mfb)
R = {r["source_id"]: r for r in rows}
check("nearest candidate wins (star 1 -> 12)", R.get(1, {}).get("dr4_source_id") == 12)
check("distance tie broken by smallest |magnitude difference| (star 2 -> 22)", R.get(2, {}).get("dr4_source_id") == 22)
check("still tied -> dropped (star 3)", st[3][0] == "tie_unbroken" and 3 not in R)
check("no cross-match row -> dropped (star 4)", st[4][0] == "no_counterpart" and 4 not in R)
check("gaia_source null -> all five from all_source_astrometry (star 5)",
      R.get(5, {}).get("pm_table") == "all_source_astrometry" and R[5]["pmra"] == 55.0 and R[5]["pmdec"] == 55.0)
check("curated row preferred when complete (star 1 not from all-source)", R.get(1, {}).get("pm_table") == "gaia_source" and R[1]["pmra"] == 1.0)
check("null in both tables -> dropped (star 6)", st[6][0] == "pm_null" and 6 not in R)
check("computed-distance fallback picks the nearer (star 8 -> 82)", R.get(8, {}).get("dr4_source_id") == 82)
check("n_candidates recorded (star 2: 2)", R.get(2, {}).get("n_candidates") == 2)
rows_e, st_e = S.build([BIG, 9], {}, {BIG: pm(7)}, None, True)
check("no cross-match table -> exact identifier mode", [r["dr4_source_id"] for r in rows_e] == [BIG] and st_e[9][0] == "pm_null")

# transport: the sync-cap split
calls = []
def fake_sync(q):
    ids = [int(x) for x in q.split("IN (")[1].rstrip(")").split(",")]; calls.append(len(ids))
    return [{"k": i} for i in ids for _ in range(5)]          # 5 rows per id: a 500-id batch returns 2,500 >= cap
got, nq = S.fetch(fake_sync, "t", ["k"], "k", list(range(1000)))
check(f"sync-cap split: every row kept once ({len(got)} rows == 5000; {nq} queries; first batch split)", len(got) == 5000 and calls[0] == 500 and calls[1] == 250)

# A2.3 layout and sb1_curve_a2.py's own reader (lines 94-98 of that file, reproduced)
with tempfile.TemporaryDirectory() as td:
    f = os.path.join(td, "pm.csv"); S.write_csv(rows, f)
    head = open(f).readline().strip().split(",")
    check("A2.3 column order", head == ["source_id", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr",
                                        "dr4_source_id", "n_candidates", "ang_dist", "mag_diff", "pm_table"])
    pmt = np.genfromtxt(f, delimiter=",", names=True)
    with open(f, encoding="utf-8") as fh:
        col = fh.readline().strip().split(",").index("source_id"); ids = [int(ln.split(",")[col]) for ln in fh if ln.strip()]
    check("sb1_curve_a2.py reader: id rows == proper-motion rows", len(ids) == np.atleast_1d(pmt["pmra"]).size)
    big = [r for r in open(f).read().splitlines()[1:] if r.split(",")[0] == "7"]
    check("19-digit DR4 id written exactly", big and int(big[0].split(",")[6]) == BIG)
# K4
kk = S.k4([dict(source_id=1, pmra=1.05, pmdec=2.0), dict(source_id=2, pmra=1.0, pmdec=2.2)], {1: (1.0, 2.0), 2: (1.0, 2.0)})
check(f"K4 medians ({kk[0]:.6g}, {kk[1]:.6g} == 0.025, 0.1 to 1e-12)", abs(kk[0] - 0.025) < 1e-12 and abs(kk[1] - 0.1) < 1e-12)
check("angular distance helper (1 arcsec in dec)", abs(S.ang_mas(10.0, 20.0, 10.0, 20.0 + 1 / 3600) - 1000.0) < 1e-6)

print(f"{sum(res)}/{len(res)} checks pass" + (f" (MUTATE {S.MUTATE})" if S.MUTATE else ""))
sys.exit(0 if all(res) else 1)
