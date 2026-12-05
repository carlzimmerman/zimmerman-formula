"""DR4EA1 epoch-RV sizing (owner decision 2026-12-05d, "Yes, GO": the epoch-RV fetch is "sized before it starts").

Reads ONE catalogue column, gaiadr4.gaia_source.external_apparent_grvs, for the 14,832 members of the registered
DR4 wide-binary sample (inside 250 pc), by anonymous synchronous TAP queries of 1,000 source_ids each, one at a time.
DR4 computes epoch radial velocities only for external_apparent_grvs <= 14 (ESA DR4 data model page for
rvs_epoch_parameters_single; the known-issues page says to filter on it because has_epoch_rv is wrongly set).
No epoch RV value, no RV-variability column and no DataLink product is requested or read.

Output: ea1rv_size.json (counts) and ea1rv_size.out (this run's printout). The per-star magnitudes are kept only in the
data directory (real_research/data/widebinaries/dr4ea1/rv_sizing_grvs.csv), not committed.
kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import csv, io, json, sys, time, urllib.parse, urllib.request
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
LANE = Path(__file__).resolve().parent
DATA = ROOT / "real_research/data/widebinaries/dr4ea1"
CAT = ROOT / "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv"
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
CHUNK, PAUSE = 1000, 3
OUTCSV = DATA / "rv_sizing_grvs.csv"


def query(ids):
    adql = ("SELECT source_id, external_apparent_grvs FROM gaiadr4.gaia_source WHERE source_id IN ("
            + ",".join(str(i) for i in ids) + ")")
    body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql}).encode()
    req = urllib.request.Request(TAP, data=body, headers={"User-Agent": "dr4ea1-sizing/1.0"})
    with urllib.request.urlopen(req, timeout=90) as r:
        return r.read().decode()


def main():
    cat = np.load(DATA / "samples_base.npz")["cat"].astype(np.int64)
    got = {}
    if OUTCSV.exists():
        for row in csv.DictReader(OUTCSV.open()):
            got[int(row["source_id"])] = row["external_apparent_grvs"]
    todo = [int(s) for s in cat if int(s) not in got]
    print(f"catalogue stars {len(cat)}; already sized {len(got)}; to query {len(todo)}")
    for k in range(0, len(todo), CHUNK):
        ids = todo[k:k + CHUNK]
        for attempt in range(3):
            try:
                txt = query(ids); break
            except Exception as e:
                print(f"  chunk {k // CHUNK}: {type(e).__name__}: {str(e)[:120]}; retry in 60 s"); time.sleep(60)
        else:
            sys.exit(f"STOPPED: chunk {k // CHUNK} failed 3 times; {len(got)} stars sized so far")
        rows = list(csv.DictReader(io.StringIO(txt)))
        for row in rows:
            got[int(row["source_id"])] = row["external_apparent_grvs"]
        new = not OUTCSV.exists()
        with OUTCSV.open("a", newline="") as fh:
            w = csv.writer(fh)
            if new:
                w.writerow(["source_id", "external_apparent_grvs"])
            for row in rows:
                w.writerow([row["source_id"], row["external_apparent_grvs"]])
        print(f"  chunk {k // CHUNK}: {len(ids)} ids -> {len(rows)} rows")
        time.sleep(PAUSE)

    g = {s: (float(v) if v not in ("", None) else np.nan) for s, v in got.items()}
    grvs = np.array([g.get(int(s), np.nan) for s in cat])
    ok = grvs <= 14.0
    pairs = []
    with CAT.open() as fh:
        rd = csv.DictReader(fh)
        for r in rd:
            pairs.append((int(r["source_id1"]), int(r["source_id2"]), float(r["d_pc"])))
    has = {int(s): bool(o) for s, o in zip(cat, ok)}
    both = sum(1 for a, b, _ in pairs if has.get(a) and has.get(b))
    one = sum(1 for a, b, _ in pairs if has.get(a) != has.get(b))
    edges = [0, 100, 150, 200, 250]
    by_d = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = [(a, b) for a, b, d in pairs if lo <= d < hi]
        by_d.append(dict(d_pc=f"{lo}-{hi}", pairs=len(sel), both=sum(1 for a, b in sel if has.get(a) and has.get(b))))
    hist = {f"{lo}-{lo + 1}": int(((grvs >= lo) & (grvs < lo + 1)).sum()) for lo in range(2, 20)}
    res = dict(
        stars=int(len(cat)), returned=int(np.isfinite(grvs).sum()), null_grvs=int(np.isnan(grvs).sum()),
        grvs_le_14=int(ok.sum()), pairs=len(pairs), pairs_both_le_14=both, pairs_one_le_14=one, by_distance=by_d,
        grvs_histogram=hist, requests_anon_25=int(np.ceil(ok.sum() / 25)), requests_anon_50=int(np.ceil(ok.sum() / 50)),
        requests_logged_in_5000=int(np.ceil(ok.sum() / 5000)), utc=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        source="gaiadr4.gaia_source.external_apparent_grvs, anonymous sync TAP; epoch RVs computed only for <= 14")
    (LANE / "ea1rv_size.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
