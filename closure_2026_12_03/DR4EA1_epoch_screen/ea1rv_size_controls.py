"""DR4EA1 epoch-RV sizing of the lane's own control lists, for the coordinating chat's RV-stability veto (DR4RVV1), which
asked whether this lane's field stars and positive controls could serve as its false-alarm set and positive controls.

Same method as ea1rv_size.py: ONE catalogue column, gaiadr4.gaia_source.external_apparent_grvs, by anonymous sync TAP in
chunks of 1,000 source_ids, one at a time. Lists: the 20,000 phase A field stars (A3, `field_order`) and the 5,109
positive controls (A2, `ctrl_order`, with their P1-P4 memberships). Counts only. No epoch RV value, no RV-variability
column and no DataLink product is requested or read. Fetching epoch RVs for these stars is NOT covered by the owner's
GO of 2026-12-05 (registered-sample members only) and would need his own word.
kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import csv, io, json, sys, time
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from ea1rv_size import query, DATA, LANE, CHUNK, PAUSE  # noqa: E402

OUTCSV = DATA / "rv_sizing_grvs_controls.csv"


def main():
    B = np.load(DATA / "samples_base.npz"); C = np.load(DATA / "samples_controls.npz")
    field = B["field_order"].astype(np.int64); ctrl = C["ctrl_order"].astype(np.int64)
    ids = np.unique(np.concatenate([field, ctrl]))
    got = {}
    if OUTCSV.exists():
        for row in csv.DictReader(OUTCSV.open()):
            got[int(row["source_id"])] = row["external_apparent_grvs"]
    todo = [int(s) for s in ids if int(s) not in got]
    print(f"field {len(field)}, controls {len(ctrl)}, distinct {len(ids)}; already sized {len(got)}; to query {len(todo)}")
    for k in range(0, len(todo), CHUNK):
        part = todo[k:k + CHUNK]
        for attempt in range(3):
            try:
                txt = query(part); break
            except Exception as e:
                print(f"  chunk {k // CHUNK}: {type(e).__name__}: {str(e)[:120]}; retry in 60 s"); time.sleep(60)
        else:
            sys.exit(f"STOPPED: chunk {k // CHUNK} failed 3 times; {len(got)} stars sized so far")
        rows = list(csv.DictReader(io.StringIO(txt)))
        new = not OUTCSV.exists()
        with OUTCSV.open("a", newline="") as fh:
            w = csv.writer(fh)
            if new:
                w.writerow(["source_id", "external_apparent_grvs"])
            for row in rows:
                got[int(row["source_id"])] = row["external_apparent_grvs"]
                w.writerow([row["source_id"], row["external_apparent_grvs"]])
        print(f"  chunk {k // CHUNK}: {len(part)} ids -> {len(rows)} rows")
        time.sleep(PAUSE)

    def grvs(a):
        return np.array([float(got[int(s)]) if got.get(int(s)) not in ("", None) else np.nan for s in a])

    gf, gc = grvs(field), grvs(ctrl)
    res = dict(field=dict(stars=int(len(field)), null_grvs=int(np.isnan(gf).sum()), grvs_le_14=int((gf <= 14).sum()),
                          grvs_le_12=int((gf <= 12).sum())),
               controls=dict(stars=int(len(ctrl)), null_grvs=int(np.isnan(gc).sum()), grvs_le_14=int((gc <= 14).sum()),
                             grvs_le_12=int((gc <= 12).sum())))
    for p in ("p1", "p2", "p3", "p4"):
        m = np.isin(ctrl, C[p])
        res["controls"][p] = dict(stars=int(m.sum()), grvs_le_14=int((gc[m] <= 14).sum()))
    res["note"] = ("P1 nss_acceleration_astro; P2 nss_two_body_orbit astrometric P < 5 yr; P3 components of cut-12 pairs; "
                   "P4 DR4PMA1 S > 3 (definitions: DR4EA1 draft section 2.1). G_RVS <= 12 is the RVS double-line "
                   "(rv_assumed_sb2) detection limit per ESA's rvs_epoch_parameters_double page.")
    res["utc"] = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())
    (LANE / "ea1rv_size_controls.json").write_text(json.dumps(res, indent=1) + "\n")
    print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
