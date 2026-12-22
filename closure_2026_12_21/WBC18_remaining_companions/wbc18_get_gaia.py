#!/usr/bin/env python3
"""WBC18: fetch the id chain and fresh Gaia DR4 values for every companion and host (ids as text, small cached batches).

Usage: python3 -I wbc18_get_gaia.py CACHE_DIR chain|values|controls|merge
  chain   gaiadr4.dr3_neighbourhood (all rows per DR4 id), then gaiadr3.dr2_neighbourhood (all rows per DR3 id found)
  values  gaiadr4.all_source_astrometry with G and velocities from gaiadr4.gaia_source
  controls  the same values for the control stars of the WDS, Pan-STARRS and SIMBAD steps -> WBC18_gaia_dr4_controls.csv
  merge   writes WBC18_id_chain.csv and WBC18_gaia_dr4.csv here
"""
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import B262, B98, HERE, WIN1, is_id, read_csv, tap, write_csv  # noqa: E402

N = 150
VAL = ("a.source_id,a.ra,a.dec,a.parallax,a.parallax_error,a.pmra,a.pmdec,a.pmra_error,a.pmdec_error,g.phot_g_mean_mag,"
       "a.in_gaia_source,a.quality_flag,a.unreliable_astrometry,a.ruwe,a.ipd_frac_multi_peak,a.astrometric_excess_noise,"
       "a.matched_transits,g.parallax as gs_parallax,g.parallax_error as gs_parallax_error,g.radial_velocity,"
       "g.radial_velocity_error,g.rv_nb_transits,g.rv_renormalised_gof,g.rv_assumed_sb2,g.rv_invalid_reason")


def targets():
    """Every DR4 id used in this lane, as text, sorted."""
    ids = set()
    for f, cols in ((WIN1 / "win1_candidates_185.csv", ("third_sid", "sid_A", "sid_B")),
                    (WIN1 / "win1_duplicates_14.csv", ("dr4_source_id",)),
                    (B262 / "WBC14_new.csv", ("third_sid", "sid_A", "sid_B")),
                    (B262 / "WBC14_new_v1_1.csv", ("third_sid", "sid_A", "sid_B")),
                    (B98 / "WBC16_new.csv", ("third_sid", "sid_A", "sid_B"))):
        for r in read_csv(f):
            for c in cols:
                if not is_id(r[c]):
                    sys.exit(f"not an exact id: {f.name} {c} {r[c]!r}")
                ids.add(r[c])
    return sorted(ids)


def control_sets():
    """Control stars with known answers: set name -> [(C, A, B)]; all rejected ones, and the first 12 that passed Pan-STARRS."""
    host = {r["third_sid"]: (r["sid_A"], r["sid_B"]) for r in read_csv(B262 / "WBC14_targets.csv")}
    W = read_csv(B262 / "WBC14_wds.csv"), read_csv(B98 / "WBC16_wds.csv")
    P, S = read_csv(B262 / "WBC14_ps1.csv"), read_csv(B262 / "WBC14_simbad.csv")
    pick = lambda R, k, v, n: [(r["third_sid"],) + host[r["third_sid"]] for r in R if r[k] == v][:n]  # noqa: E731
    return dict(wds_WBC14=[(r["third_sid"], r["sid_A"], r["sid_B"]) for r in W[0] if r["CATALOGUED_WDS"] == "True"],
                wds_WBC16=[(r["third_sid"], r["sid_A"], r["sid_B"]) for r in W[1] if r["CATALOGUED_WDS"] == "True"],
                ps1_pass=pick(P, "status", "CONSISTENT", 12), ps1_inconsistent=pick(P, "status", "INCONSISTENT", 99),
                ps1_no_detection=pick(P, "status", "NO_DETECTION", 99), simbad_double=pick(S, "status", "CATALOGUED_SIMBAD", 10))


def batches(cache, tag, ids, make):
    out, bad = [], 0
    for k in range(0, len(ids), N):
        f = cache / f"{tag}_{k // N:03d}.csv"
        if not f.exists():
            t = time.time()
            rows = tap(make(ids[k:k + N]))
            if rows is None:
                bad += 1
                print("NO ANSWER", tag, k // N, flush=True)
                continue
            write_csv(f, rows) if rows else f.write_text("")
            print(tag, k // N, len(rows), "rows", f"{time.time() - t:.0f}s", flush=True)
            time.sleep(1.5)
        if f.stat().st_size:
            out += read_csv(f)
    return out, bad


def chain(cache, ids):
    q3 = lambda b: ("select source_id,dr3_source_id,angular_distance,magnitude_difference,proper_motion_propagation,probable_match "  # noqa: E731
                    f"from gaiadr4.dr3_neighbourhood where source_id in ({','.join(b)})")
    a, bad = batches(cache, "dr4_dr3", ids, q3)
    if bad:
        return None, None, bad
    d3 = sorted({r["dr3_source_id"] for r in a} | set(ids))  # a DR4 id is also tried as a DR3 id
    q2 = lambda b: ("select dr3_source_id,dr2_source_id,angular_distance,magnitude_difference,proper_motion_propagation "  # noqa: E731
                    f"from gaiadr3.dr2_neighbourhood where dr3_source_id in ({','.join(b)})")
    b, bad = batches(cache, "dr3_dr2", d3, q2)
    return a, b, bad


def main():
    cache, mode = Path(sys.argv[1]), sys.argv[2]
    cache.mkdir(parents=True, exist_ok=True)
    ids = targets()
    if mode == "chain":
        a, b, bad = chain(cache, ids)
        print(len(ids), "DR4 ids;", len(a or []), "DR3 rows;", len(b or []), "DR2 rows;", bad, "batches without an answer")
        return bad
    if mode in ("values", "controls"):
        if mode == "controls":
            ids = sorted({x for v in control_sets().values() for t in v for x in t if x})
            if not all(is_id(x) for x in ids):
                sys.exit("not an exact id among the controls")
        v, bad = batches(cache, mode, ids, lambda b: f"select {VAL} from gaiadr4.all_source_astrometry a left join "
                         f"gaiadr4.gaia_source g on g.source_id=a.source_id where a.source_id in ({','.join(b)})")
        print(len(ids), "DR4 ids;", len(v), "value rows;", bad, "batches without an answer")
        if mode == "controls" and not bad:
            write_csv(HERE / "WBC18_gaia_dr4_controls.csv", sorted(v, key=lambda r: r["source_id"]))
        return bad
    a, b, bad = chain(cache, ids)
    v, bad2 = batches(cache, "values", ids, None)
    if bad or bad2:
        sys.exit("incomplete")
    two = {}
    for r in b:
        two.setdefault(r["dr3_source_id"], []).append(r)
    rows = []
    for s in ids:
        d3 = [r for r in a if r["source_id"] == s]
        for r in d3 or [dict(dr3_source_id="")]:
            for t in two.get(r["dr3_source_id"], []) or [dict(dr2_source_id="")]:
                rows.append(dict(dr4_source_id=s, dr3_source_id=r["dr3_source_id"], d43_mas=r.get("angular_distance", ""),
                                 dmag43=r.get("magnitude_difference", ""), probable_match=r.get("probable_match", ""),
                                 dr2_source_id=t["dr2_source_id"], d32_mas=t.get("angular_distance", ""), dmag32=t.get("magnitude_difference", "")))
    write_csv(HERE / "WBC18_id_chain.csv", rows)
    write_csv(HERE / "WBC18_gaia_dr4.csv", sorted(v, key=lambda r: r["source_id"]))
    print(len(ids), "ids;", len(rows), "chain rows;", len({r["dr4_source_id"] for r in rows if r["dr3_source_id"]}), "with a DR3 id;",
          len({r["dr4_source_id"] for r in rows if r["dr2_source_id"]}), "with a DR2 id;", len(v), "value rows")
    return 0


if __name__ == "__main__":
    sys.exit(main())
