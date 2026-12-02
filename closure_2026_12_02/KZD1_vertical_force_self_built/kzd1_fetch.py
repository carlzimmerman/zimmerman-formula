#!/usr/bin/env python3
"""KZD1 sample fetch (criteria section 1). One async TAP query per source_id chunk, one at a time; each chunk's ADQL and
the sha256 of its file are logged; a chunk already on disk is not re-queried. On any failure (HTTP 429 included) the
script waits 10 minutes, then 20, then 30, and retries. Data files go to the data folder given (outside git).

  python3 -B kzd1_fetch.py --release dr4 --out DIR       (ESA archive, anonymous; refuses while build_catalog.py runs)
  python3 -B kzd1_fetch.py --release dr3 --out DIR       (rehearsal: ARI Heidelberg mirror, random_index < 25 %)
"""
import argparse, hashlib, os, subprocess, sys, time, json

CHUNK_EDGES = [i * 576460752303423488 for i in range(13)]          # the G3 layout: 12 equal source_id ranges
assert CHUNK_EDGES[-1] == 6917529027641081856                    # 12 x 4^12 x 2^35: every source_id is below it

DR4 = """SELECT g.source_id, g.l, g.b, g.parallax, g.parallax_error, g.tentative_parallax_bias, g.pmra, g.pmdec, g.pmra_error,
g.pmdec_error, g.pmra_pmdec_corr, g.parallax_pmra_corr, g.parallax_pmdec_corr, g.phot_g_mean_mag, g.bp_rp, g.ebpminrp, g.ruwe,
g.radial_velocity, g.radial_velocity_error, g.radial_velocity_origin, g.rv_renormalised_gof, r.rv_chisq_pvalue,
r.rv_nb_stat_transits_robust
FROM gaiadr4.gaia_source AS g LEFT OUTER JOIN gaiadr4.all_source_rvs AS r ON r.source_id = g.source_id
WHERE g.phot_g_mean_mag <= 15.0 AND ABS(g.b) >= 20 AND g.parallax_over_error >= 5 AND g.ruwe < 1.4 AND g.bp_rp >= 0.9
AND g.parallax >= 0.12 AND g.phot_g_mean_mag + 5 * LOG10(ABS(g.parallax) + 0.000000001) - 10 BETWEEN -1.5 AND 1.5
AND g.source_id >= {lo} AND g.source_id < {hi}"""

# D8: the main DR4 query without the all_source_rvs join; the variability columns come afterwards by upload (RVS_UP)
DR4_NOJOIN = """SELECT g.source_id, g.l, g.b, g.parallax, g.parallax_error, g.tentative_parallax_bias, g.pmra, g.pmdec, g.pmra_error,
g.pmdec_error, g.pmra_pmdec_corr, g.parallax_pmra_corr, g.parallax_pmdec_corr, g.phot_g_mean_mag, g.bp_rp, g.ebpminrp, g.ruwe,
g.radial_velocity, g.radial_velocity_error, g.radial_velocity_origin, g.rv_renormalised_gof
FROM gaiadr4.gaia_source AS g
WHERE g.phot_g_mean_mag <= 15.0 AND ABS(g.b) >= 20 AND g.parallax_over_error >= 5 AND g.ruwe < 1.4 AND g.bp_rp >= 0.9
AND g.parallax >= 0.12 AND g.phot_g_mean_mag + 5 * LOG10(ABS(g.parallax) + 0.000000001) - 10 BETWEEN -1.5 AND 1.5
AND g.source_id >= {lo} AND g.source_id < {hi}"""

RVS_UP = """SELECT r.source_id, r.rv_chisq_pvalue, r.rv_nb_stat_transits_robust
FROM gaiadr4.all_source_rvs AS r JOIN tap_upload.ids AS u ON u.source_id = r.source_id"""

DR3 = """SELECT source_id, l, b, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr,
parallax_pmra_corr, parallax_pmdec_corr, phot_g_mean_mag, bp_rp, ebpminrp_gspphot AS ebpminrp, ruwe, radial_velocity,
radial_velocity_error, rv_renormalised_gof, rv_chisq_pvalue, rv_nb_transits AS rv_nb_stat_transits_robust
FROM gaiadr3.gaia_source
WHERE phot_g_mean_mag <= 15.0 AND ABS(b) >= 20 AND parallax_over_error >= 5 AND ruwe < 1.4 AND bp_rp >= 0.9
AND parallax >= 0.12 AND phot_g_mean_mag + 5 * LOG10(ABS(parallax) + 0.000000001) - 10 BETWEEN -1.5 AND 1.5
AND random_index < 452927442 AND source_id >= {lo} AND source_id < {hi}"""


def builder_running():
    out = subprocess.run(["ps", "-axo", "command"], capture_output=True, text=True).stdout
    return any("build_catalog.py --release dr4" in l and "kzd1" not in l for l in out.splitlines())


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--release", choices=("dr3", "dr4"), required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--chunks", default="0-11"); ap.add_argument("--split", type=int, default=1); ap.add_argument("--nojoin", action="store_true")   # D7: sub-ranges per chunk
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    log = open(os.path.join(a.out, f"kzd1_fetch_{a.release}.log"), "a")
    def P(*x):
        s = time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()) + " " + " ".join(str(y) for y in x)
        print(s, flush=True); log.write(s + "\n"); log.flush()
    lo_i, hi_i = (int(v) for v in a.chunks.split("-"))
    if a.release == "dr4":
        from astroquery.gaia import Gaia
        Gaia.ROW_LIMIT = -1
    else:
        import pyvo
        svc = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap")
    jobs = []
    for i in range(lo_i, hi_i + 1):
        w = (CHUNK_EDGES[i + 1] - CHUNK_EDGES[i]) // a.split
        for j in range(a.split):
            lo = CHUNK_EDGES[i] + j * w; hi = CHUNK_EDGES[i + 1] if j == a.split - 1 else lo + w
            tag = f"{i:02d}" if a.split == 1 else f"{i:02d}_{j}"
            jobs.append((tag, lo, hi))
    for i, lo, hi in jobs:
        f = os.path.join(a.out, f"kzd1_{a.release}_chunk{i}.csv")
        q = ((DR4_NOJOIN if a.nojoin else DR4) if a.release == "dr4" else DR3).format(lo=lo, hi=hi)
        if os.path.exists(f):
            P(f"chunk {i}: on disk, skipped"); continue
        for wait in (600, 1200, 1800, 1800, 1800, 1800, None):
            if a.release == "dr4" and os.environ.get("KZD1_WAIT_FOR_BUILDER", "0") == "1":   # D5: fetching no longer waits
                while builder_running():
                    P(f"chunk {i}: build_catalog.py --release dr4 is running; waiting 10 min"); time.sleep(600)
            t0 = time.time()
            try:
                P(f"chunk {i}: query start\n{q}")
                if a.release == "dr4":
                    job = Gaia.launch_job_async(q, dump_to_file=True, output_format="csv", output_file=f + ".part")
                else:
                    job = svc.submit_job(q, maxrec=10_000_000); job.run(); P(f"chunk {i}: job {job.url}")
                    while True:                       # poll with our own patience (the mirror answers slowly under load)
                        time.sleep(30)
                        try:
                            ph = job.phase
                        except Exception as e2:
                            P(f"chunk {i}: poll error ({type(e2).__name__}); retry"); continue
                        if ph in ("COMPLETED", "ERROR", "ABORTED"):
                            break
                    if ph != "COMPLETED":
                        raise RuntimeError(f"job phase {ph}: {str(job.error_summary)[:200] if hasattr(job, 'error_summary') else ''}")
                    tab = job.fetch_result().to_table()
                    tab.write(f + ".part", format="csv", overwrite=True)
                os.replace(f + ".part", f)
                h = hashlib.sha256(open(f, "rb").read()).hexdigest()
                n = sum(1 for _ in open(f)) - 1
                P(f"chunk {i}: {n} rows, {time.time() - t0:.0f} s, sha256 {h}")
                break
            except Exception as e:
                P(f"chunk {i}: FAILED ({type(e).__name__}: {str(e)[:300]})")
                if wait is None:
                    P("giving up on this chunk"); break
                P(f"chunk {i}: back off {wait} s"); time.sleep(wait)
    P("done")


if __name__ == "__main__":
    main()
