#!/usr/bin/env python3
"""BMS1 Part A fetch (FROZEN_CRITERIA.md A1): one async TAP query to the ESA Gaia archive, anonymous.

  python3 -B bms1_fetch.py --release dr4|dr3 --out FILE.fits

Never reads the DR4 wide-binary catalogue. On HTTP 429 it waits >= 10 minutes and retries (max 20 tries).
Writes FILE.fits plus FILE.fits.query.txt (the ADQL) and FILE.fits.log.
"""
import sys
sys.dont_write_bytecode = True
import argparse, time
from pathlib import Path

Q = """SELECT m.solution_id, m.source_id, m.m1, m.m1_lower, m.m1_upper, m.m2, m.m2_lower, m.m2_upper,
       m.fluxratio, m.fluxratio_lower, m.fluxratio_upper, m.combination_method, m.m1_ref, m.flag,
       g.parallax, g.parallax_error, g.phot_g_mean_mag, g.bp_rp, g.b,
       o.parallax AS nss_parallax, o.parallax_error AS nss_parallax_error
FROM {R}.{MT} AS m
JOIN {R}.gaia_source AS g ON g.source_id = m.source_id
LEFT JOIN {R}.nss_two_body_orbit AS o ON o.solution_id = m.solution_id
WHERE g.parallax > 4 AND g.phot_g_mean_mag < 17 AND ABS(g.b) > 15 AND m.m2 IS NOT NULL"""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--release", choices=("dr4", "dr3"), required=True)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    R = "gaia" + a.release
    MT = "nss_masses" if a.release == "dr4" else "binary_masses"
    q = Q.format(R=R, MT=MT)
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    Path(str(out) + ".query.txt").write_text(q + "\n")
    log = open(str(out) + ".log", "a")
    def L(s):
        s = time.strftime("%Y-%m-%dT%H:%M:%SZ ", time.gmtime()) + s
        print(s, flush=True); log.write(s + "\n"); log.flush()
    from astroquery.gaia import Gaia
    Gaia.ROW_LIMIT = -1
    for k in range(20):
        try:
            L(f"launch async {R} {MT} try {k + 1}")
            job = Gaia.launch_job_async(q, dump_to_file=False)
            t = job.get_results()
            for c in t.colnames:
                if t[c].dtype == object:
                    t[c] = [("" if v is None else str(v)) for v in t[c]]
            t.write(str(out), overwrite=True)
            L(f"wrote {len(t)} rows -> {out.name}")
            return 0
        except Exception as e:
            msg = str(e)
            L(f"error: {msg[:300]}")
            if "429" in msg or "Too Many" in msg:
                L("HTTP 429: backing off 660 s"); time.sleep(660); continue
            time.sleep(120)
    L("gave up after 20 tries"); return 1


if __name__ == "__main__":
    sys.exit(main())
