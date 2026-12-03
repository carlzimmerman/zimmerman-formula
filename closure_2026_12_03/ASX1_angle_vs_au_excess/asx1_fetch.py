#!/usr/bin/env python3
"""ASX1 test 2b fetch (AMENDMENT_A1_TEST2B.md): two TAP jobs, one after the other, each uploading the component
source_ids of samples U and V and joining one DR4 table on source_id. Logged in only if the DP9 hook is on PYTHONPATH
with DR4_GAIA_CREDENTIALS set by the wrapper (the credentials are never read here). On an error: wait 10 minutes, at most
6 tries per job. Outputs go to the scratch directory given, with sha256. Logs carry no personal paths.
  python3 -B asx1_fetch.py <scratch dir> <sample V copy>"""
import csv, datetime, hashlib, os, sys, time
import numpy as np
from astropy.table import Table

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SCR, VCOPY = sys.argv[1], sys.argv[2]
CAT_U = os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv")
JOBS = {
    "asa": ("SELECT a.source_id, a.scan_direction_strength_k1, a.scan_direction_strength_k2, a.scan_direction_strength_k3, "
            "a.scan_direction_strength_k4, a.astrometric_excess_noise, a.ipd_gof_harmonic_amplitude, a.spurious_class "
            "FROM gaiadr4.all_source_astrometry AS a JOIN tap_upload.asx1_ids AS u ON a.source_id = u.source_id"),
    "ss": ("SELECT s.source_id, s.astro_scanangle_sig35, s.astro_scanangle_ampl35_over_error, s.phot_g_scanangle_sig24, "
           "s.astro_scanangle_red_chi2 FROM gaiadr4.spurious_signal AS s JOIN tap_upload.asx1_ids AS u ON s.source_id = u.source_id"),
}


def log(m):
    print(datetime.datetime.now(datetime.timezone.utc).strftime("%H:%M:%SZ"), m, flush=True)


ids = set()
for p in (CAT_U, VCOPY):
    for r in csv.DictReader(open(p)):
        ids.add(int(r["source_id1"])); ids.add(int(r["source_id2"]))
ids = np.array(sorted(ids), dtype=np.int64)
up = os.path.join(SCR, "asx1_ids.xml")
Table([ids], names=["source_id"]).write(up, format="votable", overwrite=True)
log(f"ids {len(ids)} (samples U and V)")
from astroquery.gaia import Gaia  # noqa: E402  (the DP9 hook logs in on this import when it is on PYTHONPATH)
Gaia.ROW_LIMIT = -1
for name, q in JOBS.items():
    out = os.path.join(SCR, f"asx1_t2b_{name}.fits")
    if os.path.exists(out):
        log(f"{name}: already on disk"); continue
    for attempt in range(1, 7):
        try:
            log(f"{name}: attempt {attempt}, launching async job")
            job = Gaia.launch_job_async(q, upload_resource=up, upload_table_name="asx1_ids", dump_to_file=False)
            t = job.get_results()
            t.write(out + ".tmp.fits", overwrite=True); os.replace(out + ".tmp.fits", out)
            h = hashlib.sha256(open(out, "rb").read()).hexdigest()
            log(f"{name}: rows {len(t)}, sha256 {h}")
            break
        except Exception as e:
            log(f"{name}: error {type(e).__name__}: {str(e).splitlines()[0][:200] if str(e) else ''}")
            if attempt == 6:
                log(f"{name}: gave up"); sys.exit(1)
            time.sleep(600)
log("done")
