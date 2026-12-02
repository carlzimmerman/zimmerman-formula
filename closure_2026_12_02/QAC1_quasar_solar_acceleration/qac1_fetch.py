"""QAC1 fetch: one ESA async TAP job per release (criteria section 2). Writes data/<release>_crf_pm.fits (not committed).
Usage: python3 -B qac1_fetch.py dr3|dr4.  On HTTP 429 it stops; wait 10 minutes or more before a retry."""
import os, sys, time, hashlib
from astroquery.gaia import Gaia
HERE = os.path.dirname(os.path.abspath(__file__))
Q = {
 "dr3": """SELECT g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.pmra_error, g.pmdec_error, g.pmra_pmdec_corr,
 g.phot_g_mean_mag, g.astrometric_params_solved
 FROM gaiadr3.agn_cross_id AS c JOIN gaiadr3.gaia_source AS g ON g.source_id = c.source_id
 WHERE g.astrometric_params_solved IN (31, 95) AND g.pmra IS NOT NULL AND g.pmdec IS NOT NULL""",
 "dr4": """SELECT g.source_id, g.ra, g.dec, g.pmra, g.pmdec, g.pmra_error, g.pmdec_error, g.pmra_pmdec_corr,
 g.phot_g_mean_mag, g.astrometric_params, g.unreliable_astrometry
 FROM gaiadr4.gaia_crf4 AS c JOIN gaiadr4.gaia_source AS g ON g.source_id = c.source_id
 WHERE c.in_crf4 = 'true' AND g.astrometric_params IN (31, 95) AND g.pmra IS NOT NULL AND g.pmdec IS NOT NULL""",
}
rel = sys.argv[1]
os.makedirs(os.path.join(HERE, "data"), exist_ok=True)
out = os.path.join(HERE, "data", f"{rel}_crf_pm.fits")
Gaia.ROW_LIMIT = -1
t0 = time.time()
job = Gaia.launch_job_async(Q[rel], output_format="fits", dump_to_file=True, output_file=out)
print(f"{rel}: job {job.jobid} done in {time.time()-t0:.0f} s -> data/{os.path.basename(out)}")
t = job.get_results()
print(f"rows {len(t)}; sha256 {hashlib.sha256(open(out,'rb').read()).hexdigest()}")
print("QUERY:", " ".join(Q[rel].split()))
