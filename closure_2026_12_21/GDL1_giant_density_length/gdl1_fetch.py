#!/usr/bin/env python3
"""GDL1 fetch: Gaia DR4 counts of giants with and without a radial velocity, by RP, longitude and latitude. Counts only. Anonymous.
  python3 -B gdl1_fetch.py OUT.csv      OUT outside the repository."""
import hashlib, sys, time
Q = ("SELECT FLOOR(phot_rp_mean_mag*4) AS rpq, FLOOR(l/20) AS lq, FLOOR(b/2.5) AS bq, COUNT(*) AS n_all, COUNT(radial_velocity) AS n_rv "
     "FROM gaiadr4.gaia_source WHERE b BETWEEN -15 AND 15 AND l BETWEEN 100 AND 260 AND phot_rp_mean_mag BETWEEN 9 AND 15.5 "
     "AND (phot_bp_mean_mag - phot_rp_mean_mag) >= 1.0 AND logg BETWEEN 0 AND 2.2 GROUP BY rpq, lq, bq")
from astroquery.gaia import Gaia
Gaia.ROW_LIMIT = -1; t = time.time(); print(Q, flush=True)
try: tab = Gaia.launch_job_async(Q, dump_to_file=False).get_results()
except Exception as e: print("QUERY FAILED: " + str(e)[:500]); sys.exit(3)
tab.write(sys.argv[1], format="ascii.csv", overwrite=True)
print(f"{len(tab)} rows, {int(tab['n_all'].sum())} giants, {int(tab['n_rv'].sum())} with RV, {time.time() - t:.0f} s; sha256 {hashlib.sha256(open(sys.argv[1], 'rb').read()).hexdigest()}")
