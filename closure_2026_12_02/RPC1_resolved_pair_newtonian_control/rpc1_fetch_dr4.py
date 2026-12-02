#!/usr/bin/env python3
"""RPC1 DR4 fetch: the ONE frozen async query (FROZEN_CRITERIA section 1), anonymous.
On HTTP 429 or a server error: wait 10 minutes, retry, at most 6 tries. Writes
data/rpc1_dr4_pairs.fits and its sha256. Logs carry no personal paths."""
import hashlib, os, sys, time, datetime
from astroquery.gaia import Gaia

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'data', 'rpc1_dr4_pairs.fits')
Q = """SELECT rp.source_id, rp.source_id_secondary, rp.solution_type, rp.parallax, rp.parallax_error,
       rp.separation, rp.separation_au, rp.pmra_diff, rp.pmdec_diff, rp.pmra_diff_error, rp.pmdec_diff_error,
       rp.astrometric_jitter, rp.efficiency, rp.ra_primary, rp.dec_primary, rp.position_angle,
       rp.significance_of_additional_parameters, rp.curvature_relative_motion_significance,
       g1.phot_g_mean_mag AS g_mag1, g2.phot_g_mean_mag AS g_mag2, g1.b AS b_gal,
       g1.radial_velocity AS rv1, g1.radial_velocity_error AS erv1,
       g2.radial_velocity AS rv2, g2.radial_velocity_error AS erv2,
       m1.number_of_pairs AS npairs1, m2.number_of_pairs AS npairs2
FROM gaiadr4.nss_resolved_pair AS rp
LEFT JOIN gaiadr4.gaia_source AS g1 ON g1.source_id = rp.source_id
LEFT JOIN gaiadr4.gaia_source AS g2 ON g2.source_id = rp.source_id_secondary
LEFT JOIN gaiadr4.nss_multiplicity AS m1 ON m1.source_id = rp.source_id
LEFT JOIN gaiadr4.nss_multiplicity AS m2 ON m2.source_id = rp.source_id_secondary
WHERE rp.parallax > 10 AND rp.parallax < 40 AND rp.separation >= 400 AND rp.separation < 4000"""


def log(msg):
    print(datetime.datetime.utcnow().strftime('%H:%M:%SZ'), msg, flush=True)


os.makedirs(os.path.dirname(OUT), exist_ok=True)
Gaia.ROW_LIMIT = -1
for attempt in range(1, 7):
    try:
        log(f'attempt {attempt}: launching async job')
        job = Gaia.launch_job_async(Q, dump_to_file=False)
        t = job.get_results()
        log(f'rows returned: {len(t)}')
        for c in t.colnames:
            if t[c].dtype.kind == 'O':
                t[c] = t[c].astype(str)
        t.write(OUT, overwrite=True)
        h = hashlib.sha256(open(OUT, 'rb').read()).hexdigest()
        open(OUT + '.sha256', 'w').write(f'{h}  rpc1_dr4_pairs.fits\n')
        log(f'written, sha256 {h}')
        sys.exit(0)
    except Exception as e:
        msg = str(e).split('\n')[0][:300]
        log(f'error: {type(e).__name__}: {msg}')
        if attempt < 6:
            log('backing off 600 s'); time.sleep(600)
log('gave up after 6 attempts'); sys.exit(1)
