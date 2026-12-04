#!/usr/bin/env python3
"""GFC1 fetch (FROZEN_CRITERIA.md, origin b2ec9fa111; owner "Yes, run it" 2026-12-03). One async TAP job per cluster:
a DR4 cone of radius min(0.3 r_t, 5 rh_l) around Baumgardt's centre, G < 19.5, RUWE < 1.4 (the frozen server-side cuts;
parallax and proper-motion membership are applied offline). Logged in only through the DP9 hook (credentials never read
here). On an error: wait 5 minutes, at most 6 tries. Outputs to the scratch directory given, with sha256 in the log.
  python3 -B gfc1_fetch.py <scratch dir>"""
import os, sys, math, hashlib, datetime, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
SCR = sys.argv[1]
SAMPLE = ["NGC 104", "NGC 3201", "NGC 4372", "BH 140", "NGC 4833", "NGC 5139", "NGC 6121", "NGC 6171", "NGC 6218",
          "NGC 6254", "NGC 6266", "NGC 6304", "NGC 6352", "HP 1", "Ter 1", "NGC 6397", "Ter 5", "Ter 9", "NGC 6540",
          "VVV-CL160", "NGC 6544", "NGC 6553", "IC 1276", "NGC 6626", "NGC 6656", "NGC 6752", "NGC 6809"]
def num(x): return float(x.split("+-")[0].strip())
par = {}
for l in open(os.path.join(ROOT, "real_research/data/globular_clusters/baumgardt_gc_parameters.tsv")):
    if l.startswith("#") or l.startswith("ClusterName"): continue
    c = l.rstrip("\n").split("\t"); nm = c[0].strip()
    for s in SAMPLE:
        if nm == s or nm.startswith(s + " "):
            par[s] = dict(ra=float(c[1]), dec=float(c[2]), Rsun=num(c[3]), rhl=float(c[11]), rt=float(c[13]))
assert set(par) == set(SAMPLE), set(SAMPLE) - set(par)
def log(m): print(datetime.datetime.now(datetime.timezone.utc).strftime("%H:%M:%SZ"), m, flush=True)
from astroquery.gaia import Gaia  # the DP9 hook logs in on this import when it is on PYTHONPATH
Gaia.ROW_LIMIT = -1
for s in SAMPLE:
    p = par[s]; rpc = min(0.3 * p["rt"], 5 * p["rhl"]); rdeg = math.degrees(rpc / (p["Rsun"] * 1000.))
    out = os.path.join(SCR, "gfc1_" + s.replace(" ", "_") + ".fits")
    if os.path.exists(out): log(f"{s}: already on disk"); continue
    q = (f"SELECT source_id, ra, dec, parallax, parallax_error, pmra, pmdec, pmra_error, pmdec_error, pmra_pmdec_corr, "
         f"phot_g_mean_mag, bp_rp, ruwe FROM gaiadr4.gaia_source WHERE 1 = CONTAINS(POINT('ICRS', ra, dec), "
         f"CIRCLE('ICRS', {p['ra']:.5f}, {p['dec']:.5f}, {rdeg:.5f})) AND phot_g_mean_mag < 19.5 AND ruwe < 1.4 "
         f"AND pmra IS NOT NULL")
    for a in range(1, 7):
        try:
            log(f"{s}: cone {rpc:.1f} pc = {rdeg:.4f} deg, attempt {a}")
            t = Gaia.launch_job_async(q, dump_to_file=False).get_results()
            t.write(out + ".tmp.fits", overwrite=True); os.replace(out + ".tmp.fits", out)
            log(f"{s}: rows {len(t)}, sha256 {hashlib.sha256(open(out, 'rb').read()).hexdigest()}"); break
        except Exception as e:
            log(f"{s}: error {type(e).__name__}: {str(e).splitlines()[0][:200] if str(e) else ''}")
            if a == 6: log(f"{s}: gave up"); break
            time.sleep(300)
log("done")
