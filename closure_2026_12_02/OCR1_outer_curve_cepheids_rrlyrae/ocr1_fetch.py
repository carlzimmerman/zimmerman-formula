#!/usr/bin/env python3
"""OCR1 fetch: one narrow async ESA TAP query per call (criteria section 9). Anonymous; never a login.

  python3 -B ocr1_fetch.py schema OUTDIR             DR4 column names from TAP_SCHEMA (before any DR4 row)
  python3 -B ocr1_fetch.py cep  dr3|dr4 OUTDIR        Cepheids (DCEP) joined to gaia_source
  python3 -B ocr1_fetch.py rrl  dr3|dr4 OUTDIR        RRab with int_average_g >= 16 and |b| > 20 joined to gaia_source
  python3 -B ocr1_fetch.py xm   BHB.fits OUTDIR       DR4: DESI BHB DR3 ids -> dr3_neighbourhood -> DR4 proper motions (upload)
OUTDIR lies outside the repository; the script prints each output's sha256 for the record. On HTTP 429 it stops
(the caller waits >= 10 minutes). kappa = 1/2 FITTED. Adopts nothing.
"""
import hashlib, os, sys, time
import numpy as np

COLS_S = ("s.ra, s.dec, s.l, s.b, s.parallax, s.parallax_error, s.pmra, s.pmdec, s.pmra_error, s.pmdec_error, "
          "s.pmra_pmdec_corr, s.ruwe")
Q = {
    "cep": ("SELECT v.source_id, " + COLS_S + ", v.type_best_classification AS type, v.mode_best_classification AS mode, "
            "v.pf, v.p1_o AS p1o, v.int_average_g AS g, v.int_average_bp AS bp, v.int_average_rp AS rp, "
            "v.metallicity AS feh_gaia, v.metallicity_error AS feh_gaia_err, v.average_rv AS avg_rv, v.average_rv_error AS avg_rv_err "
            "FROM {sch}.vari_cepheid AS v JOIN {sch}.gaia_source AS s ON s.source_id = v.source_id "
            "WHERE v.type_best_classification = 'DCEP'"),
    "rrl": ("SELECT v.source_id, " + COLS_S + ", v.best_classification AS cls, v.int_average_g AS g, v.g_absorption AS g_abs "
            "FROM {sch}.vari_rrlyrae AS v JOIN {sch}.gaia_source AS s ON s.source_id = v.source_id "
            "WHERE v.best_classification IN ('RRab', 'RRAB') AND v.int_average_g >= 16.0 AND (s.b > 20 OR s.b < -20)"),
    "xm": ("SELECT x.dr3_source_id, x.source_id, x.probable_match, x.angular_distance, s.pmra, s.pmdec, s.pmra_error, s.pmdec_error, "
           "s.pmra_pmdec_corr, s.ruwe FROM tap_upload.ids AS u JOIN gaiadr4.dr3_neighbourhood AS x ON x.dr3_source_id = u.sid "
           "JOIN gaiadr4.gaia_source AS s ON s.source_id = x.source_id"),
    "schema": ("SELECT table_name, column_name, datatype, unit FROM tap_schema.columns WHERE table_name IN "
               "('gaiadr4.vari_cepheid', 'gaiadr4.vari_rrlyrae', 'gaiadr4.dr3_neighbourhood') OR (table_name = 'gaiadr4.gaia_source' AND column_name IN "
               "('source_id','ra','dec','l','b','parallax','parallax_error','pmra','pmdec','pmra_error','pmdec_error','pmra_pmdec_corr','ruwe'))"),
}


ARI = "https://gaia.ari.uni-heidelberg.de/tap"   # DEPARTURES D1: the ARI mirror of the Gaia Archive (ESA answered 429 all afternoon)


def main():
    kind = sys.argv[1]
    via_ari = os.environ.get("OCR1_TAP", "esa") == "ari"
    if not via_ari:
        from astroquery.gaia import Gaia
        Gaia.ROW_LIMIT = -1
    if kind == "schema":
        out = sys.argv[2]; q = Q["schema"]; upl = None
    elif kind == "xm":
        from astropy.io import fits
        from astropy.table import Table
        out = sys.argv[3]
        sid = np.unique(np.asarray(fits.open(sys.argv[2])["GAIA"].data["SOURCE_ID"]).astype(np.int64))
        sid = sid[sid > 0]
        upl = os.path.join(out, "ocr1_bhb_dr3_ids.xml"); Table({"sid": sid}).write(upl, format="votable", overwrite=True)
        q = Q["xm"]; print(f"uploading {len(sid)} DR3 ids")
    else:
        rel = sys.argv[2]; out = sys.argv[3]; q = Q[kind].format(sch="gaia" + rel); upl = None
    os.makedirs(out, exist_ok=True)
    name = os.path.join(out, f"ocr1_{kind}" + ("" if kind in ("schema", "xm") else "_" + sys.argv[2]) + ".csv")
    print(q, flush=True); t0 = time.time()
    try:
        if via_ari:
            import pyvo
            import requests

            class _S(requests.Session):   # longer read timeout than pyvo's 10 s (ARI is slow on release day)
                def request(self, *a, **k):
                    k['timeout'] = max(k.get('timeout') or 0, 180)
                    return super().request(*a, **k)
            svc = pyvo.dal.TAPService(ARI, session=_S())
            job = svc.submit_job(q, maxrec=5000000, uploads={"ids": upl} if upl else None)
            job.run(); job.wait(phases=["COMPLETED", "ERROR", "ABORTED"], timeout=7200)
            if job.phase != "COMPLETED":
                raise RuntimeError(f"ARI job {job.phase}: {job.job.errorsummary}")
            tab = job.fetch_result().to_table(); job.delete()
        else:
            job = Gaia.launch_job_async(q, upload_resource=upl, upload_table_name="ids" if upl else None, dump_to_file=False)
            tab = job.get_results()
    except Exception as e:
        msg = str(e)
        print("QUERY FAILED: " + msg[:400]); sys.exit(3 if ("429" in msg or "busy" in msg.lower() or "503" in msg) else 2)
    for c in tab.colnames:
        if tab[c].dtype.kind in "OSU":
            tab[c] = [str(x) for x in tab[c]]
    tab.write(name, format="csv", overwrite=True)
    print(f"{len(tab)} rows in {time.time() - t0:.0f}s -> {name} sha256 {hashlib.sha256(open(name, 'rb').read()).hexdigest()}")


if __name__ == "__main__":
    main()
