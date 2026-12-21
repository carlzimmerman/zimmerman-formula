#!/usr/bin/env python3
"""OCR1C fetch: Gaia DR4's per-star tentative_parallax_bias for OCR1's 14,822 DCEP rows (criteria section 1). Anonymous.

  python3 -B ocr1c_fetch.py OUTDIR      OUTDIR outside the repository; prints rows and sha256. HTTP 429: stops, exit 3.
  OCR1C_TAP=ari uses the ARI Heidelberg mirror. kappa = 1/2 FITTED. Adopts nothing.
"""
import csv, hashlib, os, sys, time
Q = ("SELECT v.source_id, s.tentative_parallax_bias FROM gaiadr4.vari_cepheid AS v JOIN gaiadr4.gaia_source AS s "
     "ON s.source_id = v.source_id WHERE v.type_best_classification = 'DCEP'")
out = sys.argv[1]; os.makedirs(out, exist_ok=True); name = os.path.join(out, "ocr1c_cep_dr4_bias.csv"); t0 = time.time(); print(Q, flush=True)
try:
    if os.environ.get("OCR1C_TAP") == "ari":
        import pyvo
        tab = pyvo.dal.TAPService("https://gaia.ari.uni-heidelberg.de/tap").run_async(Q, maxrec=100000).to_table()
    else:
        from astroquery.gaia import Gaia
        Gaia.ROW_LIMIT = -1; tab = Gaia.launch_job_async(Q, dump_to_file=False).get_results()
except Exception as e:
    m = str(e); print("QUERY FAILED: " + m[:400]); sys.exit(3 if ("429" in m or "503" in m or "busy" in m.lower()) else 2)
idc = [c for c in tab.colnames if c.lower() == "source_id"][0]
if tab[idc].dtype.kind not in "iu":
    print("REFUSED: source_id did not arrive as an integer:", tab[idc].dtype); sys.exit(4)
with open(name, "w", newline="") as f:
    w = csv.writer(f); w.writerow(["source_id", "tentative_parallax_bias"]); n = 0
    for i, z in zip(tab[idc], tab["tentative_parallax_bias"]):
        s = "" if str(z) in ("--", "nan", "None") else repr(float(z)); n += s != ""; w.writerow([str(int(i)), s])
print(f"{len(tab)} rows, {n} with a finite bias, {time.time() - t0:.0f} s; {os.path.basename(name)} sha256 {hashlib.sha256(open(name, 'rb').read()).hexdigest()}")
