"""FMZ1: the reference, SDSS DR17 MPA-JHU dwarfs (SkyServer SQL, one query). z 0.005 to 0.03, lgm_tot_p50 7.0 to 9.6, primary spectra.
Writes _external_data/fmz1/sdss_control.csv. Cuts (S/N >= 3, BPT) are made in fmz1.py."""
import os, io, urllib.parse, urllib.request, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); OUT = os.path.join(ROOT, "_external_data", "fmz1")
COLS = ",".join("l.%s_flux, l.%s_flux_err" % (c, c) for c in ("h_alpha", "h_beta", "nii_6584", "oiii_5007", "oiii_4363", "oii_3726", "oii_3729"))
sql = ("SELECT s.specobjid, s.ra, s.dec, s.z, e.lgm_tot_p50, e.bptclass, %s FROM SpecObj s JOIN galSpecLine l ON l.specobjid=s.specobjid "
       "JOIN galSpecExtra e ON e.specobjid=s.specobjid WHERE s.sciencePrimary=1 AND s.z BETWEEN 0.005 AND 0.03 AND e.lgm_tot_p50 BETWEEN 7.0 AND 9.6" % COLS)
u = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?" + urllib.parse.urlencode({"cmd": sql, "format": "csv"})
t = urllib.request.urlopen(u, timeout=600).read().decode(); t = "\n".join(x for x in t.splitlines() if not x.startswith("#"))
d = pd.read_csv(io.StringIO(t)); d.to_csv(os.path.join(OUT, "sdss_control.csv"), index=False); print(len(d))
