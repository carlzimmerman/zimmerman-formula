"""FMZ1: every SDSS DR17 spectrum within 1 arcmin of each place (SkyServer SQL, one small query per galaxy), with the
MPA-JHU line fluxes where they exist. Writes _external_data/fmz1/sdss_near.csv. Which of them count is decided in fmz1.py."""
import os, io, time, urllib.parse, urllib.request, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); OUT = os.path.join(ROOT, "_external_data", "fmz1")
URL = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"
COLS = ",".join("l.%s_flux, l.%s_flux_err" % (c, c) for c in ("h_alpha", "h_beta", "nii_6584", "oiii_5007", "oiii_4363", "oii_3726", "oii_3729"))
def q(ra, dec):
    sql = ("SELECT n.distance*60 AS sep_arcsec, s.specobjid, s.ra, s.dec, s.z, s.zerr, s.zwarning, s.class, s.survey, s.plate, s.mjd, s.fiberid, %s "
           "FROM dbo.fGetNearbySpecObjEq(%.6f,%.6f,1.0) n JOIN SpecObj s ON s.specobjid=n.specobjid "
           "LEFT JOIN galSpecLine l ON l.specobjid=s.specobjid" % (COLS, ra, dec))
    u = URL + "?" + urllib.parse.urlencode({"cmd": sql, "format": "csv"})
    t = urllib.request.urlopen(u, timeout=90).read().decode()
    t = "\n".join(x for x in t.splitlines() if not x.startswith("#"))
    return pd.read_csv(io.StringIO(t)) if t.strip() else pd.DataFrame()
P = pd.read_csv(os.path.join(HERE, "fmz1_places.csv")); res = []
for _, r in P.iterrows():
    for k in range(3):
        try: d = q(r.ra, r.dec); break
        except Exception as e: print("retry", r["name"], e); time.sleep(3)
    if len(d): d.insert(0, "name", r["name"]); res.append(d)
    print(r["name"], len(d), flush=True)
R = pd.concat(res) if res else pd.DataFrame(); R.to_csv(os.path.join(OUT, "sdss_near.csv"), index=False); print("rows", len(R))
