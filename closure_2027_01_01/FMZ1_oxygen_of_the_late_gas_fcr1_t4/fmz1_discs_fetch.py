"""FMZ1 addendum 2: HOX1's 45 gas-rich discs. NED place and redshift by SPARC name; every SDSS DR17 spectrum and DESI DR1 redshift
within max(1 arcmin, 2 Reff) at NED's speed +- 300 km/s; the SDSS spectra themselves (SAS). DESI spectra: fmz1_discs_desi_spectra.py.
Writes _external_data/fmz1/discs/{discs.csv, sdss_near.csv, desi_near.csv, spectra/}."""
import os, io, re, sys, json, time, contextlib, warnings, urllib.parse, urllib.request, numpy as np, pandas as pd
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); OUT = os.path.join(ROOT, "_external_data", "fmz1", "discs")
os.makedirs(os.path.join(OUT, "spectra"), exist_ok=True); C = 299792.458
def hox1_discs():
    sys.argv = ["x"]; sys.path[:0] = [os.path.join(ROOT, "closure_2026_12_28", "EVP1_every_part_at_once")]
    with contextlib.redirect_stdout(io.StringIO()): import evp1_lib as E
    Mb = np.asarray(E.S_["Mb"][E.LB, E.K5]); q = np.asarray(E.SSH[E.LB, E.K5]); dm = Mb * q; dg = Mb * (1 - q) / 1.33      # as hox1.py
    return pd.DataFrame(dict(name=list(E.NB), lgMs=np.log10(dm), fg=np.log10(dg / dm)))
def sparc():
    rows = {}
    for l in open(os.path.join(ROOT, "real_research/data/SPARC_Lelli2016c.mrt")):
        p = l.split()
        if len(l) > 100 and len(p) >= 17 and re.match(r"^\d+$", p[1]): rows[p[0]] = (float(p[2]), float(p[9]))   # D, Reff
    return rows
def ned(n):
    q = re.sub(r"^(UGC|NGC|DDO|PGC|UGCA)0*(\d)", r"\1 \2", n)
    d = json.loads(urllib.request.urlopen(urllib.request.Request("https://ned.ipac.caltech.edu/srs/ObjectLookup", data=urllib.parse.urlencode({"json": json.dumps({"name": {"v": q}})}).encode()), timeout=60).read())
    p = d.get("Preferred", {}); return p.get("Name"), p.get("Position", {}).get("RA"), p.get("Position", {}).get("Dec"), (p.get("Redshift") or {}).get("Value")
def sql(cmd):
    u = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch?" + urllib.parse.urlencode({"cmd": cmd, "format": "csv"})
    t = urllib.request.urlopen(u, timeout=120).read().decode(); t = "\n".join(x for x in t.splitlines() if not x.startswith("#"))
    return pd.read_csv(io.StringIO(t)) if t.strip() else pd.DataFrame()
def tap(cmd):
    t = urllib.request.urlopen("https://datalab.noirlab.edu/tap/sync", data=urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": cmd}).encode(), timeout=180).read().decode()
    if t.lstrip().startswith("<"): raise RuntimeError(t[:300])
    return pd.read_csv(io.StringIO(t))
def retry(f, *a):
    for k in range(5):
        try: return f(*a)
        except Exception as ex: print("retry", k, str(ex)[:120], flush=True); time.sleep(10 * (k + 1))
    return f(*a)
D = hox1_discs(); S = sparc(); rows = []
for _, r in (D.iloc[:0] if os.path.exists(os.path.join(OUT, "discs.csv")) else D).iterrows():
    nm, ra, de, z = ned(r["name"]); dist, reff = S[r["name"]]
    rows.append(dict(name=r["name"], ned=nm, ra=ra, dec=de, cz=z * C if z is not None else np.nan, D=dist, Reff_kpc=reff, Reff=reff / (dist * 1e3) * 206264.8, lgMs=r.lgMs, fg=r.fg))
    print(rows[-1], flush=True)
if rows: Dd = pd.DataFrame(rows); Dd["search"] = np.maximum(60., 2 * Dd.Reff); Dd.to_csv(os.path.join(OUT, "discs.csv"), index=False)
else: Dd = pd.read_csv(os.path.join(OUT, "discs.csv"))
SS, DS = [], []
for _, r in Dd.iterrows():
    if not np.isfinite(r.ra): continue
    z0, z1 = (r.cz - 300) / C, (r.cz + 300) / C; rad = r.search / 60
    cols = ",".join("l.%s_flux, l.%s_flux_err" % (c, c) for c in ("h_alpha", "h_beta", "nii_6584", "oiii_5007"))
    d = retry(sql, "SELECT n.distance*60 AS sep_arcsec, s.specobjid, s.ra, s.dec, s.z, s.class, s.survey, s.run2d, s.plate, s.mjd, s.fiberid, %s FROM dbo.fGetNearbySpecObjEq(%.6f,%.6f,%.4f) n "
            "JOIN SpecObj s ON s.specobjid=n.specobjid LEFT JOIN galSpecLine l ON l.specobjid=s.specobjid WHERE s.z BETWEEN %.6f AND %.6f" % (cols, r.ra, r.dec, rad, z0, z1))
    if len(d): d.insert(0, "name", r["name"]); SS.append(d)
    e = retry(tap, "SELECT targetid,mean_fiber_ra,mean_fiber_dec,z,zwarn,spectype,program,survey FROM desi_dr1.zpix WHERE 't' = q3c_radial_query(mean_fiber_ra,mean_fiber_dec,%.6f,%.6f,%.6f) AND z BETWEEN %.6f AND %.6f" % (r.ra, r.dec, rad / 60, z0, z1))
    if len(e): e.insert(0, "name", r["name"]); DS.append(e)
    print(r["name"], "SDSS", len(d), "DESI", len(e), flush=True)
Sn = pd.concat(SS) if SS else pd.DataFrame(); Sn.to_csv(os.path.join(OUT, "sdss_near.csv"), index=False)
Dn = pd.concat(DS) if DS else pd.DataFrame(); Dn.to_csv(os.path.join(OUT, "desi_near.csv"), index=False)
for _, s in Sn.drop_duplicates("specobjid").iterrows():
    base = "eboss/spectro/redux/v5_13_2" if str(s.run2d).startswith("v5") else "sdss/spectro/redux/%s" % s.run2d
    fn = "spec-%04d-%05d-%04d.fits" % (s.plate, s.mjd, s.fiberid); p = os.path.join(OUT, "spectra", fn)
    if os.path.exists(p): continue
    for k in range(3):
        try: open(p, "wb").write(urllib.request.urlopen("https://data.sdss.org/sas/dr17/%s/spectra/lite/%04d/%s" % (base, s.plate, fn), timeout=300).read()); break
        except Exception as ex: print("retry", fn, ex); time.sleep(5)
print("SDSS spectra", len(Sn.drop_duplicates("specobjid")), "DESI redshifts", len(Dn))
