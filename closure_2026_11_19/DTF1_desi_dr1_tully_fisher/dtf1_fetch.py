"""DTF1 fetch: public DESI DR1 + SGA-2020 tables for the Tully-Fisher reconstruction (FROZEN_CRITERIA.md section 0).

usage: python3 -I -B dtf1_fetch.py <lane_dir> <data_dir>
Writes into <data_dir> (untracked): pv_rows.csv, sga.csv, centres.csv, fetch_log.json. Queries the NOIRLab Astro Data
Lab TAP service anonymously. Computes no graded number (geometry only, to choose which sky pixels to query).
"""
import csv, hashlib, io, json, math, os, sys, time, urllib.parse, urllib.request
import numpy as np

LANE, DATA = sys.argv[1], sys.argv[2]
TAP = "https://datalab.noirlab.edu/tap/sync"
UA = {"User-Agent": "research-client/1.0"}
LOG = {"queries": []}


def tap(query, tries=8):
    body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query}).encode()
    for k in range(tries):
        try:
            t0 = time.time()
            req = urllib.request.Request(TAP, data=body, headers=UA)
            with urllib.request.urlopen(req, timeout=600) as r:
                txt = r.read().decode()
            if txt.lstrip().startswith("<?xml") or "QUERY_STATUS" in txt[:500]:
                raise RuntimeError(txt[:400])
            rows = list(csv.DictReader(io.StringIO(txt)))
            LOG["queries"].append({"q": query[:300], "n": len(rows), "s": round(time.time() - t0, 1)})
            return rows
        except Exception as e:  # retry
            print("  retry", k, str(e)[:200], flush=True)
            time.sleep(15 * (k + 1))
    raise RuntimeError("TAP failed: " + query[:200])


def count(query):
    return int(list(tap(query)[0].values())[0])


def write(path, rows):
    if not rows:
        raise RuntimeError("no rows for " + path)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)


ZCOLS = ("targetid, survey, program, mean_fiber_ra, mean_fiber_dec, z, zerr, zwarn, deltachi2, spectype, "
         "coadd_fiberstatus, zcat_primary, scnd_target, sv1_scnd_target, sv3_scnd_target, bgs_target, nest4096")
PVMAIN = "(scnd_target > 0 AND MOD(FLOOR(scnd_target / 8796093022208.0), 64) > 0)"
PVSV = ("((sv3_scnd_target > 0 AND MOD(FLOOR(sv3_scnd_target / 8796093022208.0), 64) > 0) OR "
        "(sv1_scnd_target > 0 AND MOD(FLOOR(sv1_scnd_target / 32768.0), 4) > 0))")

# ---------------------------------------------------------------- R1: PV rows
pv_path = os.path.join(DATA, "pv_rows.csv")
if not os.path.exists(pv_path):
    n_main = count(f"SELECT COUNT(*) FROM desi_dr1.zpix WHERE {PVMAIN}")
    n_sv = count(f"SELECT COUNT(*) FROM desi_dr1.zpix WHERE {PVSV}")
    n_all = count(f"SELECT COUNT(*) FROM desi_dr1.zpix WHERE {PVMAIN} OR {PVSV}")
    rows = []
    for lo in range(0, 360, 10):
        q = (f"SELECT {ZCOLS} FROM desi_dr1.zpix WHERE ({PVMAIN} OR {PVSV}) "
             f"AND mean_fiber_ra >= {lo} AND mean_fiber_ra < {lo + 10}")
        r = tap(q)
        print(f"PV RA {lo}-{lo + 10}: {len(r)}", flush=True)
        rows += r
    LOG["pv"] = {"n_main": n_main, "n_sv": n_sv, "n_all": n_all, "n_fetched": len(rows)}
    if len(rows) != n_all:
        raise RuntimeError(f"PV row count mismatch {len(rows)} vs {n_all} (NaN RA rows?)")
    write(pv_path, rows)

# ---------------------------------------------------------------- R2: SGA ellipse + tractor
sga_path = os.path.join(DATA, "sga.csv")
if not os.path.exists(sga_path):
    n_sga = count("SELECT COUNT(*) FROM sga2020.ellipse")
    cols = ("e.sga_id, e.galaxy, e.ra, e.dec, e.pa, e.ba, e.sma_sb26, e.d26, e.r_sma50, e.g_mag_sb26, e.r_mag_sb26, "
            "e.z_mag_sb26, e.group_mult, e.group_primary, e.morphtype, e.z_leda, "
            "t.sersic, t.ebv, t.flux_w1, t.flux_ivar_w1, t.flux_g, t.flux_r, t.shape_r, t.type, t.ref_cat")
    rows = []
    cdir = os.path.join(DATA, "sga_chunks"); os.makedirs(cdir, exist_ok=True)
    for lo in range(0, 360, 10):
        cp = os.path.join(cdir, f"sga_{lo:03d}.csv")
        if os.path.exists(cp):
            r = list(csv.DictReader(open(cp, newline="")))
        else:
            q = (f"SELECT {cols} FROM sga2020.ellipse e LEFT JOIN sga2020.tractor t ON e.sga_id = t.sga_id "
                 f"WHERE e.ra >= {lo} AND e.ra < {lo + 10}")
            r = tap(q)
            write(cp, r)
        print(f"SGA RA {lo}-{lo + 10}: {len(r)}", flush=True)
        rows += r
    LOG["sga"] = {"n_ellipse": n_sga, "n_fetched": len(rows)}
    write(sga_path, rows)

# ---------------------------------------------------------------- R3: centre spectra by nest4096 pixel
cen_path = os.path.join(DATA, "centres.csv")
if not os.path.exists(cen_path):
    import healpy as hp
    sga = list(csv.DictReader(open(sga_path)))
    pv = list(csv.DictReader(open(pv_path)))

    def f(x):
        try:
            return float(x)
        except Exception:
            return float("nan")

    sra = np.array([f(s["ra"]) for s in sga]); sdec = np.array([f(s["dec"]) for s in sga])
    r26 = np.array([f(s["sma_sb26"]) for s in sga])
    ok = np.isfinite(sra) & np.isfinite(sdec) & np.isfinite(r26) & (r26 > 0)
    from scipy.spatial import cKDTree

    def vec(ra, dec):
        ra, dec = np.radians(ra), np.radians(dec)
        return np.c_[np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]

    idx = np.where(ok)[0]
    tree = cKDTree(vec(sra[idx], sdec[idx]))
    pra = np.array([f(p["mean_fiber_ra"]) for p in pv]); pdec = np.array([f(p["mean_fiber_dec"]) for p in pv])
    good = np.isfinite(pra) & np.isfinite(pdec)
    pvv = vec(pra[good], pdec[good])
    rmax = 2 * math.sin(math.radians(300.0 / 3600) / 2)
    hosts = set()
    for i, nb in enumerate(tree.query_ball_point(pvv, rmax)):
        if not nb:
            continue
        nb = np.array(nb)
        d = 2 * np.arcsin(np.linalg.norm(vec(sra[idx[nb]], sdec[idx[nb]]) - pvv[i], axis=1) / 2) * 206264.806
        u = d / r26[idx[nb]]
        j = int(np.argmin(u))
        if 0.2 <= u[j] <= 0.6:
            hosts.add(int(idx[nb[j]]))
    hosts = sorted(hosts)
    pix = set()
    for h in hosts:
        for dra, ddec in ((0, 0), (2, 0), (-2, 0), (0, 2), (0, -2)):
            ra = sra[h] + dra / 3600 / max(math.cos(math.radians(sdec[h])), 1e-3)
            de = sdec[h] + ddec / 3600
            pix.add(int(hp.ang2pix(4096, math.radians(90 - de), math.radians(ra), nest=True)))
    pix = sorted(pix)
    print(f"hosts with a 0.2-0.6 R26 PV fibre: {len(hosts)}; centre pixels: {len(pix)}", flush=True)
    rows = []
    for k in range(0, len(pix), 400):
        chunk = ",".join(str(p) for p in pix[k:k + 400])
        rows += tap(f"SELECT {ZCOLS} FROM desi_dr1.zpix WHERE nest4096 IN ({chunk})")
        if (k // 400) % 10 == 0:
            print(f"  centres {k}/{len(pix)}: {len(rows)} rows", flush=True)
    LOG["centres"] = {"n_hosts_loose": len(hosts), "n_pixels": len(pix), "n_rows": len(rows)}
    write(cen_path, rows)

for fn in ("pv_rows.csv", "sga.csv", "centres.csv"):
    p = os.path.join(DATA, fn)
    LOG.setdefault("sha256", {})[fn] = hashlib.sha256(open(p, "rb").read()).hexdigest()
old = {}
lp = os.path.join(DATA, "fetch_log.json")
if os.path.exists(lp):
    old = json.load(open(lp))
old.update({k: v for k, v in LOG.items() if k != "queries"})
old.setdefault("queries", []).extend(LOG["queries"])
json.dump(old, open(lp, "w"), indent=1)
print(json.dumps({k: v for k, v in old.items() if k != "queries"}, indent=1))
