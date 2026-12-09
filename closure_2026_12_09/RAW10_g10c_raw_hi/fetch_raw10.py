#!/usr/bin/env python3
"""RAW10 fetch (FROZEN_CRITERIA.md section 0-1). Official archives only; data files only; into raw/<source>/.
Writes raw/manifest.json (url, bytes, sha256 per file) and samples.json (objects, framing values).
Run: python3 -I fetch_raw10.py   (from this folder). Throttled; resumable (skips files present)."""
import os, sys, json, math, time, re, hashlib, urllib.request, urllib.parse, csv
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
DATA = os.path.join(REPO, "real_research", "data"); RAW = os.path.join(HERE, "raw")
UA = {"User-Agent": "astro-research-client"}
MAN_P = os.path.join(RAW, os.environ.get("RAW10_MAN", "manifest.json"))   # second process: own manifest
MAN = json.load(open(MAN_P)) if os.path.exists(MAN_P) else {}
BUDGET = 20e9; PER_FILE = 5e9


def get(url, path, tries=5):
    if os.path.exists(path) and os.path.getsize(path) > 0:
        return True
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tot = sum(v["bytes"] for v in MAN.values())
    if tot > BUDGET: sys.exit("BUDGET STOP: total over 20 GB")
    for k in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
                n = int(r.headers.get("Content-Length") or 0)
                if n > PER_FILE: sys.exit(f"SIZE STOP: {url} {n} bytes")
                b = r.read()
            open(path, "wb").write(b)
            MAN[os.path.relpath(path, RAW)] = dict(url=url, bytes=len(b), sha256=hashlib.sha256(b).hexdigest())
            json.dump(MAN, open(MAN_P, "w"), indent=0)
            time.sleep(0.7); return True
        except Exception as e:
            print("  retry", k, url[:90], str(e)[:60], flush=True); time.sleep(3 + 4 * k)
    return False


def vtab(p):
    hdr = None; rows = []
    for l in open(p):
        if l.startswith("#") or not l.strip(): continue
        q = [x.strip() for x in l.rstrip("\n").split("\t")]
        if hdr is None: hdr = q; continue
        if q[0] and set(q[0]) <= set("-"): continue
        if len(q) == len(hdr) and any(q): rows.append(dict(zip(hdr, q)))
    return rows


def hms(s, ra):
    neg = s.strip().startswith("-"); p = [abs(float(x)) for x in re.split("[: ]+", s.strip())]
    v = p[0] + p[1] / 60 + p[2] / 3600
    return v * 15 if ra else (-v if neg else v)


# ---------------------------------------------------------------- samples
huds = [r["name"] for r in csv.DictReader(open(os.path.join(REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team", "hiw1_table.csv"))) if r["set"] == "HUD"]
LEIS = {"AGC " + r["AGC"]: r for r in vtab(os.path.join(DATA, "alfalfa_huds_leisman2017.tsv")) if r["AGC"].isdigit()}
S = []
for nm in huds + ["AGC 114905"]:
    L = LEIS[nm]; D = float(L["Dist"]); rh = float(L["rh"])
    S.append(dict(name=nm, kind="hud" if nm != "AGC 114905" else "agc114905", agc=L["AGC"], ra=float(L["RAJ2000"]),
                  dec=float(L["DEJ2000"]), cz=float(L["cz"]), r_guess_arcsec=rh / (D * 1e3) * 206265))
# symmetry set: SPARC within 1' of an a100 source, Q <= 2, i >= 30
pos = json.load(open(os.path.join(DATA, "sparc_positions_merged.json")))
SP = {r["name"]: r for r in csv.DictReader(open(os.path.join(DATA, "sparc_master_clean.csv")))}
REFF = {}
for ln in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
    p = ln.split()
    if len(p) >= 19:
        try: REFF[p[0]] = float(p[9])
        except ValueError: pass
A = []
for r in vtab(os.path.join(DATA, "alfalfa_a100_positions.tsv")):
    try: A.append((r["AGC"], hms(r["RAJ2000"], 1), hms(r["DEJ2000"], 0), float(r["Vhel"])))
    except Exception: pass
for nm, q in pos.items():
    s = SP.get(nm)
    if s is None or int(s["Q"]) > 2 or float(s["inc"]) < 30: continue
    best = None
    for a in A:
        d = math.hypot((a[1] - q["ra"]) * math.cos(math.radians(q["dec"])), a[2] - q["dec"]) * 60
        if d < 1.0 and (best is None or d < best[0]): best = (d, a)
    if best:
        D = float(s["D_Mpc"]); a = best[1]
        S.append(dict(name=nm, kind="sparc", agc=a[0].lstrip("0") or "0", ra=q["ra"], dec=q["dec"], cz=a[3],
                      r_guess_arcsec=REFF.get(nm, 2.0) / (D * 1e3) * 206265))
print(len(S), "objects:", sum(o["kind"] == "hud" for o in S), "HUD,", sum(o["kind"] == "sparc" for o in S), "SPARC", flush=True)
json.dump(S, open(os.path.join(HERE, "samples.json"), "w"), indent=0)

# ---------------------------------------------------------------- fetch
for i, o in enumerate(S):
    agc = o["agc"].lstrip("0") or "0"; tag = o["name"].replace(" ", "_")
    # NED ALFALFA a100 spectrum: read the folder from NED's search page
    sp = os.path.join(RAW, "ned_alfalfa", f"{tag}.fits.gz")
    if not os.path.exists(sp) and not os.environ.get("RAW10_SKIP_NED"):
        # AGC numbers below 13000 are UGC numbers; NED does not resolve "AGC n" for them
        q = urllib.parse.urlencode(dict(objname=(f"UGC {agc}" if int(agc) < 13000 else f"AGC {agc}"), extend="no", detail=0, preview=1, numpp=20, bandpass="ANY", line="ANY"))
        page = os.path.join(RAW, "ned_alfalfa", "search", f"{tag}.html")
        if get("https://ned.ipac.caltech.edu/cgi-bin/NEDspectra?" + q, page):
            h = open(page, errors="replace").read()
            m = re.search(r"/spc1/2018/2018ApJ\.\.\.861\.\.\.49H/([^/\"']+)/[A-Za-z0-9]+_[^:/\"']+:S:HI:hgk2018\.fits\.gz", h)   # AGC_, UGC_, NGC_ ... prefixes
            if m: get("https://ned.ipac.caltech.edu" + m.group(0), sp)
            else: print("  no a100 spectrum on NED page:", o["name"], flush=True)
    # DR10 cutout (framing only from the catalogue radius): 8 r each side, 200-800 px
    want = 16 * o["r_guess_arcsec"]; pix = 0.262
    npx = int(min(800, max(200, want / pix)))
    if want / pix > 800: pix = round(want / 800, 3); npx = 800
    o["pixscale"], o["npx"] = pix, npx
    cu = os.path.join(RAW, "legacy_dr10", f"{tag}.fits")
    get(f"https://www.legacysurvey.org/viewer/fits-cutout?ra={o['ra']:.6f}&dec={o['dec']:.6f}&layer=ls-dr10&pixscale={pix}&bands=grz&size={npx}&invvar&maskbits", cu)
    get(f"https://www.legacysurvey.org/viewer/coadd-psf/?ra={o['ra']:.6f}&dec={o['dec']:.6f}&layer=ls-dr10", os.path.join(RAW, "legacy_dr10", "psf", f"{tag}.fits"))
    get(f"https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr={o['ra']:.5f}+{o['dec']:.5f}+equ+j2000&regSize=2.0", os.path.join(RAW, "irsa_dust", f"{tag}.xml"))
    if i % 10 == 0: print(i, o["name"], f"{sum(v['bytes'] for v in MAN.values())/1e6:.0f} MB", flush=True)
if not os.environ.get("RAW10_SKIP_NED"): json.dump(S, open(os.path.join(HERE, "samples.json"), "w"), indent=0)
print("done", f"{sum(v['bytes'] for v in MAN.values())/1e6:.0f} MB", flush=True)
