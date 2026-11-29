#!/usr/bin/env python3
"""TRG1 fetch (S1-S3 of FROZEN_CRITERIA.md): NED-D per object, VizieR cones, MAST CAOM cones.
Raw outputs go to _external_data/trg1/ (small text files). Run: python3 -I trg1_fetch.py [s1|s2|s3|all]
Adopts nothing.  kappa = 1/2 FITTED; not theory closed."""
import os, sys, time, json, re, html, urllib.parse, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
RAW = os.path.join(REPO, "_external_data", "trg1"); os.makedirs(RAW, exist_ok=True)
UA = {"User-Agent": "research-script/1.0"}

def vtab(fn):
    L = [l.rstrip("\n").split("\t") for l in open(fn) if not l.startswith("#") and l.strip()]
    h = [x.strip() for x in L[0]]
    return [dict(zip(h, [x.strip() for x in r])) for r in L[3:]]

FRIDA = ["AGC 103435", "AGC 114905", "AGC 121790", "AGC 189096", "AGC 198477", "AGC 198540", "AGC 219199", "AGC 226721",
         "AGC 238961", "AGC 238984", "AGC 242019", "AGC 258576"]
MIR = ["UGC 6438", "UGC 7983", "UGC 9500", "AGC 191707", "AGC 220901", "AGC 733302"]

def targets():
    T = []
    for r in vtab(os.path.join(REPO, "real_research", "data", "alfalfa_huds_leisman2017.tsv")):
        if not r["AGC"].isdigit(): continue
        nm = "AGC " + r["AGC"]
        T.append(dict(name=nm, set="F" if nm in FRIDA else "H", ra=float(r["RAJ2000"]), dec=float(r["DEJ2000"]),
                      cz=float(r["cz"]), Dcat=float(r["Dist"])))
    have = {t["name"] for t in T}
    for nm in FRIDA + MIR:
        if nm in have: continue
        T.append(dict(name=nm, set="F" if nm in FRIDA else "M", ra=None, dec=None, cz=None, Dcat=None))
    return T

def get(url, tries=3, timeout=90):
    for k in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            return urllib.request.urlopen(req, timeout=timeout).read().decode("utf-8", "replace")
        except Exception as e:
            err = repr(e); time.sleep(3 * (k + 1))
    return "FETCH_FAILED " + err

def ned_pos(nm):
    u = "https://ned.ipac.caltech.edu/srs/ObjectLookup"
    data = json.dumps({"name": {"v": nm}}).encode()
    try:
        req = urllib.request.Request(u, data=data, headers=dict(UA, **{"Content-Type": "application/json"}))
        j = json.loads(urllib.request.urlopen(req, timeout=60).read())
        p = j["Preferred"]["Position"]; return p["RA"], p["Dec"], j["Preferred"].get("Redshift", {}).get("Value")
    except Exception as e:
        return None, None, repr(e)

def s1(T):
    out = {}
    for t in T:
        fn = os.path.join(RAW, "nedd_" + t["name"].replace(" ", "") + ".html")
        if not os.path.exists(fn):
            txt = get("https://ned.ipac.caltech.edu/cgi-bin/nDistance?name=" + urllib.parse.quote_plus(t["name"]))
            open(fn, "w").write(txt); time.sleep(1.0)
        txt = open(fn, errors="replace").read()
        s = re.sub(r"\s+", " ", html.unescape(re.sub("<[^>]+>", " ", txt)))
        m = re.search(r"(\d+) Distances? found", s)
        n = int(m.group(1)) if m else (0 if "No distance" in s or "no distance" in s else -1)
        rows = []
        if "Individually Referenced" in s:
            body = s.split("(as published)", 1)[-1]
            body = body.split("Back to NED", 1)[0]
            rows = re.findall(r"(\d\d\.\d+)\s+(?:(\d\.\d+)\s+)?(\d+\.\d+)\s+([A-Za-z][A-Za-z \-\(\)/]+?)\s+(\d{4}[A-Za-z&\.]{1,}[\w\.&]*)", body)
        out[t["name"]] = dict(n=n, rows=[dict(mu=float(a), emu=(float(b) if b else None), D=float(c), method=d.strip(), ref=e)
                                         for a, b, c, d, e in rows], raw_summary=s[:200] if n < 0 else "")
    json.dump(out, open(os.path.join(RAW, "s1_nedd.json"), "w"), indent=1)
    return out

CATS = {"CF4": "J/ApJ/944/94", "CF3": "J/AJ/152/50", "EDD_TRGB_Anand2021": "J/AJ/162/80", "UNGC": "J/AJ/145/101"}
def s2(T):
    out = {}
    for t in T:
        if t["ra"] is None: continue
        out[t["name"]] = {}
        for key, cat in CATS.items():
            fn = os.path.join(RAW, f"viz_{key}_{t['name'].replace(' ', '')}.tsv")
            if not os.path.exists(fn):
                q = urllib.parse.urlencode({"-source": cat, "-c": f"{t['ra']:.5f} {t['dec']:+.5f}", "-c.rs": "30",
                                            "-out.max": "50", "-out.all": "", "-out.form": "|"})
                txt = get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + q)
                open(fn, "w").write(txt); time.sleep(0.4)
            txt = open(fn, errors="replace").read()
            lines = [l for l in txt.splitlines() if l and not l.startswith("#")]
            out[t["name"]][key] = lines
    json.dump(out, open(os.path.join(RAW, "s2_vizier.json"), "w"), indent=1)
    return out

def mast(ra, dec, rad_deg):
    """CAOM cone restricted to the HST and JWST collections (Mast.Caom.Filtered.Position)."""
    req = {"service": "Mast.Caom.Filtered.Position", "format": "json",
           "params": {"columns": "*", "filters": [{"paramName": "obs_collection", "values": ["HST", "JWST"]}],
                      "position": f"{ra}, {dec}, {rad_deg}"}}
    data = "request=" + urllib.parse.quote(json.dumps(req))
    for k in range(3):
        try:
            r = urllib.request.Request("https://mast.stsci.edu/api/v0/invoke", data=data.encode(),
                                       headers=dict(UA, **{"Content-Type": "application/x-www-form-urlencoded"}))
            return json.loads(urllib.request.urlopen(r, timeout=200).read())
        except Exception as e:
            err = repr(e); time.sleep(4 * (k + 1))
    return {"error": err}

def s3(T):
    out = {}
    for t in T:
        if t["ra"] is None: continue
        fn = os.path.join(RAW, "mastf_" + t["name"].replace(" ", "") + ".json")
        if not os.path.exists(fn):
            j = mast(t["ra"], t["dec"], 3.0 / 60.0)
            json.dump(j, open(fn, "w")); time.sleep(0.5)
        j = json.load(open(fn))
        if "error" in j: out[t["name"]] = dict(error=j["error"]); continue
        keep = []
        for d in j.get("data", []):
            if d.get("obs_collection") not in ("HST", "JWST"): continue
            if d.get("dataproduct_type") not in ("image", "cube", "spectrum", None): pass
            keep.append({k: d.get(k) for k in ("obs_collection", "instrument_name", "filters", "t_exptime", "proposal_id",
                                               "target_name", "dataproduct_type", "intentType", "s_ra", "s_dec",
                                               "calib_level", "obs_id", "t_min", "s_region")})
        out[t["name"]] = dict(n_all=len(j.get("data", [])), hst_jwst=keep)
    json.dump(out, open(os.path.join(RAW, "s3_mast.json"), "w"), indent=1)
    return out

if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    T = targets()
    for t in T:
        if t["ra"] is None:
            ra, dec, z = ned_pos(t["name"]); t["ra"], t["dec"] = ra, dec; t["ned_z"] = z; time.sleep(0.5)
    json.dump(T, open(os.path.join(RAW, "targets.json"), "w"), indent=1)
    print("targets", len(T), sum(t["ra"] is None for t in T), "unresolved")
    t0 = time.time()
    if what in ("s1", "all"): r = s1(T); print("S1 done", len(r), f"{time.time()-t0:.0f}s")
    if what in ("s2", "all"): r = s2(T); print("S2 done", len(r), f"{time.time()-t0:.0f}s")
    if what in ("s3", "all"): r = s3(T); print("S3 done", len(r), f"{time.time()-t0:.0f}s")
