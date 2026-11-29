#!/usr/bin/env python3
"""TRG1 S2b (AMENDMENTS A4): PGC via HyperLEDA cone, then EDD CMDs/TRGB per PGC.
Run: python3 -I trg1_edd.py -> _external_data/trg1/s2b_edd.json.  Adopts nothing.  kappa = 1/2 FITTED; not theory closed."""
import os, json, re, html, time, subprocess, urllib.parse, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
RAW = os.path.join(REPO, "_external_data", "trg1")
UA = {"User-Agent": "research-script/1.0"}
def get(url):
    for k in range(3):
        try: return urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=90).read().decode("utf-8", "replace")
        except Exception as e: err = repr(e); time.sleep(3 * (k + 1))
    return "FETCH_FAILED " + err
def pgc_of(ra, dec):
    q = urllib.parse.urlencode({"-source": "VII/237", "-c": f"{ra:.5f} {dec:+.5f}", "-c.rs": "30", "-out": "PGC,ANames", "-sort": "_r"})
    t = get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?" + q)
    rows = [l for l in t.splitlines() if l and not l.startswith("#")][3:]
    return [int(l.split("\t")[0]) for l in rows if l.split("\t")[0].strip().isdigit()]
def edd(pgc):
    fn = os.path.join(RAW, f"edd_cmd_{pgc}.html")
    if not os.path.exists(fn):
        # curl (system CA store): python's own SSL store does not verify EDD's certificate chain
        r = subprocess.run(["curl", "-sL", "-m", "90", f"https://edd.ifa.hawaii.edu/get_cmd.php?pgc={pgc}"], capture_output=True, text=True)
        open(fn, "w").write(r.stdout if r.returncode == 0 else "FETCH_FAILED curl " + str(r.returncode)); time.sleep(0.5)
    s = re.sub(r"\s+", " ", html.unescape(re.sub("<[^>]+>", " ", open(fn, errors="replace").read())))
    i = s.find("Results from the CMDs/TRGB catalog")
    if i < 0: return dict(status="FETCH_FAILED" if "FETCH_FAILED" in s or "Not Found" in s else "no catalogue section")
    body = s[i:].split("I will search in", 1)[-1].strip()
    m = re.search(r"(\S+) (\d+) \d+ (\S+) ([\d\.]+) (\d+) (\S+) ", body)
    if not m or int(m.group(2)) != pgc: return dict(status="no TRGB entry")
    dm = re.search(r"-4\.\d\d (\d\d\.\d\d) (\d\d\.\d\d) (\d\d\.\d\d)", body)
    return dict(status="TRGB", name=m.group(3), D814=float(m.group(4)), program=m.group(5), cam=m.group(6),
                DM_tip=[float(x) for x in dm.groups()] if dm else None, text=body[:400])
if __name__ == "__main__":
    T = json.load(open(os.path.join(RAW, "targets.json")))
    out = {"KA KDG215 PGC44055": edd(44055)}
    for t in T:
        p = pgc_of(t["ra"], t["dec"]); time.sleep(0.3)
        out[t["name"]] = dict(pgc=p, edd={str(q): edd(q) for q in p[:2]}) if p else dict(pgc=[], edd={}, note="no PGC")
    json.dump(out, open(os.path.join(RAW, "s2b_edd.json"), "w"), indent=1)
    print("KA", out["KA KDG215 PGC44055"])
    n = sum(1 for k, v in out.items() if k.startswith("AGC") or k.startswith("UGC"))
    print("rows", n, "with PGC", sum(1 for k, v in out.items() if not k.startswith("KA") and v["pgc"]),
          "with TRGB", [k for k, v in out.items() if not k.startswith("KA") and any(e.get("status") == "TRGB" for e in v["edd"].values())])
