"""SMD2, step 1d: measured distances (not from speeds) for SMD1's discs of the other surveys, so that WALLABY is not the only set that is mended. Positions from NED by name; distances from Cosmicflows-4 (on disk). No rotation speed is read.
python3 -W ignore -B smd2_others.py -> smd2_others.csv      Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED"""
import sys, io, re, urllib.parse, urllib.request; sys.dont_write_bytecode = True
from concurrent.futures import ThreadPoolExecutor
from smd2_contest import *
R = [r for r in csv.DictReader(open(os.path.join(H, "..", "SMD1_the_lag_in_small_discs", "smd1_discs.csv"))) if r["set"] in "SLKT"]; ALIAS = {"CVnIdwA": "CVn I dwarf A", "WLM": "WLM", "HARO_29": "Haro 29", "HARO_36": "Haro 36", "AM0704582": "AM 0704-582", "D500-2": "[SBS92] D500-2", "D575-2": "[SBS92] D575-2"}
def name(n):
    if n in ALIAS: return ALIAS[n]
    m = re.match(r"^(ESO)(\d+)G(\d+)$", n); 
    if m: return "ESO %s-G%s" % (m[2], m[3])
    m = re.match(r"^([A-Z]+)_?(\d+)$", n); return "%s %s" % (m[1], m[2]) if m else n
def pos(r):
    d = urllib.parse.urlencode({"json": '{"name":{"v":"%s"}}' % name(r["name"])}).encode()
    for _ in range(2):
        try: q = json.loads(urllib.request.urlopen(urllib.request.Request("https://ned.ipac.caltech.edu/srs/ObjectLookup", data=d, headers={"User-Agent": "python-urllib"}), timeout=20).read()); p = q["Preferred"]; return p["Name"], float(p["Position"]["RA"]), float(p["Position"]["Dec"])
        except Exception as e: err = repr(e)[:60]
    return err, float("nan"), float("nan")
import json
with ThreadPoolExecutor(6) as p: Q = list(p.map(pos, R))
c = cf4(); u = M.unit(c["ra"], c["dec"]); w = csv.writer(open(os.path.join(H, "smd2_others.csv"), "w")); w.writerow("name set ned D_table D_measured kind error_mag sep_arcmin".split()); lost = []; o = []
for r, q in zip(R, Q):
    if q[1] != q[1]: lost.append((r["name"], q[0])); continue
    s = np.degrees(np.arccos(np.clip(u @ M.unit(np.array([q[1]]), np.array([q[2]]))[0], -1, 1))) * 60; j = int(np.argmin(s))
    if s[j] < 1.5 and c["e"][j] <= .30: w.writerow([r["name"], r["set"], q[0], r["D"], "%.3f" % c["D"][j], c["kind"][j], c["e"][j], "%.2f" % s[j]]); o.append((r["set"], r["name"], float(r["D"]), c["D"][j], c["kind"][j], float(r["log_gas_over_stars"])))
print("asked", len(R), "; no position:", lost); 
for s, n, a, b, k, x in o: print("%s %-10s table %.2f measured %.2f %s  shift of the miss %+.3f  gas share %+.2f" % (s, n, a, b, k, -.5 * math.log10(b / a), x))
