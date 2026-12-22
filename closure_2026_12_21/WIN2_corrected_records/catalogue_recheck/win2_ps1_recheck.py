#!/usr/bin/env python3
"""WIN2: were the companions that the earlier versions removed as "not detected" in Pan-STARRS really not detected?

The earlier checks asked VizieR's copy of Pan-STARRS DR2 (II/389). Here the survey's own archive at MAST is asked, for every star with that verdict in either list
and for controls: stars the earlier check called CONSISTENT and stars it called INCONSISTENT, taken in the order of their identifiers. Rule unchanged: within 3 arcsec;
CONSISTENT if the Pan-STARRS position lies within 200 mas of the Gaia DR4 position moved to the Pan-STARRS epoch, and, where the star moved by more than 300 mas,
closer to it than to the unmoved position. VizieR's copy has no entry with fewer than three detections (the smallest number in all 416 earlier look-ups with an entry
is 3, and the entries of this archive with fewer are missing there), so the same cut is made here; the last column gives the detections of the best entry without the cut.
Only positions of stars are sent. A look-up without a complete answer stops the script.

  python3 -B win2_ps1_recheck.py        writes win2_ps1_recheck.csv and .out. Information only: no star enters or leaves a list; adopts nothing
"""
import concurrent.futures as cf, csv, io, json, math, os, time, urllib.parse, urllib.request
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "..", "closure_2026_12_18"); out = []; say = lambda s: (print(s), out.append(s)); rd = lambda *p: list(csv.DictReader(open(os.path.join(W, *p), encoding="utf-8")))
API = "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/mean.json"; COL = ["objID", "raMean", "decMean", "epochMean", "nDetections"]


def ask(r):
    q = urllib.parse.urlencode(dict(ra=r["ra"], dec=r["dec"], radius=3 / 3600, columns="[" + ",".join(COL) + "]")); err = None
    for k in range(5):
        try:
            with urllib.request.urlopen(urllib.request.Request(API + "?" + q, headers={"User-Agent": "catalogue-check"}), timeout=60) as fh: d = json.load(fh)
            names = [c["name"] if isinstance(c, dict) else c for c in d["info"]]; assert set(COL) <= set(names), names
            return [dict(zip(names, x)) for x in d["data"]]
        except Exception as e: err = e; time.sleep(3 * (k + 1))
    raise SystemExit(f"no complete answer for {r['third_sid']}: {err}")


def verdict(r, hits, cut=3):
    ra, dec, pa, pd = (float(r[k]) for k in ("ra", "dec", "pmra", "pmdec")); best = None
    for h in hits:
        if int(h["nDetections"]) < cut: continue
        dt = 2000 + (float(h["epochMean"]) - 51544.5) / 365.25 - 2017.5; x, y = (float(h["raMean"]) - ra) * math.cos(math.radians(dec)) * 3.6e6, (float(h["decMean"]) - dec) * 3.6e6   # mas from the DR4 position
        c = (math.hypot(x - pa * dt, y - pd * dt), math.hypot(x, y), math.hypot(pa, pd) * abs(dt), int(h["nDetections"]), dt + 2017.5); best = c if best is None or c < best else best
    if best is None: return "NO_DETECTION", None
    return ("CONSISTENT" if best[0] < 200 and (best[2] <= 300 or best[0] < best[1]) else "INCONSISTENT"), best


J, F = [], {}
for tag, lane, d in (("262 list", "WBC14", "WBC14_wbc13_verification"), ("98 list", "WBC16", "WBC16_wbc15_verification")):
    fin = {r["third_sid"]: r for r in rd(d, lane + "_final.csv")}; F[tag] = fin; by = {}
    for r in rd(d, lane + "_ps1.csv"): by.setdefault(r["status"], []).append(r["third_sid"])
    J += [(tag, s, "NO_DETECTION") for s in sorted(by["NO_DETECTION"], key=int)] + [(tag, s, k) for k in ("CONSISTENT", "INCONSISTENT") for s in sorted(by.get(k, []), key=int)[:8 if tag == "262 list" else 4]]
with cf.ThreadPoolExecutor(5) as ex: A = list(ex.map(lambda j: ask(F[j[0]][j[1]]), J))
R = []
for (tag, s, old), hits in zip(J, A):
    r = F[tag][s]; (now, b), (_, a) = verdict(r, hits), verdict(r, hits, 0); R.append(dict(list=tag, dr4_source_id=s, G=f"{float(r['G']):.2f}", earlier=old, now=now, offset_mas=f"{b[0]:.0f}" if b else "", offset_without_motion_mas=f"{b[1]:.0f}" if b else "", detections=b[3] if b else "", epoch=f"{b[4]:.2f}" if b else "", detections_without_the_cut=a[3] if a else "", also_removed_for=";".join(x for x in r["fail"].split(";") if x and "PS1" not in x.upper())))
with open(os.path.join(HERE, "win2_ps1_recheck.csv"), "w", newline="", encoding="utf-8") as fh: w = csv.DictWriter(fh, list(R[0])); w.writeheader(); w.writerows(R)
for tag in F:
    N = [r for r in R if r["list"] == tag and r["earlier"] == "NO_DETECTION"]; only = [r for r in N if not r["also_removed_for"]]; n = lambda S, k: sum(r["now"] == k for r in S)
    say(f"{tag}: called not detected {len(N)}; removed for this reason alone {len(only)}: now consistent {n(only, 'CONSISTENT')}, inconsistent {n(only, 'INCONSISTENT')}, not detected {n(only, 'NO_DETECTION')}")
    C = [r for r in R if r["list"] == tag and r["earlier"] != "NO_DETECTION"]; say(f"{tag}, controls: the earlier verdict comes back for {sum(r['now'] == r['earlier'] for r in C)} of {len(C)}" + "".join(f"; {r['dr4_source_id']} {r['earlier']} now {r['now']}" for r in C if r["now"] != r["earlier"]))
say("Information only: no star enters or leaves a list; adopts nothing")
with open(os.path.join(HERE, "win2_ps1_recheck.out"), "w", encoding="utf-8") as fh: fh.write("\n".join(out) + "\n")
