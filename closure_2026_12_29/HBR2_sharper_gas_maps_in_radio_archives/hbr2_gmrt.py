"""HBR2: what the GMRT archive holds at the places of the 143 galaxies. Its public search only (lists of scans); nothing is fetched.
A scan counts if it lies within 15 arcmin of the galaxy (the dish sees about 24 arcmin across at 21 cm) and its frequency is within 8 MHz of the galaxy's gas line.
Run: python3 -B hbr2_gmrt.py"""
import json, subprocess, time, re, importlib.util as iu, os
H = os.path.dirname(os.path.abspath(__file__)); s = iu.spec_from_file_location("h", H + "/hbr2_ask.py"); m = iu.module_from_spec(s); s.loader.exec_module(m); G = m.G
B = {"isOwnerData": False, "isOtherData": False, "scientificCategories": [], "observationTypes": [], "timeAllotType": "less_than", "freqValueType": "less_than", "bandwidthValueType": "less_than", "timeOnSourceType": "less_than", "correlatorType": [], "sortOrder": "asc", "startRecord": 0, "pageSize": 400, "userId": None}
def goa(**k):
    o = subprocess.run(["curl", "-s", "-m", "90", "-A", "python-urllib", "-G", "--data-urlencode", "searchFormData=" + json.dumps({**B, **k}, separators=(",", ":")), "https://naps.ncra.tifr.res.in/goa/api/search/scans"], capture_output=True, text=True).stdout
    try: return json.loads(o)["records"]
    except Exception: return None
def deg(r, d):
    a = [float(x) for x in re.findall(r"-?[\d.]+", r)]; b = [float(x) for x in re.findall(r"[\d.]+", d)]; return 15 * (a[0] + a[1] / 60 + a[2] / 3600), (-1 if d.strip().startswith("-") else 1) * (b[0] + b[1] / 60 + b[2] / 3600)
hit = {}; bad = []; other = {}
for k, g in G.items():
    R = goa(raDeg=round(g["ra"], 4), decDeg=round(g["dec"], 4), searchRadius=15); time.sleep(.4)
    if R is None: bad.append(k); continue
    f = 1420.406 / (1 + g["cz"] / 299792.458)
    for x in R:
        if abs(x["freq1"] - f) < 8: hit.setdefault(k, []).append(x)
        elif 1000 < x["freq1"] < 1450: other.setdefault(k, set()).add((x["proposalNo"], x["source"], x["freq1"]))
print("galaxies asked", len(G), "| no answer", len(bad), bad[:5]); print("galaxies with scans on their gas line:", len(hit)); print("\nname, across (arcsec), then each: proposal, investigator, what was pointed at, how far off (arcmin), minutes on it, MHz, channel (kHz)")
for k, X in sorted(hit.items(), key=lambda z: -G[z[0]]["size"]):
    S = {}
    for x in X: a, d = deg(x["ra"], x["dec"]); q = (x["proposalNo"], x["piFullName"], x["source"], round(60 * m.sep(G[k]["ra"], G[k]["dec"], a, d), 1), x["freq1"], x["channelWidth"]); S[q] = S.get(q, 0) + x["timeOnSource"]
    print("%-13s %4.0f" % (k, G[k]["size"]), "; ".join("%s %s, %s, %.1f, %d min, %.1f, %.1f" % (q[0], q[1], q[2], q[3], t, q[4], q[5]) for q, t in sorted(S.items())))
print("\nnear the 21 cm band but off the galaxy's line (not counted):", {k: sorted(v)[:3] for k, v in other.items()})
