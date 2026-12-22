"""A Gaia source number holds its own HEALPix level-12 cell (number // 2**35). Compare that cell with the sky position each page states."""
import json, math, re, sys, collections, yaml
W = sys.argv[1]; L = getattr(yaml, "CSafeLoader", yaml.SafeLoader); rows = json.load(open(W + "/data/rows.json")); one = lambda x: re.sub(r"\s+", " ", str(x or "")).strip()
def nest2ang(ip, order=12):
    ns = 1 << order; f = ip >> (2 * order); p = ip & ((1 << 2 * order) - 1); x = y = 0
    for b in range(order): x |= ((p >> (2 * b)) & 1) << b; y |= ((p >> (2 * b + 1)) & 1) << b
    jrll = [2, 2, 2, 2, 3, 3, 3, 3, 4, 4, 4, 4]; jpll = [1, 3, 5, 7, 0, 2, 4, 6, 1, 3, 5, 7]; jr = jrll[f] * ns - x - y - 1
    if jr < ns: nr = jr; z = 1 - nr * nr / (3 * ns * ns); ks = 0
    elif jr > 3 * ns: nr = 4 * ns - jr; z = -1 + nr * nr / (3 * ns * ns); ks = 0
    else: nr = ns; z = (2 * ns - jr) * 2 / (3 * ns); ks = (jr - ns) & 1
    jp = (jpll[f] * nr + x - y + 1 + ks) // 2; jp = jp - 4 * nr if jp > 4 * nr else jp + 4 * nr if jp < 1 else jp
    return math.degrees((jp - (ks + 1) * 0.5) * (math.pi / 2 / nr)), math.degrees(math.asin(z))
def sep(a, b, c, d):
    a, b, c, d = map(math.radians, (a, b, c, d)); return math.degrees(2 * math.asin(min(1, math.sqrt(math.sin((b - d) / 2) ** 2 + math.cos(b) * math.cos(d) * math.sin((a - c) / 2) ** 2)))) * 60
# known answers: our own stars, positions from Gaia
for s, ra, de in ((4550945633151517952, None, None),): print("cell of", s, [round(v, 3) for v in nest2ang(s >> 35)])
ID = re.compile(r"Gaia\s*(?:DR|EDR)[234]\s*(?:source_id\s*)?[:=#]?\s*(\d{15,19})\b", re.I); n = ok = 0; bad = []; many = 0; seen = 0; allid = {}
for r in rows:
    if r["where"] != "page": continue
    t = open(f"{W}/all/{r['rel']}", encoding="utf-8", errors="replace").read(); m = re.match(r"\A\ufeff?---\s*\n(.*?)\n---", t, re.S)
    try: fm = yaml.load(m.group(1), Loader=L)
    except Exception: continue
    c = fm.get("coords") or {}; ra, de = c.get("ra_deg"), c.get("dec_deg"); ids = {int(x) for x in ID.findall(m.group(1)) if 4e15 < int(x) < 6.92e18}
    if not ids or not isinstance(ra, (int, float)) or not isinstance(de, (int, float)): continue
    allid[r["slug"]] = sorted(ids); n += 1; d = min(sep(ra, de, *nest2ang(i >> 35)) for i in ids)
    if d < 2.0: ok += 1
    else: bad.append((round(d, 1), r["slug"], len(ids), one(r["name"])[:60]))
print("pages with a Gaia number and a position:", n, "| number and position agree within 2 arcmin:", ok, "| not:", len(bad)); [print("  ", b) for b in sorted(bad)[:60]]
json.dump(allid, open(W + "/data/gaia_ids.json", "w")); print("Gaia numbers in all:", len({i for v in allid.values() for i in v}))
