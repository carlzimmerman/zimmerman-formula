"""WBM22 step 8: what SIMBAD's finished answers (main type, name, place; all batches in on 2026-12-28) add to the classes of step 7. The longer lists of types and names are still open. Reads saved answers only; sends nothing. Prints counts, no star.
Rule, set before the types were laid beside the stars: an answer counts if its place, moved to 2017.5, is within 3 arcsec of ours. Main type SB*, EB*, El*, RS*, CV* or another close double = KNOWN; the same with a question mark = SUSPECTED; ** = KNOWN unless the double is our own wide pair (a star of ours whose wide partner is the only companion listed), then WIDE PARTNER ONLY.
argv: show = one line a star of these types (for reading by hand, not for this folder)"""
from wbm22_simbad import *
from wbm22_place import stars, partner
import collections, re
C = stars(); ids = [str(i) for i in C["id"]]; ix = {s: k for k, s in enumerate(ids)}; K = numbers(); back = {}
for i, v in K.items():
    for x in v: back.setdefault(str(x), set()).add(str(i))
P = json.load(open(OUT / "simbad_parts.json")); B = [x for k, L in P.items() if k.startswith("basic ") for x in L]; nb = sum(k.startswith("basic ") for k in P); new = json.load(open(OUT / "classes.json")); hit, far = collections.defaultdict(list), 0
for x in B:
    for s in back.get(x["id"].split()[-1], ()):
        k = ix[s]; ra, de = float(x["ra"]), float(x["dec"]); pa, pd = [float(x.get(c) or 0) for c in ("pmra", "pmdec")]; dt = 17.5; sep = 3600 * np.hypot((ra + pa * dt / 3.6e6 / np.cos(np.radians(de)) - C["ra"][k]) * np.cos(np.radians(de)), de + pd * dt / 3.6e6 - C["dec"][k])
        if sep < 3: hit[s].append((x["otype"], x["main_id"], round(sep, 2)))
        else: far += 1
CL = {"SB*", "EB*", "El*", "RS*", "CV*", "Sy*", "XB*", "LXB", "HXB", "No*"}; o = {}
for s, L in hit.items():
    t = {a for a, _, _ in L}; now = new[s]["cls"]
    if t & CL: o[s] = "KNOWN"
    elif t & {c[:-1] + "?" for c in CL} | (t & {"**?"}): o[s] = "SUSPECTED"
    elif "**" in t: o[s] = "WIDE OR KNOWN"
print("batches of the first kind of question answered: %d of %d; answers %d, of them more than 3 arcsec off %d" % (nb, -(-2 * sum(len(v) for v in K.values()) // 15), len(B), far)); print("stars asked for: %d by %d numbers; in SIMBAD: %d" % (len(K), sum(len(v) for v in K.values()), len(hit)))
T = collections.Counter(new[s]["cls"] for s in ids); print("step 7:", dict(T)); up = {s: "NO COMPANION REPORTED" for s in hit if new[s]["cls"] == "NOT FOUND" and s not in o}; T2 = collections.Counter(up.get(s, "KNOWN" if o.get(s) == "KNOWN" else new[s]["cls"]) for s in ids); print("with SIMBAD:", dict(T2)); print("stars of step 7's NOT FOUND that SIMBAD knows, with no word on a companion:", len(up))
print("main types:", dict(collections.Counter(sorted({a for a, _, _ in L})[0] for L in hit.values()).most_common())); print("class of step 7 of the stars SIMBAD calls double:", dict(collections.Counter((o[s], new[s]["cls"]) for s in o)))
if len(sys.argv) > 1: [print("s%03d" % ix[s], o[s], "| step 7:", new[s]["cls"], hit[s], new[s]["why"]["K"][:2], new[s]["why"]["W"][:2]) for s in o]
