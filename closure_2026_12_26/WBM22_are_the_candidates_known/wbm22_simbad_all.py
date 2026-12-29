"""WBM22 step 9: SIMBAD's longer lists. Which of the 338 carry a double-star type anywhere in the list of types, or a double-star name (WDS, ADS, CCDM, IDS, TDSC, SB9, or '** ...'), and are not KNOWN or SUSPECTED yet?
A name or '**' alone does not say which companion is meant, and most of our stars are in a wide pair. Rule, as in step 8 and before the lists were laid beside the stars: a close-double type (SB*, EB*, El*, RS*, CV*) = KNOWN, with a question mark = SUSPECTED; '**' or a double-star name on a star that step 7 has as WIDE PARTNER ONLY = no change; on any other = shown for reading by hand.
Reads saved answers only; sends nothing. Prints counts, no star. argv: show"""
from wbm22_simbad import *
from wbm22_place import stars
import collections
C = stars(); ids = [str(i) for i in C["id"]]; ix = {s: k for k, s in enumerate(ids)}; K = numbers(); back = {}
for i, v in K.items():
    for x in v: back.setdefault(str(x), set()).add(str(i))
P = json.load(open(OUT / "simbad_parts.json")); cls = {s: v["cls"] for s, v in json.load(open(OUT / "classes.json")).items()}; T, N = collections.defaultdict(set), collections.defaultdict(set)
for k, L in P.items():
    for x in L:
        for s in back.get(x["id"].split()[-1], ()):
            if k.startswith("types "): T[s] |= {t.strip() for t in x["alltypes"].split("|") if t.strip()}
            if k.startswith("names "): N[s] |= {" ".join(t.split()) for t in x["ids"].split("|")}
n = collections.Counter(k.split()[0] for k in P); print("batches answered:", dict(n), "| stars with a list of types %d, of names %d" % (len(T), len(N)))
CL = {"SB*", "EB*", "El*", "RS*", "CV*", "Sy*", "XB*"}; DN = ("WDS ", "ADS ", "CCDM ", "IDS ", "TDSC ", "SBC9 ", "SB9 ", "** "); o = {}
for s in ids:
    t, d = T[s], [x for x in N[s] if x.startswith(DN)]
    if t & CL: o[s] = "close double"
    elif t & {c[:-1] + "?" for c in CL}: o[s] = "close double?"
    elif "**" in t or "**?" in t or d: o[s] = "double, companion not said"
print("SIMBAD's word against the class of step 7:"); [print("   %-28s %-24s %3d" % (*k, v)) for k, v in sorted(collections.Counter((o[s], cls[s]) for s in o).items())]
ch = [s for s in o if (o[s] == "close double" and cls[s] != "KNOWN") or (o[s] == "close double?" and cls[s] not in ("KNOWN", "SUSPECTED"))]; hand = [s for s in o if o[s].startswith("double,") and cls[s] in ("NO COMPANION REPORTED", "NOT FOUND")]; print("would change class: %d; to be read by hand: %d" % (len(ch), len(hand)))
if len(sys.argv) > 1: [print("s%03d" % ix[s], cls[s], sorted(T[s]), [x for x in N[s] if x.startswith(DN)]) for s in ch + hand]
