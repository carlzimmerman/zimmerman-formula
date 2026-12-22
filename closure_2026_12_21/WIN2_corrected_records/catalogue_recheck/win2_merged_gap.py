#!/usr/bin/env python3
"""WIN2: can a companion still called new be among the pairs we could not read?

Two lists were read only through the public merged list of Zavada & Piska (the "merged pairs" of win2_more.py): their own pairs of 2021 (900,842 in the paper,
arXiv:2104.04231) and the pairs of Sapozhnikov et al. 2020 (10,358 in the paper, arXiv:2012.06115). The merged list is shorter than its sources.

Part 1, which pairs does it leave out? The full list of 2020 is at hand (80,560 pairs), so its missing pairs can be examined one by one: does another source
list give one of the two stars a different partner? The other lists at hand in full: SUPERWIDE (vetted pairs, with their probabilities), Jimenez-Esteban et al.
2019, and the triples and quadruples of 2021. Pairs without such a reason should then lie where the two unread lists reach, and only there.
Part 2, how far do the two unread lists reach? Read off from the pairs they share with the full list of 2020, which has positions and parallaxes.
Part 3, which of our new companions lie within that reach, and does any of them, or its host, have a different partner in one of the full lists?

  python3 -I win2_merged_gap.py FOLDER            the folder of win2_more.py, with superwide4, superwide5 and jimenez19 (the tables from VizieR)
  python3 -I win2_merged_gap.py FOLDER --control  the same questions for our companions that ARE in the full list of 2020: does the test see the missing ones?
Writes win2_merged_gap.out or win2_merged_gap_CONTROL.out. Information only; changes no status and adopts nothing.
"""
import collections, csv, io, math, os, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); D = sys.argv[1]; CONTROL = "--control" in sys.argv; L = []; say = lambda s: (print(s), L.append(s))
sys.path.insert(0, HERE); from win2_catalogues import LISTS, own_ids, post, rd
PAPER = {"1": 900842, "4": 80560, "6": 10358}; NAME = {"1": "Zavada & Piska 2021", "3": "SUPERWIDE", "4": "Zavada & Piska 2020", "5": "Jimenez-Esteban et al. 2019", "6": "Sapozhnikov et al. 2020"}


def tsv(p):   # a VizieR table: names, units, dashes, rows
    R = [x.rstrip("\n").split("\t") for x in open(p, encoding="utf-8", errors="replace") if x.strip() and not x.startswith("#")]; h = [x.strip() for x in R[0]]; return [dict(zip(h, (x.strip() for x in r))) for r in R[3:]]


def partners(pairs):
    d = collections.defaultdict(set)
    for p in pairs: a, b = tuple(p); d[a].add(b); d[b].add(a)
    return d


# ---- the lists
star, g = {}, collections.defaultdict(list)
for r in csv.DictReader(io.TextIOWrapper(zipfile.ZipFile(os.path.join(D, "zavada_2020", "Catalogue3D-Zavada-ver03-binaries.zip")).open("Catalogue3D-Zavada-ver03-binaries.csv"), encoding="utf-8", newline="")):
    i = r["source_id"].strip(); g[r["#GroupID"]].append(i); star[i] = (float(r["ra"]), float(r["dec"]), float(r["b"]), float(r["parallax"]))
Z20 = {frozenset(v) for v in g.values()}; assert len(Z20) == PAPER["4"] and all(len(p) == 2 for p in Z20)
mask = {}
for r in csv.reader(open(os.path.join(D, "zavada_merged", "merged.csv"))):
    if not r[0].startswith("#"): p = frozenset((r[2].strip(), r[3].strip())); assert len(p) == 2 and p not in mask; mask[p] = r[1]
has = {d: {p for p, m in mask.items() if d in m} for d in NAME}; c = collections.Counter(i for p in mask for i in p)
a, b = ({r["recno"]: r["Gaia"] for r in tsv(os.path.join(D, x, "table.tsv"))} for x in ("superwide4", "superwide5")); SWR = {frozenset((a[i], b[i])): i for i in a if a[i] and b.get(i) and a[i] != b[i]}
j = collections.defaultdict(set)
for r in tsv(os.path.join(D, "jimenez19", "table.tsv")): j[r["GroupID"]].add(r["GaiaDR2"])
JE = {frozenset(q) for v in j.values() for x in v for y in v if x < y for q in [(x, y)]}
t = zipfile.ZipFile(os.path.join(D, "zavada_multi", "tq.zip")); m21 = collections.defaultdict(list); wide = 0
for kind in ("trinaries", "quaternaries"):
    for r in csv.DictReader(io.StringIO(t.read(f"Catalogue2D-Zavada-ver01-{kind}.csv").decode())): m21[kind, r["#GroupID"]].append((r["source_id"].strip(), float(r["ra"]), float(r["dec"])))
MULT = {frozenset((x[0], y[0])) for v in m21.values() for x in v for y in v if x[0] < y[0]}
FULL = {"SUPERWIDE": partners(SWR), "Jimenez-Esteban et al. 2019": partners(JE), "Zavada & Piska 2020": partners(Z20), "triples and quadruples of 2021": partners(MULT)}
sep = lambda p: (lambda q, w: math.hypot(((q[0] - w[0] + 180) % 360 - 180) * math.cos(math.radians((q[1] + w[1]) / 2)), q[1] - w[1]) * 3600)(*(star[i] for i in p))

# ---- part 1
say(f"merged list: {len(mask)} pairs, {sum(v > 1 for v in c.values())} of its {len(c)} stars in more than one pair; read of the paper's number: " + ", ".join(f"{NAME[d]} {len(has[d])} of {n}, {n - len(has[d])} missing" for d, n in PAPER.items()))
assert has["4"] <= Z20 and has["3"] <= set(SWR) and has["5"] <= JE
gone, kept = Z20 - has["4"], has["4"]; other = lambda p, skip=(): {n for n, d in FULL.items() if n not in skip for i in p if d.get(i, set()) - p}
why = {p: other(p, ("Zavada & Piska 2020",)) for p in gone}; known, open_ = [p for p in gone if why[p]], [p for p in gone if not why[p]]
in21, in100 = lambda p: any(abs(star[i][2]) > 25 for i in p), lambda p: any(star[i][3] > 10 for i in p); neither = lambda S: sum(not in21(p) and not in100(p) for p in S)
say(f"pairs of 2020 missing in the merged list: {len(gone)}; a different partner in a list at hand: {len(known)} (" + ", ".join(f"{n} {sum(n in why[p] for p in gone)}" for n in FULL if n != "Zavada & Piska 2020") + f"); no such reason: {len(open_)}")
say(f"  of these {len(open_)}: at |b| > 25 deg {sum(map(in21, open_))}, within 100 pc {sum(map(in100, open_))}, in neither field {neither(open_)}; for comparison, kept pairs in neither field: {neither(kept)} of {len(kept)}, with a reason: {neither(known)} of {len(known)}")
# SUPERWIDE's pairs that compete with a pair of 2020: their own probability (table 6, the second run)
rival = lambda S: {SWR[frozenset((i, k))] for p in S for i in p for k in FULL["SUPERWIDE"].get(i, set()) - p}; rk, rg = rival(kept), rival(gone); ids = sorted(rk | rg, key=int); P2 = {}
for i in range(0, len(ids), 400):
    for r in post("J/ApJS/247/66/table6", ["recno", "Second"], ["recno=" + ",".join(ids[i:i + 400])]): P2[r["recno"]] = float(r["Second"])
assert set(P2) == set(ids); q = lambda S: (sum(P2[i] >= 95 for i in S), len(S)); inm = lambda S: sum(p in mask for p, i in SWR.items() if i in S)
say(f"SUPERWIDE pairs that share one star with a KEPT pair of 2020: {len(rk)}, of which {q(rk)[0]} with a probability of at least 95 % and {inm(rk)} in the merged list; with a MISSING pair: {len(rg)}, of which {q(rg)[0]} at least 95 % and {inm(rg)} in the merged list")

# ---- part 2
s1 = [p for p in has["1"] & Z20]; s6 = [p for p in has["6"] & Z20]
say(f"reach of Zavada & Piska 2021, from {len(s1)} pairs shared with 2020: separation up to {max(map(sep, s1)):.2f} arcsec, |b| at least {min(max(abs(star[i][2]) for i in p) for p in s1):.2f} deg; in its triples and quadruples every star is within {max(min(math.hypot((x[1] - y[1]) * math.cos(math.radians(x[2])), x[2] - y[2]) * 3600 for y in v if y is not x) for v in m21.values() for x in v):.2f} arcsec of another member")
say(f"reach of Sapozhnikov et al. 2020, from {len(s6)} pairs shared with 2020: parallax at least {min(star[i][3] for p in s6 for i in p):.3f} mas")

# ---- part 3
own = own_ids(rd(os.path.join(HERE, "win2_id_chain.csv"))); S = {r["dr4_source_id"]: r["status"] for r in rd(os.path.join(HERE, "win2_status.csv"))}; O = [dict(r, list=tag, sid_B=r["sid_B"] or r["sid_A"]) for tag, p in LISTS for r in rd(p)]
ids = lambda s: own.get(s, {s}); inz = lambda r: any(i in FULL["Zavada & Piska 2020"] for i in ids(r["third_sid"]))


def gal_b(ra, dec): x, y, p, q = map(math.radians, (ra, dec, 192.85948, 27.12825)); return math.degrees(math.asin(math.sin(y) * math.sin(q) + math.cos(y) * math.cos(q) * math.cos(x - p)))


def rivals(r):   # partners, in the full lists, of the companion or of a host, that are not the pair companion-host itself
    out = []; us = {k: ids(r[k]) for k in ("third_sid", "sid_A", "sid_B")}
    for k in ("third_sid", "sid_A") + (("sid_B",) if r["sid_B"] != r["sid_A"] else ()):
        mine = us["sid_A"] | us["sid_B"] if k == "third_sid" else us["third_sid"]
        for n, d in FULL.items():
            if any(d.get(i, set()) - mine - us[k] for i in us[k]): out.append(("companion" if k == "third_sid" else "host") + " in " + n)
    return sorted(set(out))


reach21 = lambda r: abs(gal_b(float(r["ra"]), float(r["dec"]))) > 24.9 and float(r["th_min"]) < 15.5; reach6 = lambda r: float(r["plx"]) > 9.5   # both a little wider than the lists' own limits
if CONTROL:
    U = [r for r in O if inz(r)]; pair = lambda r: next(p for i in ids(r["third_sid"]) for k in FULL["Zavada & Piska 2020"].get(i, ()) for p in [frozenset((i, k))]); miss = [r for r in U if pair(r) not in mask]
    say(f"CONTROL: our companions in the full list of 2020: {len(U)}; their pair is missing in the merged list for {len(miss)}: a different partner in a list at hand {sum(bool(why[pair(r)]) for r in miss)}; none, but in the field of an unread list {sum(not why[pair(r)] and (in21(pair(r)) or in100(pair(r))) for r in miss)}; none at all {sum(not why[pair(r)] and not in21(pair(r)) and not in100(pair(r)) for r in miss)}")
    say(f"CONTROL: the pair is in the merged list for {len(U) - len(miss)}; of these with a different partner in a list at hand: {sum(bool(other(pair(r), ('Zavada & Piska 2020',))) for r in U if r not in miss)}")
else:
    for tag, _ in LISTS:
        N = [r for r in O if r["list"] == tag and S[r["third_sid"]] == "new"]; assert not any(map(inz, N)); x, y = [r for r in N if reach21(r)], [r for r in N if reach6(r)]
        say(f"{tag}: {len(N)} new; within the reach of Zavada & Piska 2021: {len(x)}, of which with a different partner in a full list {sum(bool(rivals(r)) for r in x)}; within the reach of Sapozhnikov et al. 2020: {len(y)}, of which with a different partner {sum(bool(rivals(r)) for r in y)}; within the reach of both: {sum(r in y for r in x)}" + "".join(f" ({r.get('name', '')} {r['third_sid']}, parallax {float(r['plx']):.3f} +- {float(r['e_plx']):.3f} mas)" if "e_plx" in r else f" ({r.get('name', '')} {r['third_sid']}, parallax {float(r['plx']):.3f} mas)" for r in x if r in y))
        for r in x + [r for r in y if r not in x]:
            if rivals(r): say(f"  {r.get('name', '')} {r['third_sid']}: " + "; ".join(rivals(r)))
say("Information only: no star changes its status; adopts nothing")
open(os.path.join(HERE, "win2_merged_gap" + ("_CONTROL" if CONTROL else "") + ".out"), "w", encoding="utf-8").write("\n".join(L) + "\n")
