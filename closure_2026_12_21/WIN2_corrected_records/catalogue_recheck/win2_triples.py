#!/usr/bin/env python3
"""WIN2: are the published companions (262 and 98) in the resolved-triples catalogue of Shariat, El-Badry & Naoz 2025 (PASP 137, 094201)?

Own code, written without looking at lane WBC18's matcher. Two paths, every id as text:
  id path        every DR4, DR3 and DR2 id of the companion's chain against every *_source_id column of the row;
  position path  the DR4 position moved to 2016.0, 1.0" and G within 0.5 mag; no ids.
  python3 -I win2_triples.py FOLDER            FOLDER holds the four files of the catalogue's public repository (Data/)
  python3 -I win2_triples.py FOLDER --shift60  control: positions moved by 60" and ids altered in the last digit; must find nothing
Writes win2_triples_hits.csv (normal run only) and win2_triples.out. Information only; adopts nothing.
"""
import csv, hashlib, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "..", "closure_2026_12_18"); D = sys.argv[1]; SH = "--shift60" in sys.argv
LISTS = (("262 list", os.path.join(W, "WBC14_wbc13_verification", "WBC14_new_v1_1.csv")), ("98 list", os.path.join(W, "WBC16_wbc15_verification", "WBC16_new.csv")))
csv.field_size_limit(10 ** 9)
rd = lambda p: csv.DictReader(open(p, newline="", encoding="utf-8", errors="replace"))
bad = lambda i: i[:-1] + str((int(i[-1]) + 5) % 10) if SH else i
chain = {}
for r in rd(os.path.join(HERE, "win2_id_chain.csv")): chain.setdefault(r["dr4_source_id"], {r["dr4_source_id"]}).update(i for i in (r["dr3_source_id"], r["dr2_source_id"]) if i)
C = []; byid = {}; cell = {}
for tag, p in LISTS:
    for r in rd(p):
        ra, dec = float(r["ra"]), float(r["dec"]); c = math.cos(math.radians(dec)); dt = 2016.0 - 2017.5
        x = dict(tag=tag, id=r["third_sid"], name=r.get("name", ""), ra=ra + float(r["pmra"]) * dt / 3.6e6 / c, dec=dec + float(r["pmdec"]) * dt / 3.6e6 + (1 / 60 if SH else 0), G=float(r["G"]), hosts=(r["sid_A"], r["sid_B"]))
        C.append(x)
        for i in chain[x["id"]]: byid.setdefault(bad(i), []).append(x)
        cell.setdefault(int(math.floor(x["dec"] * 60)), []).append(x)
near = lambda ra, dec: [x for k in (-1, 0, 1) for x in cell.get(int(math.floor(dec * 60)) + k, []) if abs(dec - x["dec"]) < 3e-4 and math.hypot(((ra - x["ra"] + 180) % 360 - 180) * math.cos(math.radians(dec)), dec - x["dec"]) * 3600 <= 1.0]
FILES = (("triples_catalog.csv", "triples", ("inner_star1", "inner_star2", "tertiary_star"), "R_chance_score"), ("triples_all_r_chance_score.csv", "candidate triples", ("inner_star1", "inner_star2", "tertiary_star"), "R_chance_score"),
         ("resolved_quads_500pc.csv", "quadruples", ("star_1", "star_2", "star_3", "star_4"), ""))
out, L = [], [f"{len(C)} companions; control mode: {SH}"]
for f, what, stars, score in FILES:
    p = os.path.join(D, f); n = 0
    for k, r in enumerate(rd(p)):
        n += 1; ids = [r[s + "_source_id"].strip() for s in stars]
        if any(i and (not i.isdigit()) for i in ids): sys.exit(f"{f} row {k}: an id is not a plain integer: {ids}")
        for j, s in enumerate(stars):
            a = byid.get(ids[j], []); b = near(float(r[s + "_ra"]), float(r[s + "_dec"]))
            for x in {id(y): y for y in a + b}.values():
                dG = abs(float(r[s + "_phot_g_mean_mag"]) - x["G"]); pos = any(y is x for y in b); others = [i for m, i in enumerate(ids) if m != j]
                h = [any(i in chain.get(q, ()) for i in others) for q in x["hosts"]]
                out.append(dict(list=x["tag"], name=x["name"], dr4_source_id=x["id"], file=f, row=k, place=s, matched_id=ids[j], by_id="yes" if any(y is x for y in a) else "no", by_position="yes" if pos else "no", dG=f"{dG:.3f}",
                                counts="yes" if pos and dG <= 0.5 else "no", both_hosts="yes" if all(h) else "no", one_host="yes" if any(h) else "no", other_ids=" ".join(others), score=r.get(score, "") if score else ""))
    L.append(f"{f}: {n} rows, sha256 {hashlib.sha256(open(p, 'rb').read()).hexdigest()[:16]}")
for tag, _ in LISTS:
    for f, what, *_ in FILES:
        g = [o for o in out if o["list"] == tag and o["file"] == f]; u = lambda k: len({o["dr4_source_id"] for o in g if k(o)})
        L.append(f"{tag}, {what}: {u(lambda o: o['counts'] == 'yes')} companions (by id {u(lambda o: o['by_id'] == 'yes')}, by position {u(lambda o: o['by_position'] == 'yes')}); the same three stars, both hosts and the companion: {u(lambda o: o['counts'] == 'yes' and o['both_hosts'] == 'yes')}")
    L.append(f"{tag}, any of the three files: {len({o['dr4_source_id'] for o in out if o['list'] == tag and o['counts'] == 'yes'})}")
if not SH and out:
    with open(os.path.join(HERE, "win2_triples_hits.csv"), "w", newline="") as f: w = csv.DictWriter(f, list(out[0])); w.writeheader(); w.writerows(out)
print("\n".join(L)); open(os.path.join(HERE, "win2_triples" + ("_SHIFT60" if SH else "") + ".out"), "w").write("\n".join(L) + "\n")
