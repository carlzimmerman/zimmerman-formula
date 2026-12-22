#!/usr/bin/env python3
"""WIN2: one status per published companion, from win2_catalogue_hits.csv, win2_triples_hits.csv and win2_more_hits.csv. No network.

  known      a catalogue that vetted the system lists C with a partner: Tian+2020, El-Badry & Rix 2018, El-Badry+2021 and Nagarajan & El-Badry 2024 (R < 0.1),
             SUPERWIDE pairs with a second-pass probability, Andrews+2017 (P > 0.9), Moschella+2022, Kervella+2022 (its bound flag = 1), NESSI, the Gaia
             nearby-star multiples, Heintz+2022, the Multiple Star Catalog, Gonzalez-Payo+2023, Tokovinin 2022, SLoWPoKES, GAMBLES, Deacon+2014, and
             Shariat+2025 (triples with score < 0.1, quadruples)
  candidate  only listed as an unvetted or low-confidence candidate: SUPERWIDE's unvetted pairs (first-pass probability above 10 %), Shariat+2025 candidate triples
             with score 0.1 or more, El-Badry+2021 pairs with R of 0.1 or more, the DR2 pair and trinary candidates of Zavada & Piska 2020 and 2021 and
             Sapozhnikov+2020 (their own estimate for 2021: 73 % of the pairs are true), SLoWPoKES-II (photometric distances only), and Kervella+2022
             neighbours with a score above 0 but no bound flag (the flag needs a score above 0.6; their Sect. 3.4.3 calls lower ones potential candidates)
  new        neither. Not counted as a listing, but written to the `other` column: a row without a partner, a Kervella+2022 neighbour with score 0.000,
             and membership of a loose co-moving group (Oh+2017, Jimenez-Esteban+2019) with stars parsecs away.
  python3 -B win2_status.py            writes win2_status.csv (one row per star), win2_listings.csv (one row per star and publication) and win2_status.out
  python3 -B win2_status.py --compare  also compares with lane WBC18's independent side check (its own code; 28 of the 29 lists)
"""
import csv, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "..", "closure_2026_12_18"); X = os.path.join(HERE, "..", "..", "WBC18_remaining_companions")
LISTS = (("262 list", os.path.join(W, "WBC14_wbc13_verification", "WBC14_new_v1_1.csv")), ("98 list", os.path.join(W, "WBC16_wbc15_verification", "WBC16_new.csv")))
rd = lambda p: list(csv.DictReader(open(p, newline="", encoding="utf-8")))


def val(k, s):
    m = re.search(k + r"=([-\d.e+]+)", s); return float(m.group(1)) if m else None


def grade(o):   # -> (known | candidate | other, publications, detail)
    c, e, t = o["catalogue"], o["extra"], o["table"]; pub = c.split(",")[0].replace(" (unvetted pairs)", "") if c.startswith(("SUPERWIDE", "NESSI", "Gaia nearby", "GAMBLES", "SLoWPoKES", "Multiple Star")) else c
    if o["partner"].startswith("none"): return "other", [pub], "listed without a partner"
    if t in ("merged pairs", "pairs 2020"): return "candidate", c.split(" + "), "pair candidate"
    if t in ("trinaries", "quaternaries"): return "candidate", [pub], "trinary candidate" if t == "trinaries" else "quaternary candidate"
    if c.startswith("Kervella"):
        s = val("TotSc", e); return ("known", [pub], f"bound candidate, score {s:.2f}") if val("Bnd", e) == 1 else ("candidate", [pub], f"neighbour with a low score ({s:.2f})") if s > 0 else ("other", [pub], "neighbour with score 0.00")
    if c.startswith(("Oh ", "Jimenez")): return "other", [pub], f"member of a co-moving group, nearest listed member {float(o['partner_to_host_arcsec'] or 'nan') / 3600:.1f} deg from our host"
    if "unvetted" in c: return "candidate", [pub], f"unvetted pair, first-pass probability {val('first-pass probability', e):.0f} %"
    if c.startswith("SUPERWIDE"): return "known", [pub], f"probability {val('second-pass', e):.1f} %"
    if c.startswith("SLoWPoKES-II"): return "candidate", [pub], "pair candidate"
    if c.startswith("Medan"):   # every neighbour within 2.5" is in the table; the authors call a pair a likely binary if its contamination factor is below 0.00193
        s = val(r"\bC", e); return ("candidate", [pub], f"likely binary, contamination factor {s:.4f}") if s < 0.00193 else ("other", [pub], f"close neighbour, contamination factor {s:.2g} above the authors' limit")
    if c.startswith(("El-Badry et", "Nagarajan")): return "known" if val("R", e) < 0.1 else "candidate", [pub], f"chance-alignment ratio {val('R', e):.1g}"
    if c.startswith("Andrews"): return "known" if val(r"P\(powerlaw\)", e) > 0.9 else "candidate", [pub], f"P = {val(r'P.powerlaw.', e):.2f}"
    return "known", [pub], ""


H = [o for f in ("win2_catalogue_hits.csv", "win2_more_hits.csv") for o in rd(os.path.join(HERE, f)) if o["same_star"] == "yes"]; Q = [o for o in rd(os.path.join(HERE, "win2_triples_hits.csv")) if o["counts"] == "yes"]
near = {}; rows, listings = [], []
for r in rd(os.path.join(HERE, "win2_id_chain.csv")):
    if r["dr3_source_id"] and float(r["d43_mas"]) < float(near.get(r["dr4_source_id"], ("", "1e9"))[1]): near[r["dr4_source_id"]] = (r["dr3_source_id"], r["d43_mas"])
for tag, p in LISTS:
    for r in rd(p):
        sid = r["third_sid"]; L = []
        for o in H:
            if o["dr4_source_id"] == sid:
                g, pubs, d = grade(o); L += [(g, q, d, o["partner"]) for q in pubs]
        mine = [o for o in Q if o["dr4_source_id"] == sid]
        for o in mine:
            w = "our host" if o["one_host"] == "yes" else "another star"
            if o["file"].startswith("resolved_quads"): L.append(("known", "Shariat et al. 2025", "resolved quadruple", w))
            elif o["file"] == "triples_catalog.csv": L.append(("known", "Shariat et al. 2025", f"resolved triple, score {float(o['score']):.3f}", w))
            elif not any(q["file"] == "triples_catalog.csv" for q in mine): L.append(("candidate", "Shariat et al. 2025", f"candidate triple, score {float(o['score']):.2f}", w))
        L = list(dict.fromkeys(L)); order = {"known": 0, "candidate": 1, "other": 2}; L.sort(key=lambda x: (order[x[0]], x[1])); g = [x[0] for x in L]
        st = "known" if "known" in g else "candidate" if "candidate" in g else "new"; txt = lambda x: x[1] + (": " + x[2] if x[2] else "")
        s3 = {near.get(i, ("none " + i,))[0] for i in {sid, r["sid_A"], r["sid_B"]}}; want = len({sid, r["sid_A"], r["sid_B"]})
        listings += [dict(list=tag, name=r.get("name", ""), dr4_source_id=sid, publication=q, grade=a, detail=d, listed_with=w) for a, q, d, w in L]
        rows.append(dict(list=tag, name=r.get("name", ""), dr4_source_id=sid, status=st, listed_with="; ".join(sorted({x[3] for x in L if x[0] != "other"})), listed_in="; ".join(dict.fromkeys(txt(x) for x in L if x[0] != "other")),
                         other="; ".join(dict.fromkeys(txt(x) for x in L if x[0] == "other")), separate_in_dr3="yes" if len(s3) == want and not any(i.startswith("none") for i in s3) else "no", tier=r["tier"]))
for f, d in (("win2_status.csv", rows), ("win2_listings.csv", listings)):
    with open(os.path.join(HERE, f), "w", newline="", encoding="utf-8") as h: w = csv.DictWriter(h, list(d[0])); w.writeheader(); w.writerows(d)
P = []
for tag, _ in LISTS:
    g = [r for r in rows if r["list"] == tag]; n = lambda k: sum(1 for r in g if k(r))
    P.append(f"{tag}: {len(g)} published = {n(lambda r: r['status'] == 'known')} known + {n(lambda r: r['status'] == 'candidate')} candidate before + {n(lambda r: r['status'] == 'new')} new "
             f"(new: {n(lambda r: r['status'] == 'new' and r['tier'] != 'framework_only')} Newtonian-bound, {n(lambda r: r['status'] == 'new' and r['tier'] == 'framework_only')} a0 line only; {n(lambda r: r['status'] == 'new' and r['separate_in_dr3'] == 'no')} whose stars are not all separate sources in Gaia DR3)")
    P.append(f"{tag}: known or candidate with a partner other than our host only: {[r['dr4_source_id'] for r in g if r['listed_with'] == 'another star']}")
    c = {}
    for x in listings:
        if x["list"] == tag and x["grade"] != "other": c.setdefault(x["publication"], {}).setdefault(x["dr4_source_id"], set()).add(x["grade"])
    P.append(f"{tag}: by publication, stars (vetted + candidate only): " + ", ".join(f"{k} {len(v)} ({sum('known' in s for s in v.values())} + {sum('known' not in s for s in v.values())})" for k, v in sorted(c.items(), key=lambda q: -len(q[1]))))
P.append("named stars: " + "; ".join(f"{r['name']} {r['status']}" for r in rows if r["name"] and not r["name"].startswith("Zimmerman")))
if "--compare" in sys.argv:
    o = [x for x in rd(os.path.join(X, "WBC18_published_side_check.csv")) if x["counts"] == "yes"] + [x for x in rd(os.path.join(X, "WBC18_published_side_check_addendum_A.csv")) if x["counts"] == "yes" or x["table"].startswith("zavada")] + [x for x in rd(os.path.join(X, "WBC18_published_side_check_addendum_C.csv")) if x["counts"] == "yes"] + [x for x in rd(os.path.join(X, "WBC18_published_side_check_addendum_F.csv")) if x["counts"] == "yes" or x["table"].startswith("zavada")]
    keep = lambda x: (not x["table"].startswith("kervella") or "bound 1" in x["note"] or float((re.search(r"score ([\d.]+)", x["note"]) or [0, "0"])[1]) > 0) and (x["table"] != "medan" or float(re.search(r"factor ([\d.eE+-]+)", x["note"])[1]) < 0.00193)
    for tag, k in (("262 list", "list262"), ("98 list", "list98")):
        a = {r["dr4_source_id"] for r in rows if r["list"] == tag and r["status"] != "new"}; b = {x["third_sid"] for x in o if k in x["sets"] and keep(x)}
        P.append(f"{tag}: listed before by this lane {len(a)}, by WBC18's separate code with the same rule {len(b)}; only here {sorted(a - b)}; only there {sorted(b - a)}")
print("\n".join(P)); open(os.path.join(HERE, "win2_status.out"), "w").write("\n".join(P) + "\n")
