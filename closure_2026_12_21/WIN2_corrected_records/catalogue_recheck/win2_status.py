#!/usr/bin/env python3
"""WIN2: one status per published companion, from win2_catalogue_hits.csv and win2_triples_hits.csv. No network.

  known      a catalogue that checked parallax and proper motion lists C with a partner and rates the pair as likely: Tian+2020, El-Badry & Rix 2018, El-Badry+2021
             (R < 0.1), SUPERWIDE pairs with a second-pass probability, Andrews+2017 (P > 0.9), Moschella+2022, Kervella+2022 (its bound flag = 1), NESSI, the Gaia
             nearby-star multiples, Heintz+2022, the Multiple Star Catalog, Gonzalez-Payo+2023, and Shariat+2025 (triples with score < 0.1, quadruples)
  candidate  only listed as an unvetted or low-confidence candidate: SUPERWIDE's unvetted pairs (first-pass probability above 10 %), Shariat+2025 candidate triples
             with score 0.1 or more, El-Badry+2021 pairs with R of 0.1 or more, and Kervella+2022 neighbours with a score above 0 but no bound flag (the flag
             needs a score above 0.6; their Sect. 3.4.3 calls lower ones potential candidates)
  new        neither. Not counted as a listing, but written to the `other` column: a row without a partner, a Kervella+2022 neighbour with score 0.000,
             and membership of a loose co-moving group (Oh+2017, Jimenez-Esteban+2019) with stars parsecs away.
  python3 -B win2_status.py            writes win2_status.csv and win2_status.out
  python3 -B win2_status.py --compare  also compares with lane WBC18's independent side check (its own code, same day)
"""
import csv, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__)); W = os.path.join(HERE, "..", "..", "..", "closure_2026_12_18")
LISTS = (("262 list", os.path.join(W, "WBC14_wbc13_verification", "WBC14_new_v1_1.csv")), ("98 list", os.path.join(W, "WBC16_wbc15_verification", "WBC16_new.csv")))
rd = lambda p: list(csv.DictReader(open(p, newline="", encoding="utf-8")))
val = lambda k, s: float(re.search(k + r"=([-\d.e+]+)", s).group(1)) if re.search(k + r"=([-\d.e+]+)", s) else None


def grade(o):
    c, e, host = o["catalogue"], o["extra"], o["partner"]
    if host.startswith("none"): return "other", f"{c}: listed without a partner"
    if c.startswith("Kervella"):
        s = val("TotSc", e); return ("known", f"{c}: bound candidate, score {s:.2f}") if val("Bnd", e) == 1 else ("candidate", f"{c}: neighbour with a low score ({s:.2f})") if s > 0 else ("other", f"{c}: neighbour with score 0.00")
    if c.startswith(("Oh ", "Jimenez")): return "other", f"{c}: member of a co-moving group, nearest listed member {float(o['partner_to_host_arcsec'] or 'nan') / 3600:.1f} deg from our host"
    if "unvetted" in c: return "candidate", f"SUPERWIDE 2020: unvetted pair, first-pass probability {val('first-pass probability', e):.0f} %"
    if c.startswith("SUPERWIDE"): return "known", f"SUPERWIDE 2020: probability {val('second-pass', e):.1f} %"
    if c.startswith("El-Badry et"): return ("known" if val("R", e) < 0.1 else "candidate"), f"{c}: chance-alignment ratio {val('R', e):.1g}"
    if c.startswith("Andrews"): return ("known" if val(r"P\(powerlaw\)", e) > 0.9 else "candidate"), f"{c}: P = {val(r'P.powerlaw.', e):.2f}"
    return "known", c


rows = []; H = [o for o in rd(os.path.join(HERE, "win2_catalogue_hits.csv")) if o["same_star"] == "yes"]; Q = [o for o in rd(os.path.join(HERE, "win2_triples_hits.csv")) if o["counts"] == "yes"]
near = {}
for r in rd(os.path.join(HERE, "win2_id_chain.csv")):
    if r["dr3_source_id"] and float(r["d43_mas"]) < float(near.get(r["dr4_source_id"], ("", "1e9"))[1]): near[r["dr4_source_id"]] = (r["dr3_source_id"], r["d43_mas"])
for tag, p in LISTS:
    for r in rd(p):
        g = {"known": [], "candidate": [], "other": []}; who = set()
        for o in H:
            if o["dr4_source_id"] == r["third_sid"]:
                k, w = grade(o); g[k].append(w)
                if k != "other": who.add(o["partner"])
        mine = [o for o in Q if o["dr4_source_id"] == r["third_sid"]]
        for o in mine:
            if o["file"].startswith("resolved_quads"): g["known"].append("Shariat et al. 2025: resolved quadruple")
            elif o["file"] == "triples_catalog.csv": g["known"].append(f"Shariat et al. 2025: resolved triple, score {float(o['score']):.3f}")
            elif not any(q["file"] == "triples_catalog.csv" for q in mine): g["candidate"].append(f"Shariat et al. 2025: candidate triple, score {float(o['score']):.2f}")
            who.add("our host" if o["one_host"] == "yes" else "another star")
        st = "known" if g["known"] else "candidate" if g["candidate"] else "new"
        s3 = {near.get(i, ("none " + i,))[0] for i in {r["third_sid"], r["sid_A"], r["sid_B"]}}; want = len({r["third_sid"], r["sid_A"], r["sid_B"]})
        rows.append(dict(list=tag, name=r.get("name", ""), dr4_source_id=r["third_sid"], status=st, listed_with="; ".join(sorted(who)), listed_in="; ".join(dict.fromkeys(g["known"] + g["candidate"])), other="; ".join(dict.fromkeys(g["other"])),
                         separate_in_dr3="yes" if len(s3) == want and not any(i.startswith("none") for i in s3) else "no", tier=r["tier"]))
with open(os.path.join(HERE, "win2_status.csv"), "w", newline="") as f: w = csv.DictWriter(f, list(rows[0])); w.writeheader(); w.writerows(rows)
L = []
for tag, _ in LISTS:
    g = [r for r in rows if r["list"] == tag]; n = lambda k: sum(1 for r in g if k(r))
    L.append(f"{tag}: {len(g)} published = {n(lambda r: r['status'] == 'known')} known + {n(lambda r: r['status'] == 'candidate')} candidate before + {n(lambda r: r['status'] == 'new')} new "
             f"(new: {n(lambda r: r['status'] == 'new' and r['tier'] != 'framework_only')} Newtonian-bound, {n(lambda r: r['status'] == 'new' and r['tier'] == 'framework_only')} a0 line only; {n(lambda r: r['status'] == 'new' and r['separate_in_dr3'] == 'no')} whose stars are not all separate sources in Gaia DR3)")
    L.append(f"{tag}: known or candidate with a partner other than our host only: {[r['dr4_source_id'] for r in g if r['listed_with'] == 'another star']}")
L.append("named stars: " + "; ".join(f"{r['name']} {r['status']}" for r in rows if r["name"] and not r["name"].startswith("Zimmerman")))
if "--compare" in sys.argv:
    o = [x for x in rd(os.path.join(HERE, "..", "..", "WBC18_remaining_companions", "WBC18_published_side_check.csv")) if x["counts"] == "yes"]
    keep = lambda x: not x["table"].startswith("kervella") or "bound 1" in x["note"] or float((re.search(r"score ([\d.]+)", x["note"]) or [0, "0"])[1]) > 0
    for tag, k in (("262 list", "list262"), ("98 list", "list98")):
        a = {r["dr4_source_id"] for r in rows if r["list"] == tag and r["status"] != "new"}; b = {x["third_sid"] for x in o if k in x["sets"] and keep(x)}
        L.append(f"{tag}: listed before by this lane {len(a)}, by WBC18 {len(b)}; only here {sorted(a - b)}; only there {sorted(b - a)}")
print("\n".join(L)); open(os.path.join(HERE, "win2_status.out"), "w").write("\n".join(L) + "\n")
