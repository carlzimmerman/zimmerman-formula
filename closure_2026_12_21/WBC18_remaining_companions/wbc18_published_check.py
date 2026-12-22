#!/usr/bin/env python3
"""WBC18 side product: which of the published 262 and 98 companions were in a list before? One row per star, and one row per listing.

No star is looked up here. The matches come from WBC18_published_side_check.csv and its addenda A, C and F; this script adds the partner's
id and the separation from the catalogue's own row.
  WBC18_published_lists_check.csv  360 rows, one per published star, with its strongest listing
  WBC18_published_lists_hits.csv   one row per star and listing, counted or not
counted = the star is listed as a pair or system: in step 4's catalogues with any partner, in the lists of addenda A, C and F only together
with host A or B, in Kervella+2022 only with its bound flag. Everything else is kept with counted = no and the reason in `kind`.
A partner is our host by its id or position. A partner without a Gaia id (SUPERWIDE has some, with older and coarser positions) is our host
within 3 arcsec of A or B, or within 0.4 of the separation if that is less.
Usage: python3 -I wbc18_published_check.py CATS_DIR OUT_DIR rows | make      (rows: reads the catalogue copies; OUT_DIR also holds eight/;
the file of addendum F is CATS_DIR/zavada20/binaries.zip)
"""
import json
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wbc18_catalogues as W  # noqa: E402
import wbc18_eight as E8  # noqa: E402
import wbc18_more as M  # noqa: E402
import wbc18_zavada20 as F20  # noqa: E402
from wbc18_common import B262, B98, HERE, WIN1, angsep, is_id, move, num, read_csv, write_csv  # noqa: E402

STEP4 = W.components  # kept before the other two modules' readers are used
SOURCE = {"": "WBC18_published_side_check.csv", "addendum A": "WBC18_published_side_check_addendum_A.csv", "addendum C": "WBC18_published_side_check_addendum_C.csv",
          "addendum F": "WBC18_published_side_check_addendum_F.csv"}
ORDER = ["tian", "er18", "er21", "moschella1", "moschella2", "superwide45", "triples", "quads", "nagarajan", "msc", "andrews17", "tokovinin22", "kervella2", "kervella3", "medan",
         "triples_all", "superwide78", "zavada_multi", "zavada20", "zavada_merged", "slw2", "jimenez19", "oh17"]  # strongest first: vetted lists, then candidate lists


def hits():
    """One match per star and catalogue row. If a close host's id is in the star's chain, both stars of a row match; the companion's own match is kept."""
    best = {}
    for part, f in SOURCE.items():
        for r in read_csv(HERE / f):
            if {"list262", "list98"} & set(r["sets"].split(";")):
                key = (r["same_star"] != "yes", r["position_path"] != "yes", "host" not in r["partners"], abs(num(r["dG"])) if r["dG"] else 0.0)
                k = (r["third_sid"], r["table"], r["row"])
                if k not in best or key < best[k][0]:
                    best[k] = (key, dict(r, part=part or "step 4"))
    return [r for _, r in best.values()]


def read_rows(job):
    """The catalogue rows behind the matches of one table: {row label: [[ids], ra, dec, G] per star}."""
    cats, outd, name, want = job
    comp = (lambda c, n: F20.pairs(c / "zavada20/binaries.zip")) if name == "zavada20" else M.components if name in M.MORE else E8.reader(outd / "eight", False) if name in E8.T else STEP4
    got, systems = {}, {}
    for lab, comps, note in comp(cats, name):
        if str(lab) in want:
            got[str(lab)] = [[list(c[0]), *c[1:]] for c in comps]
        if name == "msc":  # one star per row; the system's name joins them
            systems.setdefault(note.split()[0], []).append([note, comps[0][1], comps[0][2]])
    if name == "msc":
        for lab, note in want.items():
            got[lab] += [[[m[0]], m[1], m[2], math.nan] for m in systems[note.split()[0]] if m[0] != note]
    seps = {}
    if name == "kervella2":
        seps = {str(i): r["Sep"] for i, r in enumerate(W.tsv(cats / name / "table.tsv")) if str(i) in want}
    return name, dict(rows=got, sep=seps)


def kind(r):
    """(what the listing says, does it count)"""
    host = "host" in r["partner"]
    if r["same_star"] != "yes":
        return "another star, a close neighbour whose id is in the chain", "no"
    if r["note"].startswith("listed alone"):
        return "named without a partner", "no"
    if r["table"].startswith("kervella") and "bound 1" not in r["note"]:
        return "neighbour of " + ("our host" if host else "another star") + ", no bound flag", "no"
    if host:
        return "listed with our host", "yes"
    return "listed with another star only", "yes" if r["part"] == "step 4" else "no"


def make(outd):
    R = json.loads((outd / "published_rows.json").read_text())
    V = {r["source_id"]: r for r in read_csv(HERE / "WBC18_gaia_dr4.csv")}
    pos = lambda s, ep: move(*(num(V[s][k]) for k in ("ra", "dec", "pmra", "pmdec")), ep)  # noqa: E731
    P = [("262", r) for r in read_csv(B262 / "WBC14_new_v1_1.csv")] + [("98", r) for r in read_csv(B98 / "WBC16_new.csv")]  # its dr3_source_id column is rounded: never read
    dup = {r["dr4_source_id"] for r in read_csv(WIN1 / "win1_duplicates_14.csv")}
    star = {r["third_sid"]: (n, r) for n, r in P}
    H = []
    for h in hits():
        s, t, k = h["third_sid"], h["table"], int(h["component"]) - 1
        n, p = star[s]
        comps, host = R[t]["rows"][h["row"]], {"A": p["sid_A"], "B": p["sid_B"]}
        me, lab = comps[k], h["partners"].split("; ")
        lst = []
        for j, c in enumerate(c for m, c in enumerate(comps) if m != k):
            who = lab[j] if j < len(lab) and lab[j].startswith("host") else "another star"
            if t == "msc":  # by position, 3 arcsec at J2000
                d = {x: angsep(*pos(i, 2000.0), c[1], c[2]) for x, i in host.items()}
                x = min(d, key=d.get)
                who = "host " + x if d[x] <= 3 else "another star"
            if not who.startswith("host") and not any(c[0]) and c[1] == c[1]:  # no Gaia id: the unresolved host pair with a coarse position?
                ep = W.meta(t)[0]
                d = {x: angsep(*pos(i, ep), c[1], c[2]) for x, i in host.items()}
                x = min(d, key=d.get)
                who = "host " + x if d[x] <= min(3.0, 0.4 * angsep(*pos(s, ep), *pos(host[x], ep))) else who
            if me[1] == me[1] and c[1] == c[1]:
                sep, src = angsep(me[1], me[2], c[1], c[2]), "catalogue"
            elif h["row"] in R[t]["sep"] and R[t]["sep"][h["row"]]:
                sep, src = float(R[t]["sep"][h["row"]]), "catalogue"
            elif t == "medan":
                sep, src = float(h["note"].split()[1]), "catalogue"
            elif who.startswith("host"):
                sep, src = angsep(*pos(s, 2017.5), *pos(host[who[-1]], 2017.5)), "Gaia DR4"
            else:
                sep, src = math.nan, ""
            lst.append((not who.startswith("host"), sep if sep == sep else 1e9, who, next((i for i in c[0] if i), ""), src))
        lst.sort()
        ids = [i for i in me[0] if i]
        r = dict(list=n, name=p.get("name", ""), dr4_id_C=s, one_of_the_14="yes" if s in dup else "no", catalogue=h["catalogue"] + (" (tables 7+8)" if t == "superwide78" else " (tables 4+5)" if t == "superwide45" else ""), table=t, part=h["part"], same_star=h["same_star"],
                 path="+".join(x for x, y in (("id", h["id_path"]), ("position", h["position_path"])) if y == "yes"), matched_id=h["matched_id"] or (ids[0] if ids else ""),
                 partner=", ".join(x[2] for x in lst[:3]), partner_id=" ".join(x[3] for x in lst[:3]).strip(), sep_arcsec=f"{lst[0][1]:.3f}" if lst and lst[0][1] < 1e9 else "", sep_from=lst[0][4] if lst else "",
                 match_offset_arcsec=h["offset_arcsec"] if h["offset_arcsec"][:1].isdigit() else "", dG=h["dG"], note=h["note"], catalogue_row=h["row"])
        r["kind"], r["counted"] = kind(r)
        H.append(r)
    H.sort(key=lambda r: (r["list"] != "262", r["dr4_id_C"], r["counted"] != "yes", "host" not in r["partner"], ORDER.index(r["table"])))
    cols = ["list", "name", "dr4_id_C", "counted", "kind", "catalogue", "path", "matched_id", "partner", "partner_id", "sep_arcsec", "sep_from", "match_offset_arcsec", "dG", "note", "one_of_the_14", "part", "catalogue_row"]
    write_csv(HERE / "WBC18_published_lists_hits.csv", H, cols)
    by, out = {}, []
    for r in H:
        by.setdefault(r["dr4_id_C"], []).append(r)
    for n, p in P:
        h = by.get(p["third_sid"], [])
        yes, best, names = [x for x in h if x["counted"] == "yes"], h[0] if h else {}, lambda X: "; ".join(dict.fromkeys(x["catalogue"] for x in X))  # noqa: E731
        out.append(dict(list=n, name=p.get("name", ""), dr4_id_C=p["third_sid"], host_A=p["sid_A"], host_B=p["sid_B"], listed_before="yes" if yes else "no",
                        with_our_host="yes" if any("host" in x["partner"] for x in yes) else "no", one_of_the_14="yes" if p["third_sid"] in dup else "no",
                        **{k: best.get(k, "") for k in ("catalogue", "kind", "path", "matched_id", "partner", "partner_id", "sep_arcsec", "match_offset_arcsec", "note")},
                        all_counted=names(yes), found_but_not_counted=names([x for x in h if x["counted"] != "yes"])))
    write_csv(HERE / "WBC18_published_lists_check.csv", out)
    bad = [r for r in out for k in ("dr4_id_C", "host_A", "host_B") if not is_id(r[k]) or r[k] not in V]
    print("PASS" if not bad and len(out) == 360 == len({r["dr4_id_C"] for r in out}) else "FAIL", len(out), "stars, every id exact text and known to the Gaia archive")
    d = [r for r in out if r["one_of_the_14"] == "yes"]
    print("PASS" if len(d) == 14 and all(r["listed_before"] == "yes" for r in d) else "FAIL", f"{sum(r['listed_before'] == 'yes' for r in d)} of 14 known repeats come out as listed before")
    for n in ("262", "98"):
        q = [r for r in out if r["list"] == n]
        y = [r for r in q if r["listed_before"] == "yes"]
        only = {k: sum(r["listed_before"] == "no" and r["kind"] == k for r in q) for k in sorted({r["kind"] for r in q if r["kind"] and r["listed_before"] == "no"})}
        print(f"{n} list: {len(q)} stars, {len(y)} listed before ({sum(r['with_our_host'] == 'yes' for r in y)} with our host), {len(q) - len(y)} not; found but not counted: {only}")
    print(len(H), "listings,", sum(r["counted"] == "yes" for r in H), "counted; without a separation:", [(r["dr4_id_C"], r["table"]) for r in H if not r["sep_arcsec"] and r["kind"] != "named without a partner"])
    return 0


def main():
    cats, outd = Path(sys.argv[1]), Path(sys.argv[2])
    if sys.argv[3] == "make":
        return make(outd)
    want = {}
    for r in hits():
        want.setdefault(r["table"], {})[r["row"]] = r["note"]
    with ProcessPoolExecutor(4) as ex:
        res = dict(ex.map(read_rows, [(cats, outd, n, w) for n, w in want.items()]))
    miss = {n: sorted(set(w) - set(res[n]["rows"])) for n, w in want.items() if set(w) - set(res[n]["rows"])}
    (outd / "published_rows.json").write_text(json.dumps(res))
    print("PASS" if not miss else "FAIL", {n: len(v["rows"]) for n, v in res.items()}, "rows read; missing:", miss)
    return len(miss)


if __name__ == "__main__":
    sys.exit(main())
