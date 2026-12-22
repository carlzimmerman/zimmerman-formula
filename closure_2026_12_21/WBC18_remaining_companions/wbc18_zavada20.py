#!/usr/bin/env python3
"""WBC18 addendum F: the full pair list of Zavada & Piska 2020, and which stars the unread lists could still hide (ADDENDUM_F_FULL_2020_LIST.md).

scan  compares the 185 and the published 262 and 98 with the list -> WBC18_catalogue_hits_addendum_F.csv, WBC18_published_side_check_addendum_F.csv
hide  names passing stars that could be among the pairs the authors' merged list leaves out; needs the catalogue copies in CATS_DIR
ZIP is the authors' file. It is read in place, never unpacked; its sha256 must be the one in the addendum.
Usage: python3 -I wbc18_zavada20.py ZIP scan      python3 -I wbc18_zavada20.py ZIP hide CATS_DIR
"""
import csv
import hashlib
import io
import math
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wbc18_catalogues as W  # noqa: E402
import wbc18_more as M  # noqa: E402
from wbc18_common import HERE, angsep, num, read_csv, write_csv  # noqa: E402

SHA = "9a7dbcea5d9bb893091d2c41d9801ea10d8da64051fa6083b67bd0539ebfbc37"
KNOWN = ("3604769865464477824", "441519137638296576", "5585278928890699264")  # published stars the other session found only in this list
COLS = ["third_sid", "sets", "catalogue", "table", "row", "component", "id_path", "matched_id", "id_release", "position_path", "offset_arcsec", "dG", "same_star", "counts", "partners", "note"]


def pairs(path):
    """(group, [two stars], note); a star is ((DR2 id,), ra, dec, G)."""
    g = {}
    with zipfile.ZipFile(path) as z, z.open("Catalogue3D-Zavada-ver03-binaries.csv") as f:
        for r in csv.DictReader(io.TextIOWrapper(f, encoding="utf-8", errors="replace", newline="")):
            g.setdefault(r["#GroupID"], []).append(((r["source_id"].strip(),), num(r["ra"]), num(r["dec"]), num(r["phot_g_mean_mag"])))
    return [(k, v, "pair") for k, v in g.items()]


def scan(P):
    W.components, W.meta, W.EXTRA = (lambda cats, name: iter(P)), (lambda name: (2015.5, 1.0)), W.EXTRA | {"zavada20": "Zavada & Piska 2020"}
    res = {}
    for shift in (False, True):
        _, rows = W.scan(None, "zavada20", W.load_targets(shift=shift))
        for r in rows:
            r["counts"] = "yes" if r["same_star"] == "yes" and "host" in r["partners"] else "no"
        res[shift] = rows
    H = res[False]
    write_csv(HERE / "WBC18_catalogue_hits_addendum_F.csv", [r for r in H if "cand185" in r["sets"].split(";")], COLS)
    write_csv(HERE / "WBC18_published_side_check_addendum_F.csv", [r for r in H if {"list262", "list98"} & set(r["sets"].split(";"))], COLS)
    far = [r["third_sid"] for r in res[True] if r["position_path"] == "yes"]
    odd = [(r["third_sid"], r["offset_arcsec"]) for r in H if r["same_star"] == "yes" and r["id_path"] != r["position_path"]]
    lost = [s for s in KNOWN if not any(r["third_sid"] == s and r["counts"] == "yes" for r in H)]
    print("PASS" if not far else "FAIL", "positions shifted by 60 arcsec:", len(far), "matches")
    print("PASS" if not odd else "NOTE", "id and position paths disagree for", odd)
    print("PASS" if not lost else "FAIL", len(KNOWN) - len(lost), "of", len(KNOWN), "published stars found by the other session come back", lost)
    ok = {r["third_sid"] for r in read_csv(HERE / "WBC18_verdicts.csv") if r["verdict"] in ("NEW", "PASS_SIMBAD_PENDING")}
    for s in ("cand185", "list262", "list98"):
        R = [r for r in H if s in r["sets"].split(";") and r["same_star"] == "yes"]
        print(s, "with a host of ours:", len({r["third_sid"] for r in R if r["counts"] == "yes"}), "| only with another star:", sorted({r["third_sid"] for r in R} - {r["third_sid"] for r in R if r["counts"] == "yes"}))
    for r in H:
        if r["third_sid"] in ok and "cand185" in r["sets"].split(";"):
            print("  so far passing:", r["third_sid"], "counts" if r["counts"] == "yes" else "does not count", "|", r["partners"], "| offset", r["offset_arcsec"], "dG", r["dG"], "pair", r["row"])
    return bool(far or lost)


def partners(groups):
    d = {}
    for _, comps, _ in groups:
        for i, c in enumerate(comps):
            for x in c[0]:
                if x:
                    d.setdefault(x, set()).update(next((y for y in o[0] if y), "no id") for j, o in enumerate(comps) if j != i)
    return d


def latitude(ra, dec):
    x, y, p, q = map(math.radians, (ra, dec, 192.85948, 27.12825))
    return math.degrees(math.asin(math.sin(y) * math.sin(q) + math.cos(y) * math.cos(q) * math.cos(x - p)))


def hide(P, cats):
    full = {"SUPERWIDE": partners(W.components(cats, "superwide45")), "Jimenez-Esteban+2019": partners(M.components(cats, "jimenez19")),
            "Zavada & Piska 2020": partners(P), "2021 triples and quadruples": partners(M.components(cats, "zavada_multi"))}
    print("stars with a partner in the lists at hand:", {k: len(v) for k, v in full.items()})
    merged = {frozenset(c[0][0] for c in comps) for _, comps, _ in M.components(cats, "zavada_merged")}
    G = {r["source_id"]: num(r["parallax"]) for r in read_csv(HERE / "WBC18_gaia_dr4.csv")}
    ok = {r["third_sid"]: r["group"] for r in read_csv(HERE / "WBC18_verdicts.csv") if r["verdict"] in ("NEW", "PASS_SIMBAD_PENDING")}
    cut = {r["third_sid"] for r in read_csv(HERE / "WBC18_catalogue_hits_addendum_F.csv") if r["counts"] == "yes"}
    out, seen = [], []
    for t in W.load_targets():
        me = set(t["ids"])
        us = {"companion": me, "host A": set(t["idsA"]), "host B": set(t["idsB"])}
        riv = sorted({f"{k} in {n}" for k, ids in us.items() for n, d in full.items()
                      if set().union(*(d.get(i, set()) for i in ids)) - ids - (us["host A"] | us["host B"] if k == "companion" else me)})
        th = min(angsep(*t["pos"][0][:2], *p[:2]) for p in t["pos"][1:] if p)
        r21 = th < 15.5 and abs(latitude(*t["pos"][0][:2])) > 24.9
        r6 = max(G[s] for s in (t["sid"], t["A"], t["B"]) if s in G) > 9.5
        own = [frozenset((i, j)) for i in me for j in full["Zavada & Piska 2020"].get(i, ()) if j in us["host A"] | us["host B"]]
        if own:  # paired with a host in the full list of 2020: did the merged list keep the pair, and if not, why?
            seen.append((any(p in merged for p in own), bool(riv), abs(latitude(*t["pos"][0][:2])) > 24.9 or r6))
        if t["sid"] in ok and t["sid"] not in cut and "cand185" in t["sets"]:
            out.append((t["sid"], ok[t["sid"]], r21, r6, riv, th))
    drop, kept = [x for x in seen if not x[0]], [x for x in seen if x[0]]
    rest = [x for x in drop if not x[1]]
    print(f"test of the test: {len(drop)} of our companions are paired with a host in the full list of 2020 but not in the merged list; {len(drop) - len(rest)} of them have a partner clash at hand;",
          f"of the other {len(rest)}, {sum(x[2] for x in rest)} lie in the field of an unread list (of the {len(kept)} pairs that were kept {sum(x[2] for x in kept)} do, {sum(x[1] for x in kept)} with a clash)")
    a, b = [x for x in out if x[2]], [x for x in out if x[3]]
    named = [x for x in out if (x[2] or x[3]) and x[4] or x[2] and x[3]]
    print(f"{len(out)} passing stars: within reach of the list of 2021 {len(a)}, of Sapozhnikov+2020 {len(b)}, of both {sum(x[3] for x in a)}; COULD_BE_HIDDEN: {len(named)}")
    for s, g, x, y, riv, th in named:
        print("  ", s, g, f"{th:.1f} arcsec", "reach 2021" if x else "", "reach Sapozhnikov" if y else "", "|", "; ".join(riv) or "no clash at hand")
    return 0


def main():
    path = Path(sys.argv[1])
    if hashlib.sha256(path.read_bytes()).hexdigest() != SHA:
        sys.exit("not the file named in the addendum")
    P = pairs(path)
    good = len(P) == 80560 and all(len(c) == 2 and c[0][0] != c[1][0] and all(math.isfinite(x[1] + x[2]) for x in c) for _, c, _ in P)
    print("PASS" if good else "FAIL", f"file as named; {sum(len(c) for _, c, _ in P)} rows, {len(P)} pairs of two different stars")
    return (scan(P) if sys.argv[2] == "scan" else hide(P, Path(sys.argv[3]))) or not good


if __name__ == "__main__":
    sys.exit(main())
