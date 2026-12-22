#!/usr/bin/env python3
"""WBC18 steps 2 and 4: is a companion already in a catalogue? Two independent paths (FROZEN_CRITERIA.md).

  id path        every DR4, DR3 and DR2 id of the companion's chain against every id column (text against text)
  position path  no ids: the DR4 position moved to the catalogue's epoch, 1.0" (3" for the two J2000 tables)
A hit counts only if the catalogue star is the companion: within the radius and nearer to it than to host A or B. A row that
lists a star alone, without a partner (Kervella's list of survey targets), is kept in the table but does not count.

Usage: python3 -I wbc18_catalogues.py CATS_DIR OUT_DIR scan NAME [NAME ...] [--cut-chain | --shift60]
       python3 -I wbc18_catalogues.py CATS_DIR OUT_DIR merge
--cut-chain (mutation) keeps the DR4 id only; --shift60 (control) moves every companion by 60". Both write their own files.
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import B262, B98, HERE, RULER, WIN1, angsep, move, num, read_csv, write_csv  # noqa: E402

csv.field_size_limit(10 ** 9)
FIVE = {"tian": "Tian+2020", "er18": "El-Badry & Rix 2018", "er21": "El-Badry+2021", "moschella1": "Moschella+2022",
        "moschella2": "Moschella+2022", "superwide45": "SUPERWIDE", "superwide78": "SUPERWIDE"}
EXTRA = {"triples": "Shariat+2025 triples", "triples_all": "Shariat+2025 candidate triples", "quads": "Shariat+2025 quadruples",
         "higher": "Shariat+2025 higher-order", "nessi1": "NESSI", "nessi2": "NESSI", "nessi4": "NESSI", "gp1": "Gonzalez-Payo+2023",
         "gp2": "Gonzalez-Payo+2023", "gp4": "Gonzalez-Payo+2023", "kervella2": "Kervella+2022", "kervella3": "Kervella+2022",
         "gcns3": "Gaia nearby-star multiples", "msc": "Tokovinin MSC", "heintz": "Heintz+2022"}


def tsv(path):
    """Rows of a VizieR text table (or a plain tab-separated file) as dicts of stripped text."""
    with open(path, newline="", errors="replace") as f:
        lines = (x for x in f if x.strip() and not x.startswith("#"))
        head = [c.strip() for c in next(lines).rstrip("\n").split("\t")]
        started = False
        buf = []
        for x in lines:
            c = x.rstrip("\n").split("\t")
            if not started:
                if RULER.match(x):
                    started = True
                    buf = []
                    continue
                buf.append(c)
                if len(buf) > 3:  # no dashed line: a plain file
                    started = True
                    for b in buf:
                        yield dict(zip(head, (v.strip() for v in b)))
                continue
            yield dict(zip(head, (v.strip() for v in c)))


def sexa(s, hours):
    p = s.replace(":", " ").split()
    v = [float(x) for x in p] + [0.0, 0.0]
    neg = s.strip().startswith("-")
    d = abs(v[0]) + v[1] / 60 + v[2] / 3600
    return d * 15 if hours else (-d if neg else d)


def components(cats, name):
    """Yields (row label, [(ids, ra, dec, G), ...], note); returns epoch and radius through META."""
    c = cats
    if name == "tian":
        for i, r in enumerate(tsv(c / "tian/table.tsv")):
            yield i, [((r["Gaia"],), num(r["RA_ICRS"]), num(r["DE_ICRS"]), num(r["Gmag"])),
                      ((r["Gaia2"],), num(r["RA2deg"]), num(r["DE2deg"]), num(r["Gmag2"]))], f"sep {r['Sepau']} AU"
    elif name == "er18":
        for i, r in enumerate(tsv(c / "er18/table.tsv")):
            yield i, [((r["ID1"],), num(r["RA_ICRS"]), num(r["DE_ICRS"]), num(r["Gmag"])),
                      ((r["ID2"],), num(r["RA2deg"]), num(r["DE2deg"]), num(r["Gmag2"]))], f"sep {r['sAU']} AU"
    elif name == "er21":
        for i, r in enumerate(tsv(c / "er21/table.tsv")):
            yield i, [((r["source_id1"], r["dr2_source_id1"]), num(r["ra1"]), num(r["dec1"]), num(r["phot_g_mean_mag1"])),
                      ((r["source_id2"], r["dr2_source_id2"]), num(r["ra2"]), num(r["dec2"]), num(r["phot_g_mean_mag2"]))], f"R_chance_align {float(r['R_chance_align']):.2g}"
    elif name in ("moschella1", "moschella2"):
        for i, r in enumerate(tsv(c / name / "table.tsv")):
            yield i, [((r["GaiaDR2-1"],), num(r["_RA"]), num(r["_DE"]), num(r["G1mag"])),
                      ((r["GaiaDR2-2"],), math.nan, math.nan, num(r["G2mag"]))], ""
    elif name in ("superwide45", "superwide78"):
        a, b = ("superwide4", "superwide5") if name == "superwide45" else ("superwide7", "superwide8")
        second = {s["recno"]: s for s in tsv(c / b / "table.tsv")}  # the server sends the two tables in different row orders
        for r in tsv(c / a / "table.tsv"):
            s = second.pop(r["recno"])
            yield r["recno"], [((x["Gaia"],), num(x["RA_ICRS"]), num(x["DE_ICRS"]), num(x["Gmag"])) for x in (r, s)], "tables 4+5" if name == "superwide45" else "tables 7+8"
    elif name in ("triples", "triples_all"):
        f = "triples_catalog.csv" if name == "triples" else "triples_all_r_chance_score.csv"
        for i, r in enumerate(csv.DictReader(open(c / "triples" / f, newline=""))):
            yield i, [((r[k + "_source_id"], r[k + "_id"]), num(r[k + "_ra"]), num(r[k + "_dec"]), num(r[k + "_phot_g_mean_mag"]))
                      for k in ("inner_star1", "inner_star2", "tertiary_star")], f"R_chance_score {float(r['R_chance_score']):.2g}" if r["R_chance_score"] else ""
    elif name == "quads":
        for i, r in enumerate(csv.DictReader(open(c / "triples/resolved_quads_500pc.csv", newline=""))):
            yield i, [((r[f"star_{k}_source_id"],), num(r[f"star_{k}_ra"]), num(r[f"star_{k}_dec"]), num(r[f"star_{k}_phot_g_mean_mag"])) for k in (1, 2, 3, 4)], "resolved quadruple"
    elif name == "higher":
        for i, r in enumerate(csv.DictReader(open(c / "triples/unresolved_higher_order_multiples.csv", newline=""))):
            yield i, [((r[k],), math.nan, math.nan, math.nan) for k in ("inner_star1_id", "inner_star2_id", "tertiary_star_id")], "higher-order"
    elif name == "nessi1":
        for i, r in enumerate(tsv(c / "nessi1/table.tsv")):
            yield i, [((r["GaiaDR3"],), num(r["RAICRS"]), num(r["DEICRS"]), num(r["Gmag"]))], r["ID"]
    elif name in ("nessi2", "nessi4"):
        k4 = ("GaiaDR3-1", "GaiaDR3-2") + (("GaiaDR3-3", "GaiaDR3-4") if name == "nessi4" else ())
        for i, r in enumerate(tsv(c / name / "table.tsv")):
            yield i, [((r.get(k, ""),), math.nan, math.nan, math.nan) for k in k4], r["ID"]
    elif name in ("gp1", "gp2", "gp4"):
        for i, r in enumerate(tsv(c / name / "table.tsv")):
            if r["RAJ2000"] and r["DEJ2000"]:
                yield i, [((), sexa(r["RAJ2000"], True), sexa(r["DEJ2000"], False), num(r.get("Gmag", "")))], r.get("Name") or r.get("WDS") or r.get("Star", "")
    elif name in ("kervella2", "kervella3"):
        for i, r in enumerate(tsv(c / name / "table.tsv")):
            me = ((r["EDR3-Source"],), num(r["RA_ICRS"]), num(r["DE_ICRS"]), num(r["Gmag"]))
            if r["T"] == "1":  # the survey's own target list: one star, no partner
                yield i, [me], "listed alone (survey target)"
            else:
                yield i, [me, ((r["EDR3-Parent"] or "HIP " + r["HIP-Parent"],), math.nan, math.nan, math.nan)], f"bound {r['Bnd'] or '?'} score {r['TotSc'] or '?'}"
    elif name == "gcns3":
        for i, r in enumerate(tsv(c / "gcns3/table.tsv")):
            yield i, [((r["SourceID1"],), math.nan, math.nan, math.nan), ((r["SourceID2"],), math.nan, math.nan, math.nan)], f"binary {r['binary']} bound {r['bound']}"
    elif name == "heintz":
        for i, r in enumerate(tsv(c / "heintz/table.tsv")):
            yield i, [((r["GaiaPrim"],), num(r["RA_ICRS"]), num(r["DE_ICRS"]), num(r["Gmag"])), ((r["GaiaSec"],), num(r["RASdeg"]), num(r["DESdeg"]), num(r["GmagS"]))], "double white dwarf"
    elif name == "msc":
        for i, r in enumerate(tsv(c / "msc/table.tsv")):
            if r.get("RAJ2000") and r.get("DEJ2000"):
                s = " " in r["RAJ2000"] or ":" in r["RAJ2000"]
                yield i, [((), sexa(r["RAJ2000"], True) if s else num(r["RAJ2000"]), sexa(r["DEJ2000"], False) if s else num(r["DEJ2000"]), math.nan)], (r["ID"] + " " + r["m_ID"]).strip()
    else:
        sys.exit("unknown catalogue " + name)


def meta(name):
    if name in ("tian", "er18", "moschella1", "moschella2", "superwide45", "superwide78"):
        return 2015.5, 1.0
    return (2000.0, 3.0) if name in ("gp1", "gp2", "gp4", "msc") else (2016.0, 1.0)


def load_targets(cut=False, shift=False):
    """Companions of the 185, of the 14 known duplicates, and of the published lists, with chain and DR4 values."""
    V = {r["source_id"]: r for r in read_csv(HERE / "WBC18_gaia_dr4.csv")}
    chain = {}
    for r in read_csv(HERE / "WBC18_id_chain.csv"):
        s = chain.setdefault(r["dr4_source_id"], {r["dr4_source_id"]: "DR4"})
        if not cut:
            for k, w in (("dr3_source_id", "DR3"), ("dr2_source_id", "DR2")):
                if r[k]:
                    s.setdefault(r[k], w)
    best = {}  # the nearest id of each release only; used to name the partner when a catalogue gives no position
    for r in read_csv(HERE / "WBC18_id_chain.csv"):
        if r["dr3_source_id"]:
            k = (num(r["d43_mas"]), num(r["d32_mas"]) if r["d32_mas"] else math.inf)
            if r["dr4_source_id"] not in best or k < best[r["dr4_source_id"]][0]:
                best[r["dr4_source_id"]] = (k, {r["dr4_source_id"], r["dr3_source_id"], r["dr2_source_id"]} - {""})
    near = lambda s: best[s][1] if s in best else {s}  # noqa: E731
    hosts, sets = {}, {}
    for tag, f in (("cand185", WIN1 / "win1_candidates_185.csv"), ("list262", B262 / "WBC14_new_v1_1.csv"),
                   ("list98", B98 / "WBC16_new.csv"), ("v1_304", B262 / "WBC14_new.csv")):
        for r in read_csv(f):
            hosts[r["third_sid"]] = (r["sid_A"], r["sid_B"])
            sets.setdefault(r["third_sid"], set()).add(tag)
    for r in read_csv(WIN1 / "win1_duplicates_14.csv"):  # only the DR4 id is read
        sets[r["dr4_source_id"]].add("dup14")
    T = []
    for s in sorted(sets):
        P = [tuple(num(V[x][k]) for k in ("ra", "dec", "pmra", "pmdec")) if x in V else None for x in (s,) + hosts[s]]
        if shift:
            P[0] = (P[0][0], P[0][1] + (60.0 / 3600 if P[0][1] < 89.9 else -60.0 / 3600), P[0][2], P[0][3])
        T.append(dict(sid=s, A=hosts[s][0], B=hosts[s][1], sets=sets[s], pos=P, G=num(V[s]["phot_g_mean_mag"]),
                      ids=chain.get(s, {s: "DR4"}), idsA=near(hosts[s][0]), idsB=near(hosts[s][1])))
    return T


def scan(cats, name, T):
    epoch, rad = meta(name)
    look = {}
    for t in T:
        t["now"] = [move(*p, epoch) if p else None for p in t["pos"]]
        for i in t["ids"]:
            look.setdefault(i, []).append(t)
    rows, ra, dec, idx, cand, n = {}, [], [], [], {}, 0
    # one pass: collect id hits, and the coordinates for the position search
    order = sorted(T, key=lambda t: t["now"][0][1])
    decs = np.array([t["now"][0][1] for t in order])
    for lab, comps, note in components(cats, name):
        n += 1
        for k, (ids, a, d, G) in enumerate(comps):
            hit = [(t, i) for i in ids if i in look for t in look[i]]
            for t, i in hit:
                cand.setdefault((t["sid"], lab, k), dict(t=t, id=i, path=set()))["path"].add("id")
                rows[lab] = (comps, note)
            if d == d and a == a:
                j = np.searchsorted(decs, d - rad / 3600)
                while j < len(order) and decs[j] <= d + rad / 3600:
                    t = order[j]
                    x, y = t["now"][0]
                    if angsep(x, y, a, d) <= rad:
                        cand.setdefault((t["sid"], lab, k), dict(t=t, id="", path=set()))["path"].add("position")
                        rows[lab] = (comps, note)
                    j += 1
    out = []
    for (sid, lab, k), h in cand.items():
        t, (comps, note) = h["t"], rows[lab]
        ids, a, d, G = comps[k]
        if d == d and a == a:
            dist = [angsep(*p, a, d) if p else math.inf for p in t["now"]]
            same = dist[0] <= rad and dist[0] <= min(dist[1:])
            how = f"{dist[0]:.3f}"
        elif G == G:
            same, how = abs(G - t["G"]) <= 0.5, "G only"
        else:
            same, how = True, "id only"
        partner = []
        for m, (pid, pa, pd, _) in enumerate(comps):
            if m == k:
                continue
            if pd == pd and pa == pa:
                e = [angsep(*p, pa, pd) if p else math.inf for p in t["now"][1:]]
                w = "host A" if e[0] <= rad and e[0] <= e[1] else "host B" if e[1] <= rad else ""
            else:
                w = "host A" if any(i in t["idsA"] for i in pid) else "host B" if any(i in t["idsB"] for i in pid) else ""
            partner.append(w or ("other " + (pid[0] if pid and pid[0] else "?")))
        out.append(dict(third_sid=sid, sets=";".join(sorted(t["sets"])), catalogue=(FIVE | EXTRA)[name], table=name, row=lab, component=k + 1,
                        id_path="yes" if "id" in h["path"] else "no", matched_id=h["id"], id_release=t["ids"].get(h["id"], ""),
                        position_path="yes" if "position" in h["path"] else "no", offset_arcsec=how, dG=f"{G - t['G']:.2f}" if G == G else "",
                        same_star="yes" if same else "NO", counts="yes" if same and not note.startswith("listed alone") else "no", partners="; ".join(partner), note=note))
    return n, sorted(out, key=lambda r: (r["third_sid"], str(r["row"])))


def main():
    cats, outd, mode = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    outd.mkdir(parents=True, exist_ok=True)
    cut, shift = "--cut-chain" in sys.argv, "--shift60" in sys.argv
    tag = "_CUTCHAIN" if cut else "_SHIFT60" if shift else ""
    if mode == "scan":
        T = load_targets(cut, shift)
        for name in [x for x in sys.argv[4:] if not x.startswith("--")]:
            n, rows = scan(cats, name, T)
            cols = ["third_sid", "sets", "catalogue", "table", "row", "component", "id_path", "matched_id", "id_release", "position_path",
                    "offset_arcsec", "dG", "same_star", "counts", "partners", "note"]
            write_csv(outd / f"hits_{name}{tag}.csv", rows, cols)
            ok = [r for r in rows if r["counts"] == "yes"]
            c = {s: len({r["third_sid"] for r in ok if s in r["sets"].split(";")}) for s in ("cand185", "dup14", "list262", "list98")}
            print(f"{name}{tag}: {n} rows read; stars matched {c}; id hits that do not count {len(rows) - len(ok)}", flush=True)
        return 0
    merge(outd)
    return 0


def merge(outd):
    names = list(FIVE) + list(EXTRA)
    H = [r for n in names for r in read_csv(outd / f"hits_{n}.csv")]
    write_csv(HERE / "WBC18_catalogue_hits.csv", [r for r in H if "cand185" in r["sets"].split(";")])
    write_csv(HERE / "WBC18_published_side_check.csv", [r for r in H if "cand185" not in r["sets"].split(";") and {"list262", "list98"} & set(r["sets"].split(";"))])
    five = set(FIVE.values())
    dup = [r["dr4_source_id"] for r in read_csv(WIN1 / "win1_duplicates_14.csv")]
    cutH = [r for n in FIVE for r in read_csv(outd / f"hits_{n}_CUTCHAIN.csv")]
    shiftH = [r for n in names if (outd / f"hits_{n}_SHIFT60.csv").exists() for r in read_csv(outd / f"hits_{n}_SHIFT60.csv")]
    rows = []
    for s in dup:
        h = [r for r in H if r["third_sid"] == s and r["catalogue"] in five and r["counts"] == "yes"]
        rows.append(dict(dr4_source_id=s, id_path=";".join(sorted({r["catalogue"] for r in h if r["id_path"] == "yes"})),
                         position_path=";".join(sorted({r["catalogue"] for r in h if r["position_path"] == "yes"})),
                         matched_ids=";".join(sorted({f"{r['id_release']} {r['matched_id']}" for r in h if r["matched_id"]})),
                         partners=";".join(sorted({r["partners"].split(" ")[0] + " " + r["partners"].split(" ")[1] if r["partners"].startswith("host") else "other star" for r in h})),
                         chain_cut_id_path=";".join(sorted({r["catalogue"] for r in cutH if r["third_sid"] == s and r["id_path"] == "yes"}))))
    write_csv(HERE / "WBC18_control_14.csv", rows)
    a, b, c = (sum(bool(r[k]) for r in rows) for k in ("id_path", "position_path", "chain_cut_id_path"))
    z = sum(r["position_path"] == "yes" for r in shiftH)
    print("PASS" if a == 14 else "FAIL", f"control: id path flags {a} of 14")
    print("PASS" if b == 14 else "NOTE", f"position path flags {b} of 14")
    print("PASS" if c == 0 else "FAIL", f"mutation: chain cut after the DR4 id flags {c} of 14")
    print("PASS" if z == 0 else "FAIL", f"control: positions shifted by 60 arcsec give {z} matches ({len([n for n in names if (outd / f'hits_{n}_SHIFT60.csv').exists()])} tables)")


if __name__ == "__main__":
    sys.exit(main())
