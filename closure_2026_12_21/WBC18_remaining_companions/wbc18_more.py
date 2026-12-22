#!/usr/bin/env python3
"""WBC18 addendum A: six more lists of pairs and triples (rules in ADDENDUM_A_MORE_CATALOGUES.md).

Uses the matching code of wbc18_catalogues.py (id chain, position path, same-star rule). A hit counts only if the list
puts the companion in one pair or group together with host A or B.
Usage: python3 -I wbc18_more.py CATS_DIR OUT_DIR get [NAME ...]        downloads, each list into its own folder (outside the repository)
       python3 -I wbc18_more.py CATS_DIR OUT_DIR scan [NAME ...] [--shift60]     python3 -I wbc18_more.py CATS_DIR OUT_DIR merge
"""
import csv
import io
import math
import sys
import zipfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wbc18_catalogues as W  # noqa: E402
from wbc18_common import HERE, VIZIER, curl, num, read_csv, write_csv  # noqa: E402

MORE = {"zavada_multi": "Zavada & Piska 2021 trinaries and quaternaries", "zavada_merged": "Zavada & Piska merged pair list", "tokovinin22": "Tokovinin 2022 resolved triples",
        "nagarajan": "Nagarajan & El-Badry 2024", "andrews17": "Andrews+2017", "jimenez19": "Jimenez-Esteban+2019", "oh17": "Oh+2017"}
EPOCH = {"zavada_multi": 2015.5, "zavada_merged": 2015.5, "tokovinin22": 2000.0, "nagarajan": 2016.0, "andrews17": 2015.0, "jimenez19": 2015.5, "oh17": 2015.0}
SERVER_ROWS = {"tokovinin22": 1176, "andrews17": 7108, "jimenez19": 11550, "oh17": 10606}
NAN = math.nan
PISKA, NAGARAJAN = "https://www.fzu.cz/~piska/Catalogue/", "https://zenodo.org/api/records/12791391/files/astrometric_binaries_{}_solutions.fits/content"
FILES = {"zavada_multi": {"tq.zip": PISKA + "Catalogue2D-Zavada-ver01-trinquat.zip"}, "zavada_merged": {"merged.csv": PISKA + "mergedcatalogue2.csv"},
         "nagarajan": {f + ".fits": NAGARAJAN.format(f) for f in ("orbital", "acceleration")}}
TABLES = {"tokovinin22": ("J/ApJ/926/1/table1", "*"), "andrews17": ("J/MNRAS/472/675/table2", "recno,Gaia-ID1,RAdeg1,DEdeg1,Gaia-ID2,RAdeg2,DEdeg2,P(powerlaw),Sep"),
          "jimenez19": ("J/AJ/157/78/table2", "recno,GaiaDR2,RAGdeg,DEGdeg,Gmag,GroupID,GroupSize,Sep1"), "oh17": ("J/AJ/153/257/table1a", "recno,Star,Gaia,RAJ2000,DEJ2000,Gmag,Group,Size")}


def get(cats, name):
    (cats / name).mkdir(parents=True, exist_ok=True)
    if name in FILES:
        for f, u in FILES[name].items():
            curl([u, "-o", str(cats / name / f)], 600)
    else:
        t, out = TABLES[name]
        curl(["-G", VIZIER, "--data-urlencode", "-source=" + t, "--data-urlencode", "-out.max=unlimited", "--data-urlencode", "-out.all" if out == "*" else "-out=" + out, "-o", str(cats / name / "table.tsv")], 300)
    print(name, [(f.name, f.stat().st_size) for f in sorted((cats / name).iterdir())], flush=True)


def groups(rows, key, one, note):
    g = {}
    for r in rows:
        g.setdefault(r[key], []).append(r)
    for k, m in g.items():
        yield k, [one(r) for r in m], f"{note} of {len(m)}"


def components(cats, name):
    if name == "zavada_multi":
        z = zipfile.ZipFile(cats / "zavada_multi/tq.zip")
        for kind in ("trinaries", "quaternaries"):
            rows = list(csv.DictReader(io.TextIOWrapper(z.open(f"Catalogue2D-Zavada-ver01-{kind}.csv"), encoding="utf-8", errors="replace")))
            for k, c, n in groups(rows, "#GroupID", lambda r: ((r["source_id"],), num(r["ra"]), num(r["dec"]), num(r["phot_g_mean_mag"])), "group"):
                yield f"{kind[:4]}{k}", c, n
    elif name == "zavada_merged":  # n, mask, two DR2 ids; the digits of the mask name the source lists
        src = ("Zavada & Piska 2021", "", "SUPERWIDE", "Zavada & Piska 2020", "Jimenez-Esteban+2019", "Sapozhnikov+2020")
        for r in csv.DictReader(open(cats / "zavada_merged/merged.csv", newline="")):
            yield r["#n"], [((r[k],), NAN, NAN, NAN) for k in ("dr2_source_id1", "dr2_source_id2")], ", ".join(s for s, d in zip(src, r["mask"]) if d != "0")
    elif name == "tokovinin22":
        yield from groups(W.tsv(cats / name / "table.tsv"), "N", lambda r: ((r["Gaia"],), num(r["_RA"]), num(r["_DE"]), num(r["Gmag"])), "system")
    elif name == "nagarajan":
        from astropy.io import fits  # ids are 64-bit whole numbers in the file; str() of them is exact
        for f in ("orbital", "acceleration"):
            with fits.open(cats / name / f"{f}.fits") as h:
                d = h[1].data
                col = {k: d[k] for k in ("source_id1", "source_id2", "ra1", "ra2", "dec1", "dec2", "phot_g_mean_mag1", "phot_g_mean_mag2", "R_chance_align")}
                assert col["source_id1"].dtype.kind == "i"
                for i in range(len(d)):
                    yield f"{f}{i}", [((str(int(col["source_id" + k][i])),), float(col["ra" + k][i]), float(col["dec" + k][i]), float(col["phot_g_mean_mag" + k][i])) for k in "12"], \
                        f"R_chance_align {float(col['R_chance_align'][i]):.2g}"
    elif name == "andrews17":
        for r in W.tsv(cats / name / "table.tsv"):
            yield r["recno"], [((r["Gaia-ID" + k],), num(r["RAdeg" + k]), num(r["DEdeg" + k]), NAN) for k in "12"], f"P {r['P(powerlaw)']}"
    elif name == "jimenez19":
        yield from groups(W.tsv(cats / name / "table.tsv"), "GroupID", lambda r: ((r["GaiaDR2"],), num(r["RAGdeg"]), num(r["DEGdeg"]), num(r["Gmag"])), "group")
    elif name == "oh17":
        yield from groups(W.tsv(cats / name / "table.tsv"), "Group", lambda r: ((r["Gaia"],), num(r["RAJ2000"]), num(r["DEJ2000"]), num(r["Gmag"])), "group")


def main():
    cats, outd, mode = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3]
    shift = "--shift60" in sys.argv
    tag = "_SHIFT60" if shift else ""
    if mode == "get":
        for name in sys.argv[4:] or list(MORE):
            get(cats, name)
        return 0
    if mode == "scan":
        W.components, W.meta, W.EXTRA = components, lambda n: (EPOCH[n], 1.0), W.EXTRA | MORE
        T = W.load_targets(shift=shift)
        for name in [x for x in sys.argv[4:] if not x.startswith("--")] or list(MORE):
            total = [0]

            def counting(c, n, f=components):
                for lab, comps, note in f(c, n):
                    total[0] += len(comps)
                    yield lab, comps, note
            W.components = counting
            n, rows = W.scan(cats, name, T)
            for r in rows:
                r["counts"] = "yes" if r["same_star"] == "yes" and "host" in r["partners"] else "no"
                r["partners"] = r["partners"] if len(r["partners"]) < 120 else r["partners"][:100] + " ..."
            cols = ["third_sid", "sets", "catalogue", "table", "row", "component", "id_path", "matched_id", "id_release", "position_path", "offset_arcsec", "dG", "same_star", "counts", "partners", "note"]
            write_csv(outd / f"more_{name}{tag}.csv", rows, cols)
            c = {s: (len({r["third_sid"] for r in rows if r["counts"] == "yes" and s in r["sets"].split(";")}), len({r["third_sid"] for r in rows if s in r["sets"].split(";")})) for s in ("cand185", "list262", "list98")}
            want = SERVER_ROWS.get(name)
            extra = "" if want is None else f"; {total[0] if name != 'andrews17' else n} rows, server says {want}" + ("" if (total[0] if name != "andrews17" else n) == want else "  FAIL")
            print(f"{name}{tag}: {n} pairs or groups{extra}; with our host / listed at all: {c}", flush=True)
        return 0
    H = [r for n in MORE for r in read_csv(outd / f"more_{n}.csv")]
    write_csv(HERE / "WBC18_catalogue_hits_addendum_A.csv", [r for r in H if "cand185" in r["sets"].split(";")])
    write_csv(HERE / "WBC18_published_side_check_addendum_A.csv", [r for r in H if "cand185" not in r["sets"].split(";") and {"list262", "list98"} & set(r["sets"].split(";"))])
    Z = [r for n in MORE if (outd / f"more_{n}_SHIFT60.csv").exists() for r in read_csv(outd / f"more_{n}_SHIFT60.csv")]
    z = sum(r["position_path"] == "yes" for r in Z)
    print("PASS" if not z else "FAIL", f"positions shifted by 60 arcsec give {z} matches")
    both = [r for r in H if r["offset_arcsec"] not in ("id only", "G only") and r["same_star"] == "yes"]
    dis = [r for r in both if r["id_path"] != r["position_path"]]
    print("PASS" if not [r for r in dis if r["table"] not in ("andrews17", "oh17")] else "NOTE", f"both paths agree on {len(both) - len(dis)} of {len(both)} rows; the rest (DR1 lists have DR1 ids, which are not in the chain):",
          [(r["third_sid"], r["table"], r["id_path"], r["position_path"], r["offset_arcsec"]) for r in dis])
    return 0


if __name__ == "__main__":
    sys.exit(main())
