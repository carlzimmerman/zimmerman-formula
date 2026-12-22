#!/usr/bin/env python3
"""WBC18 addendum D: is one of our systems in a list of companions of TESS planet-candidate hosts? (rules in ADDENDUM_D_TESS_HOSTS.md)

Asks the server for three small tables and compares every star of every system (C, A and B) by position. Writes no file.
Behmard+2022 gives J2000 positions without saying for which year, so it is compared for 2000 and for 2016.
Usage: python3 -I wbc18_toi.py
"""
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import wbc18_catalogues as W  # noqa: E402
import wbc18_eight as E  # noqa: E402
from wbc18_common import HERE, VIZIER, angsep, curl, move, num, read_csv  # noqa: E402

T = {"behmard22": ("J/AJ/163/160/table1", "Behmard+2022", (2000.0, 2016.0), 3.0, "RAJ2000 DEJ2000 TIC Comp"),
     "mug22": ("J/AN/343/24017/table3", "Mugrauer+2022", (2015.5,), 1.0, "RA_ICRS DE_ICRS Name Sep"),
     "mug23": ("J/AN/344/55/table3", "Mugrauer+2023", (2015.5,), 1.0, "RA_ICRS DE_ICRS Name Sep")}


def match(rows, epochs, rad, stars):
    """stars: (label, ra, dec, pmra, pmdec at 2017.5); returns (label, row name, offset)."""
    out = []
    for lab, *p in stars:
        at = [move(*p, e) for e in epochs]
        for name, a, d in rows:
            if abs(d - p[1]) < 0.01:
                x = min(angsep(*q, a, d) for q in at)
                if x <= rad:
                    out.append((lab, name, round(x, 3)))
    return out


def main():
    ok = {r["third_sid"] for r in read_csv(HERE / "WBC18_verdicts.csv") if r["verdict"] in ("NEW", "PASS_SIMBAD_PENDING")}
    systems = {False: E.targets(), True: None}
    stars = [(f"{w} of {t['sid']}" + (" (passes)" if t["sid"] in ok else ""), *p) for t in systems[False] for w, p in zip("CAB", t["pos"]) if p]
    away = [(lab, a, d + (60 / 3600 if d < 89 else -60 / 3600), x, y) for lab, a, d, x, y in stars]
    E.T.update(T)  # E.query looks the table up by name
    bad = 0
    for name, (table, label, epochs, rad, _) in T.items():
        raw = E.query(name, [])
        n = re.search(r"nrows=(\d+)", curl(["-G", VIZIER, "--data-urlencode", "-source=" + table, "--data-urlencode", "-meta.all"]))
        deg = lambda s, h: W.sexa(s, h) if " " in s else num(s)  # noqa: E731
        k = T[name][4].split()
        rows = [(r.get("Name") or "TIC " + r["TIC"], deg(r[k[0]], True), deg(r[k[1]], False)) for r in raw]
        full = bool(n) and int(n[1]) == len(rows) and all(math.isfinite(x[1] + x[2]) for x in rows)
        own = [(x[0], x[1], x[2], 0.0, 0.0) for x in rows[:5]]
        again = len({m[0] for m in match(rows, epochs, rad, own)})
        hit, off = match(rows, epochs, rad, stars), match(rows, epochs, rad, away)
        good = full and again == len({x[0] for x in own}) and not off
        bad += not good
        print("PASS" if good else "FAIL", f"{label}: {len(rows)} rows, server says {n and n[1]}; {again} of {len({x[0] for x in own})} test rows found again; shifted by 60 arcsec: {len(off)} matches")
        print("    ", len(stars), "stars of", len(systems[False]), "systems compared; matches:", hit or "none")
    return bad


if __name__ == "__main__":
    sys.exit(main())
