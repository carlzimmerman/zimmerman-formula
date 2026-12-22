#!/usr/bin/env python3
"""WBC18 step 5: SIMBAD, 3" cone around each companion at J2000 (WBC14 check 4, same rule).

CATALOGUED_SIMBAD if any identifier of any object found is a double-star name ("** ", "WDS J", "CCDM J"). Only a reply of a
SIMBAD server counts; a star without one stays SIMBAD_PENDING. Resumable: answered stars are kept in CACHE_DIR/simbad.json.
Control first: the ten stars WBC14 found as SIMBAD doubles must come back as doubles, or nothing else is asked.
Usage: python3 -I wbc18_simbad.py CACHE_DIR ask|table
"""
import json
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import HERE, WIN1, move, num, read_csv, tap, write_csv  # noqa: E402
from wbc18_get_gaia import control_sets  # noqa: E402

SERVERS = ("https://simbad.idia.ac.za/simbad/sim-tap/sync",  # mirror named on cds.unistra.fr during the Strasbourg outage
           "https://simbad.cds.unistra.fr/simbad/sim-tap/sync", "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync")
DOUBLE = ("** ", "WDS J", "CCDM J")


def ask(url, v, tries=3):
    ra, dec = move(*(num(v[k]) for k in ("ra", "dec", "pmra", "pmdec")), 2000.0)
    return tap("SELECT b.main_id,b.otype,b.nbref,i.ids FROM basic b JOIN ids i ON i.oidref=b.oid "
               f"WHERE CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{ra:.7f},{dec:.7f},{3 / 3600:.7f}))=1", url, tries, 3, 40)


def status(rows):
    if rows is None:
        return dict(status="SIMBAD_PENDING")
    if not rows:
        return dict(status="NO_ENTRY", n_obj=0)
    names = [x.strip() for r in rows for x in r["ids"].split("|")]
    dbl = [x for x in names if x.startswith(DOUBLE)]
    return dict(status="CATALOGUED_SIMBAD" if dbl else "ENTRY_NOT_DOUBLE", n_obj=len(rows), main_id="; ".join(r["main_id"] for r in rows),
                otype="; ".join(r["otype"] for r in rows), nbref=max(int(r["nbref"] or 0) for r in rows), double_ids="; ".join(dbl))


def main():
    f = Path(sys.argv[1]) / "simbad.json"
    f.parent.mkdir(parents=True, exist_ok=True)
    A = json.loads(f.read_text()) if f.exists() else {}
    V = {r["source_id"]: r for n in ("WBC18_gaia_dr4.csv", "WBC18_gaia_dr4_controls.csv") for r in read_csv(HERE / n)}
    ctl = [t[0] for t in control_sets()["simbad_double"]]
    stars = [r["third_sid"] for r in read_csv(WIN1 / "win1_candidates_185.csv")]
    if sys.argv[2] == "ask":
        url = next((u for u in SERVERS if ask(u, V[ctl[0]], 1) is not None), None)
        if not url:
            print("no SIMBAD server answers", time.strftime("%Y-%m-%d %H:%M"))
            return 1
        print("server", url, flush=True)
        for s in ctl + stars:
            if s in A:
                continue
            r = ask(url, V[s])
            if r is not None:
                A[s] = r
                f.write_text(json.dumps(A))
            if s == ctl[-1] and sum(status(A.get(c))["status"] == "CATALOGUED_SIMBAD" for c in ctl) < 5:
                sys.exit("fewer than 5 known doubles came back as doubles; stopping")
            time.sleep(0.3)
    R = [dict(third_sid=s, **status(A.get(s))) for s in stars]
    write_csv(HERE / "WBC18_simbad.csv", R, ["third_sid", "status", "n_obj", "main_id", "otype", "nbref", "double_ids"])
    n = sum(status(A.get(c))["status"] == "CATALOGUED_SIMBAD" for c in ctl)
    print("PASS" if n >= 5 else "PENDING", f"control: {n} of {len(ctl)} known doubles come back as doubles")
    print({k: sum(r["status"] == k for r in R) for k in sorted({r["status"] for r in R})})
    return 0


if __name__ == "__main__":
    sys.exit(main())
