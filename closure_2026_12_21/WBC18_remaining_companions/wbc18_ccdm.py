#!/usr/bin/env python3
"""WBC18, information only (added last): is a companion a listed component in CCDM (Dommanget & Nys 2002, VizieR I/274)?

SIMBAD takes the names that step 5 looks for from the Washington catalogue ("** ", "WDS J") and from CCDM ("CCDM J"). While SIMBAD
is down, this looks at the second of the two directly. It does not replace the SIMBAD step and removes nobody by itself.
Usage: python3 -I wbc18_ccdm.py CATS_DIR get      python3 -I wbc18_ccdm.py CATS_DIR      (writes WBC18_ccdm.csv)
"""
import sys
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import SkyCoord

sys.path.insert(0, str(Path(__file__).resolve().parent))
from wbc18_common import HERE, VIZIER, curl, move, num, read_csv, write_csv  # noqa: E402
from wbc18_get_gaia import control_sets  # noqa: E402

ROWS, NEAR, WIDE = 105838, 5.0, 60.0  # rows the server reports; arcsec


def main():
    f = Path(sys.argv[1]) / "ccdm/table.tsv"
    if sys.argv[2:] == ["get"]:
        f.parent.mkdir(parents=True, exist_ok=True)
        curl(["-G", VIZIER, "--data-urlencode", "-source=I/274/ccdm", "--data-urlencode", "-out.max=unlimited", "--data-urlencode", "-out.add=_RAJ,_DEJ",
              "--data-urlencode", "-out=CCDM,Comp,rho,theta,Vmag", "-o", str(f)], 300)
        print(f.stat().st_size, "bytes")
        return 0
    R = [[c.strip() for c in x.rstrip("\n").split("\t")] for x in open(f, errors="replace") if x[:1].isdigit()]
    print("PASS" if len(R) == ROWS else "FAIL", len(R), "rows; the server reports", ROWS)
    cat = SkyCoord(np.array([float(r[0]) for r in R]), np.array([float(r[1]) for r in R]), unit="deg")
    V = {r["source_id"]: r for n in ("WBC18_gaia_dr4.csv", "WBC18_gaia_dr4_controls.csv") for r in read_csv(HERE / n)}
    passing = {r["third_sid"] for r in read_csv(HERE / "WBC18_clean_list.csv")}
    known = [t[0] for t in control_sets()["simbad_double"]]
    out = []
    for kind, ids in (("185", [r["third_sid"] for r in read_csv(HERE / "WBC18_verdicts.csv")]), ("known SIMBAD double", known)):
        at = SkyCoord([move(*(num(V[i][k]) for k in ("ra", "dec", "pmra", "pmdec")), 2000.0) for i in ids], unit="deg")
        j, d, _ = at.match_to_catalog_sky(cat)
        for s, i, x in zip(ids, j, d.arcsec):
            out.append(dict(third_sid=s, kind=kind, passes="yes" if s in passing else "no", nearest_ccdm=R[i][2] + " " + R[i][3] if x < WIDE else "",
                            offset_arcsec=f"{x:.1f}" if x < WIDE else "", ccdm_sep=R[i][4] if x < WIDE else "", ccdm_pa=R[i][5] if x < WIDE else "", listed="yes" if x < NEAR else "no"))
    write_csv(HERE / "WBC18_ccdm.csv", out)
    n = lambda *w: sum(r["listed"] == "yes" and all(r[k] == v for k, v in w) for r in out)  # noqa: E731
    print(f"within {NEAR:.0f} arcsec of a listed component: {n(('kind', '185'))} of the 185, {n(('kind', '185'), ('passes', 'yes'))} of the {len(passing)} passing;",
          f"control: {n(('kind', 'known SIMBAD double'))} of {len(known)} known SIMBAD doubles (the others are in the Washington catalogue only)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
