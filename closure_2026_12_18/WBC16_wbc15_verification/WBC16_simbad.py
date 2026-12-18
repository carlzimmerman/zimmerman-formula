#!/usr/bin/env python3
"""WBC16 section 4: SIMBAD 3" cone around C at J2000 (CfA SIMBAD TAP mirror).

Records main id, object type, number of references and all identifiers of every object found.
CATALOGUED_SIMBAD if any identifier is a double-star designation (SIMBAD "** ...", "WDS J...", "CCDM J...").
A star whose query fails after 8 tries is SIMBAD_PENDING.  Resumable: rows already in OUT are kept.

Usage: python3 WBC16_simbad.py WBC16_targets.csv WBC16_simbad.csv
"""
import io
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

TAP = "https://simbad.cfa.harvard.edu/simbad/sim-tap/sync"
DT = 2000.0 - 2017.5
DOUBLE = ("** ", "WDS J", "CCDM J")


def query(ra, dec):
    q = ("SELECT b.main_id,b.otype,b.nbref,i.ids FROM basic b JOIN ids i ON i.oidref=b.oid "
         f"WHERE CONTAINS(POINT('ICRS',b.ra,b.dec),CIRCLE('ICRS',{ra:.7f},{dec:.7f},{3.0 / 3600:.7f}))=1")
    for attempt in range(8):
        r = subprocess.run(["curl", "-s", "-m", "120", "-X", "POST", TAP, "--data-urlencode", "REQUEST=doQuery",
                            "--data-urlencode", "LANG=ADQL", "--data-urlencode", "FORMAT=csv", "--data-urlencode", "QUERY=" + q],
                           capture_output=True, text=True).stdout
        if r.startswith("main_id"):
            return pd.read_csv(io.StringIO(r))
        time.sleep(5 * (attempt + 1))
    return None


def main():
    T = pd.read_csv(sys.argv[1], dtype={"third_sid": np.int64})
    out = Path(sys.argv[2])
    done = pd.read_csv(out, dtype={"third_sid": np.int64}) if out.exists() else pd.DataFrame(columns=["third_sid", "status"])
    done = done[done.status != "SIMBAD_PENDING"]
    rows = done.to_dict("records")
    have = set(done.third_sid)
    for t in T.itertuples():
        if t.third_sid in have:
            continue
        d = t.dec + t.pmdec * DT / 3.6e6
        r = t.ra + t.pmra * DT / 3.6e6 / np.cos(np.radians(t.dec))
        R = query(r, d)
        row = dict(third_sid=t.third_sid)
        if R is None:
            row["status"] = "SIMBAD_PENDING"
        elif len(R) == 0:
            row.update(status="NO_ENTRY", n_obj=0)
        else:
            ids = "|".join(R.ids.astype(str))
            dbl = [x for x in ids.split("|") if x.startswith(DOUBLE)]
            row.update(status="CATALOGUED_SIMBAD" if dbl else "ENTRY_NOT_DOUBLE", n_obj=len(R),
                       main_id="; ".join(R.main_id.astype(str)), otype="; ".join(R.otype.astype(str)),
                       nbref=int(R.nbref.max()), double_ids="; ".join(dbl), ids=ids[:400])
        rows.append(row)
        print(row["third_sid"], row["status"], row.get("main_id", ""), flush=True)
        pd.DataFrame(rows).to_csv(out, index=False)
        time.sleep(0.3)
    S = pd.DataFrame(rows)
    S.to_csv(out, index=False)
    print(S.status.value_counts().to_string())
    return 0


if __name__ == "__main__":
    sys.exit(main())
