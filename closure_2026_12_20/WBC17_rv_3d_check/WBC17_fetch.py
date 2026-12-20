#!/usr/bin/env python3
"""Fetch Gaia DR4 radial velocities and positions for every companion and host of WBC14 v1.1 (262) and WBC16 (98).
Ids are read as strings (19-digit Gaia ids are never passed through float).  Output: WBC17_gaia_rv.csv"""
import io
import sys
import time
import urllib.parse
import urllib.request

import pandas as pd

L14 = "../../closure_2026_12_18/WBC14_wbc13_verification/WBC14_new_v1_1.csv"
L16 = "../../closure_2026_12_18/WBC16_wbc15_verification/WBC16_new.csv"
COLS = ("source_id, ra, dec, phot_g_mean_mag, radial_velocity, radial_velocity_error, rv_nb_transits, rv_renormalised_gof, "
        "rv_assumed_sb2, rv_invalid_reason, has_systemic_rv, radial_velocity_origin, teff")
URL = "https://gea.esac.esa.int/tap-server/tap/sync"


def tap(q):
    data = urllib.parse.urlencode(dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q)).encode()
    for k in range(5):
        try:
            return urllib.request.urlopen(urllib.request.Request(URL, data), timeout=300).read().decode()
        except Exception as e:  # noqa: BLE001
            print("retry", k, e, file=sys.stderr); time.sleep(20)
    raise SystemExit("TAP failed")


ids = set()
a = pd.read_csv(L14, dtype=str); b = pd.read_csv(L16, dtype=str)
for d, cols in ((a, ("third_sid", "sid_A", "sid_B")), (b, ("third_sid", "sid_A"))):
    for c in cols:
        ids |= set(d[c].dropna())
ids = sorted(i for i in ids if i.isdigit() and i != "0")
print(len(ids), "ids")
out = []
for k in range(0, len(ids), 250):
    q = f"SELECT {COLS} FROM gaiadr4.gaia_source WHERE source_id IN ({','.join(ids[k:k + 250])})"
    out.append(pd.read_csv(io.StringIO(tap(q)), dtype={"source_id": str}))
R = pd.concat(out)
print("matched", len(R), "of", len(ids))
R.to_csv("WBC17_gaia_rv.csv", index=False)
