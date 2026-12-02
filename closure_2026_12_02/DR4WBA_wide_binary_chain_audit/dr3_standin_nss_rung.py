#!/usr/bin/env python3
"""DR4WBA stand-in 1 (DR3 stand-in, not a DR4 result).

Question: which pairs of the DR3 NSS-off rung (cut 12 off) carry a star with a DR3 ASTROMETRIC non-single-star
solution?  On DR4, ESA's data model says gaia_source.ruwe is NULL whenever the star's astrometry was taken from
nss_two_body_orbit / nss_vim_fl / nss_multiple_orbits / non-Jerk nss_acceleration_astro, and parallax is NULL for the
Jerk solutions, so such stars cannot pass cut 7 (or the base WHERE) and cannot be in the DR4 rung.

Reads only files already on disk (no chain module is imported, sockets are disabled):
  real_research/data/widebinaries/dr3_extract/stage_A.npz   (source_id, non_single_star, ruwe)
  dr4_push_2026_11_05/DP1_nss_off_rung/nss_off_rung_dr3.csv (the DR3 rung, 6,282 pairs)
  real_research/data/widebinaries/dr3_extract/wide_binaries_dr3.csv (the DR3 primary, 6,210 pairs)
DR3 non_single_star bits: 1 = astrometric, 2 = spectroscopic, 4 = eclipsing.
"""
import socket
def _blocked(*a, **k):
    raise RuntimeError("network disabled in this script")
socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _blocked

import csv, json, sys
from pathlib import Path
import numpy as np

REPO = Path(__file__).resolve().parents[2]
z = np.load(REPO / "real_research/data/widebinaries/dr3_extract/stage_A.npz")
sid = z["source_id"]; nss = z["non_single_star"].astype(int)
o = np.argsort(sid); sid_s = sid[o]; nss_s = nss[o]

def flags(ids):
    p = np.searchsorted(sid_s, ids)
    assert np.all(sid_s[p] == ids)
    return nss_s[p]

def read(path):
    r = list(csv.DictReader(open(path)))
    return (np.array([int(x["source_id1"]) for x in r], np.int64), np.array([int(x["source_id2"]) for x in r], np.int64))

out = {"label": "DR3 stand-in, not a DR4 result"}
for name, path in (("nss_off_rung_dr3", REPO / "dr4_push_2026_11_05/DP1_nss_off_rung/nss_off_rung_dr3.csv"),
                   ("primary_dr3", REPO / "real_research/data/widebinaries/dr3_extract/wide_binaries_dr3.csv")):
    a, b = read(path)
    fa, fb = flags(a), flags(b)
    any_nss = (fa > 0) | (fb > 0)
    astro = ((fa & 1) > 0) | ((fb & 1) > 0)
    spec_ecl_only = any_nss & ~astro
    out[name] = dict(n_pairs=int(len(a)), pairs_with_any_nss_flag=int(any_nss.sum()),
                     pairs_with_an_astrometric_nss_star=int(astro.sum()),
                     pairs_with_only_spectroscopic_or_eclipsing_nss=int(spec_ecl_only.sum()),
                     stars_with_bit1=int(((fa & 1) > 0).sum() + ((fb & 1) > 0).sum()),
                     stars_with_bit2=int(((fa & 2) > 0).sum() + ((fb & 2) > 0).sum()),
                     stars_with_bit4=int(((fa & 4) > 0).sum() + ((fb & 4) > 0).sum()))
json.dump(out, sys.stdout, indent=1)
print()
