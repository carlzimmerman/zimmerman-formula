#!/usr/bin/env python3
"""DR4WBA stand-in 2 (DR3 stand-in, not a DR4 result).

Question: stage D's triple cleaning (build_catalog.remove_triples) uses only stars that are in the base extract.  On DR4
about 3 million NSS-pipeline sources (all JerkColour, OrbitalPoorlyConstrained, AstroSpectroSB2) have NULL parallax in
gaia_source, so the frozen WHERE (parallax > 3.5) drops them from the base, and they can no longer act as the third
star that removes a pair in stage D.  As a stand-in, take the DR3 stars with an ASTROMETRIC non-single-star flag
(non_single_star & 1) and ask: how many stage-C candidate pairs that do NOT involve such a star are removed by
remove_triples on DR3, but would survive if those stars were absent from the base?

The remove_triples rule is re-implemented here (same logic: a pair is removed if either member appears in more than one
pair); build_catalog.py is NOT imported (it is a module of the chain).  Sockets are disabled.  Inputs on disk only:
  real_research/data/widebinaries/dr3_extract/stage_A.npz  (non_single_star, parallax, phot_g_mean_mag, b)
  real_research/data/widebinaries/dr3_extract/stage_C.npz  (a, b, th: stage-C candidate pairs, row indices into stage A)
The proxy cuts below (|b| > 15, both G < 17, both parallax > 4, 2 < s < 30 kAU at the primary's parallax) only describe
where the rescued pairs sit; they are not the frozen cut flow.  The DR3 astrometric-NSS set is far smaller than DR4's
(DR3 published about 0.4 million astrometric NSS solutions; DR4 about 3.5 million in the NULL-parallax group alone),
so this undercounts what DR4 would do.
"""
import socket
def _blocked(*a, **k):
    raise RuntimeError("network disabled in this script")
socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _blocked

import json, sys
from pathlib import Path
import numpy as np

REPO = Path(__file__).resolve().parents[2]
EXT = REPO / "real_research/data/widebinaries/dr3_extract"
A = np.load(EXT / "stage_A.npz")
nss = A["non_single_star"].astype(int)
plx = A["parallax"]; G = A["phot_g_mean_mag"]; bgal = A["b"]
C = np.load(EXT / "stage_C.npz")
a, b, th = C["a"], C["b"], C["th"]

def multi_mask(a, b):
    ids = np.concatenate([a, b])
    v, c = np.unique(ids, return_counts=True)
    multi = v[c > 1]
    return np.isin(a, multi) | np.isin(b, multi)          # True = removed as a triple

astro = (nss & 1) > 0
pair_has_astro = astro[a] | astro[b]
removed_full = multi_mask(a, b)                          # DR3 as run
keep = ~pair_has_astro                                   # base without the astrometric-NSS stars
removed_wo = np.zeros(len(a), bool)
removed_wo[keep] = multi_mask(a[keep], b[keep])
rescued = keep & removed_full & ~removed_wo              # removed on DR3 only because of an astrometric-NSS star
sep_au = 1000.0 / plx[a] * th
proxy = (np.abs(bgal[a]) > 15) & (G[a] < 17) & (G[b] < 17) & (plx[a] > 4) & (plx[b] > 4) & (sep_au > 2000) & (sep_au < 30000)
out = {"label": "DR3 stand-in, not a DR4 result",
       "base_rows": int(len(nss)), "base_rows_with_astrometric_nss_flag": int(astro.sum()),
       "frac_base_astrometric_nss": float(astro.mean()),
       "frac_astrometric_nss_among_G_lt_17_plx_gt_4": float(astro[(G < 17) & (plx > 4)].mean()),
       "stage_C_pairs": int(len(a)), "stage_C_pairs_with_an_astrometric_nss_member": int(pair_has_astro.sum()),
       "stage_C_pairs_removed_by_remove_triples_on_DR3": int(removed_full.sum()),
       "pairs_without_nss_member_removed_only_because_of_an_astrometric_nss_star": int(rescued.sum()),
       "of_those_inside_the_proxy_cuts": int((rescued & proxy).sum()),
       "proxy_cut_pairs_without_nss_member_surviving_remove_triples_on_DR3": int((keep & ~removed_full & proxy).sum())}
json.dump(out, sys.stdout, indent=1)
print()
