#!/usr/bin/env python3
"""DR4CS1: identify the one source DP10 calls unexplained (owner 2026-12-03, "Identify it; else drop its pair").
Reads only positions, ids, parallaxes and the cone geometry (no proper motion, no velocity). Prints, for every DP10
"main" miss: the pair, the component, the angular distance against the cone radius, whether the cone file (W3 output)
holds any entry near it, the source's own stage-A row (parallax, G), and the source_id layout bits.
Run from the repository root: python3 -B closure_2026_12_03/DR4CS1_shell_250_500pc/fetch_build/dp10_identify.py
kappa = 1/2 FITTED; adopts nothing."""
import sys, json
sys.dont_write_bytecode = True
from pathlib import Path
import numpy as np

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "prep_2026" / "gaia_dr4_prep" / "dr4_ready_1"))
sys.path.insert(0, str(REPO / "dr4_push_2026_11_05" / "DP10_cone_missing_check"))
import dr4_archive_fetch as F
import q1_pilot_ranges as Q1
from b1_check import classify
from astropy.table import Table

L = REPO / "real_research/data/widebinaries/dr4cs1_shell"
SEXT = L / "side/real_research/data/widebinaries/dr4_extract"
spec, _ = F.load_spec("dr4_all_source")
P = F.plan_pairs(str(SEXT / "stage_A.npz"), str(L / "candidates_cs1_shell.csv"), spec)
loc = Q1.local_in_cones(P)
E = Table.read(str(L / "w3/q1_cs1_shell_neighbours.fits"))
have = set(zip(np.asarray(E["pair_id"], np.int64).tolist(), np.asarray(E["comp"], np.int64).tolist(),
               np.asarray(E["source_id"], np.int64).tolist()))
miss = [x for x in loc if x not in have]
sids = np.array([m[2] for m in miss], np.int64)
main = [m for m, c in zip(miss, classify(sids)) if c == "main"]
A = P["A"]
asid = np.asarray(A["source_id"], np.int64)
order = np.argsort(asid)
out = []
for pid, comp, sid in main:
    k = int(np.where(np.asarray(P["pick"]) == pid)[0][0])
    vc = P["va"][k] if comp == 0 else P["vb"][k]
    j = order[np.searchsorted(asid[order], sid)]
    ra, dec = float(A["ra"][j]), float(A["dec"][j])
    v = np.array([np.cos(np.radians(dec)) * np.cos(np.radians(ra)), np.cos(np.radians(dec)) * np.sin(np.radians(ra)),
                  np.sin(np.radians(dec))])
    sep_arcsec = float(np.degrees(2 * np.arcsin(np.linalg.norm(v - np.asarray(vc)) / 2)) * 3600)
    in_file_pair = int(np.sum((np.asarray(E["pair_id"]) == pid) & (np.asarray(E["comp"]) == comp)))
    in_file_any = int(np.sum(np.asarray(E["source_id"], np.int64) == sid))
    row = {c: (float(A[c][j]) if np.issubdtype(np.asarray(A[c]).dtype, np.number) else str(A[c][j]))
           for c in A.keys() if c in ("parallax", "parallax_error", "phot_g_mean_mag", "ruwe", "ra", "dec")}
    out.append(dict(pair_id=pid, comp=comp, source_id=sid, sep_arcsec=sep_arcsec, cone_radius_arcsec=float(P["R"][k]),
                    sep_over_radius=sep_arcsec / float(P["R"][k]), cone_entries_for_this_pair_comp=in_file_pair,
                    source_in_cone_file_for_any_pair=in_file_any, comp_bits=int(sid & 127), code_bits=int((sid >> 32) & 7),
                    stage_a_row=row))
res = dict(n_in_cone_entries=len(loc), n_missing=len(miss), n_main=len(main), main=out)
(Path(__file__).parent / "dp10_identify.json").write_text(json.dumps(res, indent=1) + "\n")
print(json.dumps(res, indent=1))
