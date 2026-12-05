#!/usr/bin/env python3
"""DR4TS2 inventory: non-velocity columns only (no proper motion, no v_perp, no vtilde is read or formed).
Counts what each test S1-S6 needs: pairs per pool, mass ratio, height |Z|, Galactocentric R lever arm, white-dwarf-like
members, and the internal acceleration of the RPC1 resolved pairs.
  caffeinate -i nice -n 17 python3 -I -B ts2_inventory.py
POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CAT = {"U": os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract_bulk/sx1/sx1_sample_U.csv"),
       "V": os.path.join(ROOT, "_external_data/dr4pz1_inputs/asx1_sample_V_copy.csv")}
EXT = {"U": os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract"),
       "V": os.path.join(ROOT, "real_research/data/widebinaries/dr4cs1_shell/side/real_research/data/widebinaries/dr4_extract")}
RPC = os.path.join(ROOT, "closure_2026_12_02/RPC1_resolved_pair_newtonian_control/data/rpc1_dr4_pairs.fits")
NONVEL = ("sep_kAU", "M1_msun", "M2_msun", "d_pc", "l_gal", "b_gal", "R_chance", "ruwe_max")
G, MSUN, AU = 6.674e-11, 1.989e30, 1.496e11
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
R0_PC, ZSUN_PC = 8122.0, 20.8
HDR = ("POST HOC, information only. Registered Gaia DR4 wide-binary label UNDECIDED on both footings. kappa = 1/2 and 5.41 "
       "FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
out, lines = {}, []


def P(s=""):
    print(s, flush=True); lines.append(s)


def read(path):
    rows = list(csv.DictReader(open(path)))
    cols = {k: np.array([float(r[k]) for r in rows]) for k in NONVEL}
    cols["sid1"] = np.array([int(r["source_id1"]) for r in rows]); cols["sid2"] = np.array([int(r["source_id2"]) for r in rows])
    return cols


def gc(l, b, d):
    lr, br = np.radians(l), np.radians(b)
    x = R0_PC - d * np.cos(br) * np.cos(lr)
    y = d * np.cos(br) * np.sin(lr)
    return np.hypot(x, y), d * np.sin(br) + ZSUN_PC


P("DR4TS2 inventory (non-velocity columns only). " + HDR)
for t in ("U", "V"):
    c = read(CAT[t])
    s = c["sep_kAU"]
    wide, close = (s >= 2) & (s < 30), (s >= 0.3) & (s < 2)
    q = np.minimum(c["M1_msun"], c["M2_msun"]) / np.maximum(c["M1_msun"], c["M2_msun"])
    R, Z = gc(c["l_gal"], c["b_gal"], c["d_pc"])
    Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
    gN = G * Mt / (s * 1e3 * AU) ** 2
    o = dict(n=int(len(s)), n_wide=int(wide.sum()), n_close=int(close.sum()),
             q_terciles_wide=[float(x) for x in np.quantile(q[wide], [1 / 3, 2 / 3])],
             q_median_wide=float(np.median(q[wide])),
             absZ_median_wide=float(np.median(np.abs(Z[wide]))), absZ_p90_wide=float(np.quantile(np.abs(Z[wide]), 0.9)),
             R_range_wide=[float(R[wide].min()), float(R[wide].max())],
             R_median_wide=float(np.median(R[wide])),
             R0_over_R_halves=[float(np.mean(R0_PC / R[wide & (R < np.median(R[wide]))])),
                               float(np.mean(R0_PC / R[wide & (R >= np.median(R[wide]))]))],
             gN_over_a0_wide_median={f: float(np.median(gN[wide]) / a) for f, a in A0.items()})
    # white-dwarf-like members: absolute G against BP-RP from stage_A (approximate locus, information only)
    S = np.load(os.path.join(EXT[t], "stage_A.npz"))
    sid = S["source_id"]; oo = np.argsort(sid)
    wd = np.zeros(len(s), bool); wd_any = 0
    for k in ("sid1", "sid2"):
        j = oo[np.searchsorted(sid[oo], c[k])]
        assert np.all(sid[j] == c[k])
        gm = np.asarray(S["phot_g_mean_mag"][j], float); br = np.asarray(S["bp_rp"][j], float); pl = np.asarray(S["parallax"][j], float)
        MG = gm + 5 * np.log10(pl / 100.0)
        w = np.isfinite(br) & (MG > 3.25 * br + 9.625)
        wd |= w
    # white-dwarf-like stars anywhere in the extract within the sample's distance window (information: the parent pool)
    pl_all = np.asarray(S["parallax"], float); pe_all = np.asarray(S["parallax_error"], float); br_all = np.asarray(S["bp_rp"], float); g_all = np.asarray(S["phot_g_mean_mag"], float)
    with np.errstate(invalid="ignore", divide="ignore"):
        MG_all = g_all + 5 * np.log10(pl_all / 100.0)
        wd_any = int(np.sum(np.isfinite(br_all) & (pl_all > 0) & (pl_all / pe_all >= 10) & (MG_all > 3.25 * br_all + 9.625)))
        wd_any40 = int(np.sum(np.isfinite(br_all) & (pl_all > 0) & (pl_all / pe_all >= 40) & (MG_all > 3.25 * br_all + 9.625)))
    del S, sid, oo, pl_all, pe_all, br_all, g_all, MG_all
    o.update(wd_members_pairs=int(wd.sum()), wd_members_wide=int((wd & wide).sum()), wd_like_stars_in_extract_plx_snr10=wd_any, wd_like_stars_in_extract_plx_snr40=wd_any40)
    out[t] = o
    P(f"[{t}] {json.dumps(o)}")

# RPC1 resolved pairs: internal Newtonian acceleration from non-velocity columns (separation_au, G magnitudes, parallax)
from astropy.io import fits  # noqa: E402
sys.path.insert(0, os.path.join(ROOT, "prep_2026/gaia_dr4_prep"))
import wide_binary_pipeline as wbp  # noqa: E402  (read-only: mass_of_MG)
sys.path.pop(0)
h = fits.open(RPC)[1].data
pl = np.asarray(h["parallax"], float); sau = np.asarray(h["separation_au"], float)
ok = np.isfinite(pl) & (pl > 0) & np.isfinite(sau) & (sau > 0)
MG1 = np.asarray(h["g_mag1"], float) + 5 * np.log10(pl / 100.0); MG2 = np.asarray(h["g_mag2"], float) + 5 * np.log10(pl / 100.0)
Mt = (wbp.mass_of_MG(MG1) + np.where(np.isfinite(MG2), wbp.mass_of_MG(MG2), 0.0)) * MSUN
gN = G * Mt / (sau * AU) ** 2
ok &= np.isfinite(gN)
o = dict(n_rows=int(len(pl)), n_ok=int(ok.sum()), sep_au_quantiles=[float(x) for x in np.quantile(sau[ok], [0.05, 0.5, 0.95])],
         gN_over_a0_quantiles={f: [float(x) for x in np.quantile(gN[ok] / a, [0.05, 0.5, 0.95])] for f, a in A0.items()},
         columns=list(h.columns.names))
out["RPC1"] = o
P(f"[RPC1 resolved pairs] {json.dumps(o)}")
json.dump(out, open(os.path.join(HERE, "ts2_inventory.json"), "w"), indent=1)
open(os.path.join(HERE, "ts2_inventory.out"), "w").write("\n".join(lines) + "\n")
