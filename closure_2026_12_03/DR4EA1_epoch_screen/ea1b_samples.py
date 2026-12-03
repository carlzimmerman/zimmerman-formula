"""DR4EA1 phase B: the star lists (no network, no velocity column, no proper-motion difference).

Owner decision 2026-12-03h (GO DR4EA1 PHASE B), frozen criteria section 0 item 2 (phase B field: the section 1.3 field on
the DR4CS1 shell base extract, seed 20261208) with the smaller-field decision 2026-12-03f applied; definitions filled before
any phase B epoch row is read are in DEPARTURES.md (D-EA1-B01).

  B1  the 26,222 components of the DR4CS1 R catalogue (catalogue/wide_binaries_cs1_shell_open.csv, the two id columns
      only, usecols by name), sorted by source_id (also the fetch order)
  B3  the section 1.3 field of the SHELL base extract (side/.../dr4_extract/stage_A.npz): 250 <= 1000/parallax < 500 pc,
      |b| > 15 deg, RUWE < 1.4 and ipd_frac_multi_peak <= 2 by itself, not a component of any cut-6 candidate pair at any
      distance (the shell extract's stage-F pairs passing the builder's cuts 1, 2, 4, 5 and 6, the distance cut 3 left out,
      formulas of ea1a_samples.cut6_components; united with phase A's list from the 12-02 extract); sorted by source_id,
      permuted by default_rng(20261208).permutation; the first 20,000 in that order are the sample and the fetch order;
      no magnitude cut (the frozen text names none, as phase A)
  inj the injection subset: default_rng(20261207).permutation(20000)[:5000] applied to the 20,000 sorted by source_id
      (phase A's rule verbatim, applied to the phase B field)
  Positive controls: phase A's (no new control fetch); P1-P4 results are read from phase A's committed s5_controls.json.

    python3 -B ea1b_samples.py        # -> data/phaseB/samples_phaseB.npz, samples_phaseB_summary.json beside this file
kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import sys
sys.dont_write_bytecode = True
import hashlib, json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
import ea1a_samples as A                                                        # noqa: E402  (read-only: cut6_components, h)

SHELL = REPO / "real_research" / "data" / "widebinaries" / "dr4cs1_shell"
SEXT = SHELL / "side" / "real_research" / "data" / "widebinaries" / "dr4_extract"
SF_DIR = SHELL / "stage_F"
CAT_R = SHELL / "catalogue" / "wide_binaries_cs1_shell_open.csv"
DATA_A = REPO / "real_research" / "data" / "widebinaries" / "dr4ea1"
PHB = DATA_A / "phaseB"
SEED_FIELD_B, SEED_INJ = 20261208, 20261207
N_FIELD, N_INJ = 20_000, 5_000           # owner decisions 2026-12-03h / 12-03f (frozen text: 200,000)
D_LO, D_HI = 250.0, 500.0


def load_shell_base():
    S = np.load(SEXT / "stage_A.npz")
    keep = ("source_id", "parallax", "parallax_error", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "b",
            "ra", "dec")
    return {k: S[k] for k in keep}


def shell_cut6_components(S):
    """ea1a_samples.cut6_components (cuts 1, 2, 4, 5, 6 of build_catalog.frozen_cuts, cut 3 left out) on the shell
    extract's own stage-F pairs; S must be in the extract's row order (stage-F indices refer to it)."""
    old = A.EXT
    try:
        A.EXT = SF_DIR
        return A.cut6_components(S)
    finally:
        A.EXT = old


def field_mask_shell(S, excl):
    with np.errstate(divide="ignore", invalid="ignore"):
        d = 1000 / S["parallax"]
    return ((d >= D_LO) & (d < D_HI) & (np.abs(S["b"]) > 15) & (S["ruwe"] < 1.4) & (S["ipd_frac_multi_peak"] <= 2)
            & ~np.isin(S["source_id"], excl))


def main():
    import pandas as pd
    t = pd.read_csv(CAT_R, usecols=["source_id1", "source_id2"], dtype="int64")          # id columns only
    c1, c2 = t["source_id1"].to_numpy(), t["source_id2"].to_numpy()
    b1 = np.unique(np.concatenate([c1, c2]))
    assert len(b1) == 2 * len(t), f"R components not unique: {len(b1)} of {2 * len(t)}"
    S = load_shell_base()
    excl_shell, n_pairs6, n_F = shell_cut6_components(S)
    excl_a = np.load(DATA_A / "samples_base.npz")["cut6_excl"]                        # phase A's list (12-02 extract)
    excl = np.union1d(excl_shell, excl_a)
    o = np.argsort(S["source_id"]); S = {k: v[o] for k, v in S.items()}
    fm = field_mask_shell(S, excl)
    field_all = S["source_id"][fm]                                                       # sorted by source_id
    perm = np.random.default_rng(SEED_FIELD_B).permutation(len(field_all))
    # owner decision 2026-12-03i: keep only G < 17 (the pairs' magnitude range), same frozen order, first N_FIELD
    g_field = np.asarray(S["phot_g_mean_mag"][fm], float)
    perm = perm[g_field[perm] < 17]
    field_order = field_all[perm[:N_FIELD]]                                              # the sample, in fetch order
    field_sorted = np.sort(field_order)
    inj = np.sort(field_sorted[np.random.default_rng(SEED_INJ).permutation(N_FIELD)[:N_INJ]])
    assert not np.isin(field_order, b1).any(), "a field star is an R component"
    G = S["phot_g_mean_mag"]
    pos = np.searchsorted(S["source_id"], field_order)
    out = dict(cat=b1, field_all_n=np.array([len(field_all)]), field_order=field_order, field_sorted=field_sorted, inj=inj,
               cut6_excl=excl, cut6_excl_shell=excl_shell, r_id1=c1, r_id2=c2)
    PHB.mkdir(parents=True, exist_ok=True)
    np.savez(PHB / "samples_phaseB.npz", **out)
    gf = G[pos]
    summ = {"what": "DR4EA1 phase B star lists (owner decision 2026-12-03h); no velocity column read",
            "catalogue_R": str(CAT_R.relative_to(REPO)), "n_R_pairs": int(len(t)), "n_B1": int(len(b1)),
            "n_shell_extract": int(len(S["source_id"])), "n_stageF_pairs_shell": n_F,
            "n_cut6_pairs_any_distance_shell": n_pairs6, "n_cut6_components_shell": int(len(excl_shell)),
            "n_cut6_components_phaseA": int(len(excl_a)), "n_cut6_components_union": int(len(excl)),
            "n_B1_in_cut6_union": int(np.isin(b1, excl).sum()),
            "n_field_all": int(len(field_all)), "n_B3": int(len(field_order)),
            "n_B3_G_lt_17": int(np.sum(gf < 17)), "n_B3_G_lt_19": int(np.sum(gf < 19)),
            "B3_G_quantiles_10_50_90": [float(x) for x in np.nanquantile(gf, [0.1, 0.5, 0.9])],
            "n_inj": int(len(inj)), "n_inj_G_lt_17": int(np.sum(G[np.searchsorted(S["source_id"], inj)] < 17)),
            "fetch_queues": {"B1": "26,222 R components sorted by source_id", "B3": "field_order (seed 20261208 permutation prefix)"},
            "rules": {"B3": "first 20,000 of default_rng(20261208).permutation(n_field) over the field sorted by source_id",
                      "inj": "default_rng(20261207).permutation(20000)[:5000] applied to the 20,000 sorted by source_id"},
            "sha256": {k: A.h(v) for k, v in out.items() if k != "field_all_n"},
            "seeds": {"field_B": SEED_FIELD_B, "inj": SEED_INJ}}
    (HERE / "samples_phaseB_summary.json").write_text(json.dumps(summ, indent=1) + "\n")
    print(json.dumps({k: v for k, v in summ.items() if k != "sha256"}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
