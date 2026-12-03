"""DR4EA1 phase A: the star lists (no network, no velocity column, no proper-motion difference).

Frozen criteria FROZEN_CRITERIA.md section 0 item 2, draft sections 1.3 and 2.1; definitions filled before any epoch row
is read are in DEPARTURES.md (D-EA1-01).

  A1  the 14,832 components of the 250 pc catalogue (two id columns read, usecols by name)
  A3  field of section 1.3 in the 12-02 base extract (stage_A.npz): 25 <= 1000/parallax < 250 pc, |b| > 15 deg,
      RUWE < 1.4 and ipd_frac_multi_peak <= 2 by itself, not a component of any cut-6 candidate pair at any distance
      (stage_F pairs passing the builder's cuts 1, 2, 4, 5 and 6, the distance cut 3 left out); the field sorted by
      source_id, permuted by default_rng(20261206).permutation; the first 20,000 in that order are the sample and the
      fetch order (owner decision 2026-12-03f; was 200,000); the injection subset = 5,000 of the 20,000 (sorted by
      source_id) by default_rng(20261207).permutation(20000)[:5000] (was 50,000 of 200,000)
  A2  positive controls P1-P4 (draft 2.1): P1 nss_acceleration_astro, P2 nss_two_body_orbit astrometric with P < 5 yr
      (both from ea1a_nss_ids.py, bulk), both in the sample's G and distance range (G < 17, 25-250 pc, |b| > 15);
      P3 components of DR4HC1 H4's 560 pairs (NSS-off rung minus the catalogue, id columns only); P4 stars with DR4PMA1
      S > 3 that are field stars (section 1.3 field, whole field) or catalogue components; the union capped at 20,000
      by default_rng(20261209).permutation of the sorted union, which is also the fetch order

    python3 -B ea1a_samples.py base        # A1, A3, injection, P3, P4  -> samples_base.npz
    python3 -B ea1a_samples.py controls    # needs nss_p1p2.npz -> samples_controls.npz (capped union, fetch order)
"""
import sys
sys.dont_write_bytecode = True
import hashlib, json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
REL = REPO / "dr4_push_2026_11_05" / "DP3_release_day" / "release_2026_12_02"
CAT = REL / "wide_binaries_dr4.csv"
RUNG = REL / "nss_off_rung_dr4.csv"
EXT = REPO / "real_research" / "data" / "widebinaries" / "dr4_extract"
PMA1 = REPO / "real_research" / "data" / "widebinaries" / "dr4_extract_bulk" / "pma1" / "pma1_stars.npz"
DATA = REPO / "real_research" / "data" / "widebinaries" / "dr4ea1"
SEED_FIELD, SEED_INJ, SEED_CTRL = 20261206, 20261207, 20261209
N_FIELD, N_INJ, N_CTRL = 20_000, 5_000, 20_000   # owner decision 2026-12-03f (was 200,000 / 50,000)
N_CTRL_NEW = 5_000   # owner decision 2026-12-03g: controls = first 5,000 of the frozen 20,000 order + every P3 star in it


def h(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=np.int64)).tobytes()).hexdigest()


def id_pairs(path):
    import pandas as pd
    t = pd.read_csv(path, usecols=["source_id1", "source_id2"], dtype="int64")   # id columns only
    return t["source_id1"].to_numpy(), t["source_id2"].to_numpy()


def load_base():
    S = np.load(EXT / "stage_A.npz")
    keep = ("source_id", "parallax", "parallax_error", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "b",
            "ra", "dec")
    S = {k: S[k] for k in keep}
    return S


def cut6_components(S):
    """Stage-F candidate pairs passing the builder's cuts 1, 2, 4, 5, 6 (cut 3, d < 250, left out: any distance).
    Formulas copied from build_catalog.frozen_cuts; no proper motion is used."""
    F = np.load(EXT / "stage_F.npz")
    a, b, th = F["a"], F["b"], F["th"]
    p1, p2 = S["parallax"][a], S["parallax"][b]
    e1, e2 = S["parallax_error"][a], S["parallax_error"][b]
    d1, d2 = 1000 / p1, 1000 / p2
    sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
    sep_au = 1000 / p1 * th
    g1, g2 = S["phot_g_mean_mag"][a], S["phot_g_mean_mag"][b]
    m = (np.abs(S["b"][a]) > 15) & (g1 < 17) & (g2 < 17) & (p1 / e1 >= 40) & (p2 / e2 >= 40) \
        & (np.abs(d1 - d2) < np.minimum(4 * sd, 8)) & (sep_au > 2000) & (sep_au < 30000)
    comp = np.unique(np.concatenate([S["source_id"][a[m]], S["source_id"][b[m]]]))
    return comp, int(m.sum()), int(len(a))


def field_mask(S, excl):
    d = 1000 / S["parallax"]
    return ((d >= 25) & (d < 250) & (np.abs(S["b"]) > 15) & (S["ruwe"] < 1.4) & (S["ipd_frac_multi_peak"] <= 2)
            & ~np.isin(S["source_id"], excl))


def base():
    S = load_base()
    excl, n_pairs6, n_F = cut6_components(S)                     # stage_F indices refer to stage_A's own row order
    o = np.argsort(S["source_id"]); S = {k: v[o] for k, v in S.items()}
    c1, c2 = id_pairs(CAT)
    cat = np.unique(np.concatenate([c1, c2]))
    fm = field_mask(S, excl)
    field_all = S["source_id"][fm]                               # sorted by source_id
    perm = np.random.default_rng(SEED_FIELD).permutation(len(field_all))
    # owner decision 2026-12-03i: keep only G < 17 (the pairs' magnitude range), same frozen order, first N_FIELD
    g_field = np.asarray(S["phot_g_mean_mag"][fm], float)
    perm = perm[g_field[perm] < 17]
    field_order = field_all[perm[:N_FIELD]]                      # the sample, in fetch order
    field_sorted = np.sort(field_order)
    inj = np.sort(field_sorted[np.random.default_rng(SEED_INJ).permutation(N_FIELD)[:N_INJ]])
    # P3: H4 pairs = NSS-off rung pairs not in the catalogue
    r1, r2 = id_pairs(RUNG)
    catkeys = set(zip(c1.tolist(), c2.tolist()))
    ex = np.array([(x, y) not in catkeys for x, y in zip(r1.tolist(), r2.tolist())])
    p3 = np.unique(np.concatenate([r1[ex], r2[ex]]))
    # P4: DR4PMA1 S > 3, field (whole section 1.3 field) or catalogue
    P = np.load(PMA1)
    pid, pS = P["source_id"], P["S"]
    s3 = pid[np.isfinite(pS) & (pS > 3)]
    p4 = np.unique(np.concatenate([np.intersect1d(s3, field_all), np.intersect1d(s3, cat)]))
    # sample range for P1 / P2 (G < 17, 25-250 pc, |b| > 15), any RUWE
    d = 1000 / S["parallax"]
    rng_ok = (d >= 25) & (d < 250) & (np.abs(S["b"]) > 15) & (S["phot_g_mean_mag"] < 17)
    in_range = S["source_id"][rng_ok]
    out = dict(cat=cat, field_all_n=np.array([len(field_all)]), field_order=field_order, field_sorted=field_sorted,
               inj=inj, p3=p3, p4=p4, p4_field=np.intersect1d(s3, field_all), p4_cat=np.intersect1d(s3, cat),
               cut6_excl=excl, in_range=in_range)
    DATA.mkdir(parents=True, exist_ok=True)
    np.savez(DATA / "samples_base.npz", **out)
    G = S["phot_g_mean_mag"]
    summ = {"n_extract": int(len(S["source_id"])), "n_stageF_pairs": n_F, "n_cut6_pairs_any_distance": n_pairs6,
            "n_cut6_components": int(len(excl)), "n_field_all": int(len(field_all)), "n_field_sample": int(len(field_order)),
            "n_field_sample_G_lt_17": int(np.sum(np.isin(S["source_id"], field_order) & (G < 17))),
            "n_inj": int(len(inj)), "n_cat": int(len(cat)), "n_cat_in_extract": int(np.isin(cat, S["source_id"]).sum()),
            "n_p3_pairs": int(ex.sum()), "n_p3": int(len(p3)), "n_p4": int(len(p4)),
            "n_p4_field": int(len(out["p4_field"])), "n_p4_cat": int(len(out["p4_cat"])), "n_in_range_G17": int(len(in_range)),
            "sha256": {k: h(v) for k, v in out.items() if k not in ("field_all_n",)},
            "seeds": {"field": SEED_FIELD, "inj": SEED_INJ, "ctrl": SEED_CTRL}}
    (HERE / "samples_base_summary.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps({k: v for k, v in summ.items() if k != "sha256"}, indent=1))


def controls():
    B = np.load(DATA / "samples_base.npz")
    N = np.load(DATA / "nss_p1p2.npz")
    p1 = np.intersect1d(N["p1"], B["in_range"])
    p2 = np.intersect1d(N["p2"], B["in_range"])
    U = np.unique(np.concatenate([p1, p2, B["p3"], B["p4"]]))
    order = U[np.random.default_rng(SEED_CTRL).permutation(len(U))]
    capped = order[:N_CTRL] if len(U) > N_CTRL else order
    # owner decision 2026-12-03g: cap at the first 5,000 of the same order, keeping every P3 star of the approved 20,000
    # (P3, the components of pairs removed by cut 12, is the rarest control: 33 of its 142 fall in the first 5,000)
    keep_p3 = capped[N_CTRL_NEW:][np.isin(capped[N_CTRL_NEW:], B["p3"])]
    capped = np.concatenate([capped[:N_CTRL_NEW], keep_p3])
    out = dict(p1=p1, p2=p2, p3=B["p3"], p4=B["p4"], union=U, ctrl_order=capped)
    np.savez(DATA / "samples_controls.npz", **out)
    summ = {"n_p1_all_dr4": int(len(N["p1"])), "n_p2_all_dr4": int(len(N["p2"])), "n_p1": int(len(p1)), "n_p2": int(len(p2)),
            "n_p3": int(len(B["p3"])), "n_p4": int(len(B["p4"])), "n_union": int(len(U)), "n_ctrl": int(len(capped)),
            "n_ctrl_p1": int(np.isin(capped, p1).sum()), "n_ctrl_p2": int(np.isin(capped, p2).sum()),
            "n_ctrl_p3": int(np.isin(capped, B["p3"]).sum()), "n_ctrl_p4": int(np.isin(capped, B["p4"]).sum()),
            "n_ctrl_in_cat": int(np.isin(capped, B["cat"]).sum()), "n_ctrl_in_field_sample": int(np.isin(capped, B["field_sorted"]).sum()),
            "sha256": {k: h(v) for k, v in out.items()}}
    (HERE / "samples_controls_summary.json").write_text(json.dumps(summ, indent=1))
    print(json.dumps({k: v for k, v in summ.items() if k != "sha256"}, indent=1))


if __name__ == "__main__":
    {"base": base, "controls": controls}[sys.argv[1]]()
