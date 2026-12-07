"""Label-blind breakdown of DR4RVV1's per-star FAIL rules by G_RVS bin (asked by the coordinating chat, for a revised veto
DR4RVV2 to be registered). Uses DR4RVV1's own code: rvv1_lib.star_test with the committed calibration (calibration.json,
origin 3d86dc2ad4), the scorer's G_RVS estimate (rvv1_lib.grvs_est) for the bins, and the scorer's C2 clean set (evaluable,
not in nss_multiplicity, RUWE below the lowest third). No pair label is formed and no pair velocity or wide-binary
statistic is read; per star only the epoch RVs (already read by --calibrate and --counts) and non-velocity columns.

Rules as the scorer applies them, counted separately (a star failing several counts under each):
  scatter_majority  >= 50 % of all its transits invalid with bit 9 (FAILS at once; the other lines are not evaluated)
  chi2              constancy line (l1);  trend  linear trend (l2);  range  range line (l3);  double  DOUBLE record (dl)
  any               fails any of them;  NE  not evaluable (fewer than 5 valid transits or span under 2 yr)
    python3 -I -B ea1rv_failrules.py      -> ea1rv_failrules.txt / .json in this folder
kappa = 1/2 FITTED; footings never pooled; nothing adopted.
"""
import sys
sys.dont_write_bytecode = True
import json, os
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
RVV1 = REPO / "closure_2026_12_05" / "DR4RVV1_epoch_rv_stability_veto_prereg"
sys.path.insert(0, str(RVV1))
import rvv1_lib as R                                      # noqa: E402
import rvv1_score as SC                                   # noqa: E402

EPOCH_DIR = REPO / "real_research" / "data" / "widebinaries" / "dr4ea1" / "rv" / "epoch_dir"
BINS = [(a, a + 1.0) for a in range(4, 13)] + [(13.0, 13.5), (13.5, 14.0)]
RULES = ("scatter_majority", "chi2", "trend", "range", "double")


def main():
    S = R.load_sample_rv()
    st = S["st"]
    sids = st["source_id"]
    per, srcv, dl, amc = SC.read_epochs(str(EPOCH_DIR), sids)
    cal = json.load(open(RVV1 / "calibration.json"))["bins"]
    f = R.f_of(cal, st["grvs"])
    N = len(sids)
    st_status = np.full(N, "NOROWS", dtype=object)
    flags = {r: np.zeros(N, bool) for r in RULES}
    nvalid = np.zeros(N, int)
    for j, s in enumerate(sids):
        rows = per.get(int(s), [])
        if not rows:
            continue
        a = np.array(rows, float)
        valid = a[:, 3] == 1
        nvalid[j] = int(valid.sum())
        r = R.star_test(a[valid, 0], a[valid, 1], a[valid, 2], f=f[j], double=(int(s) in dl),
                        n_invalid_scatter=int(((~valid) & (a[:, 4] == 1)).sum()), n_all=len(a))
        st_status[j] = r["status"]
        if r.get("why") == "invalid-scatter":
            flags["scatter_majority"][j] = True
        else:
            flags["chi2"][j], flags["trend"][j], flags["range"][j], flags["double"][j] = \
                bool(r["l1"]), bool(r["l2"]), bool(r["l3"]), bool(r["dl"])
    from astropy.io import fits
    L = R.L                                                # the scorer's own module (path of the NSS id list)
    mult = np.asarray(fits.open(os.path.join(L.EXT, "nss_ids", "nss_multiplicity_ids.fits"))[1].data["source_id"], np.int64)
    inm = np.isin(sids, mult)
    ru = st["ruwe"]
    has = st_status != "NOROWS"
    ev = has & (st_status != "NE")
    clean = ev & ~inm & (ru < np.quantile(ru, 1 / 3))
    g = st["grvs"]
    out = {"note": __doc__.split("\n\n")[0], "bins": []}
    lines = ["# " + out["note"].replace("\n", "\n# "),
             "set     G_RVS        stars  NE  evaluable  " + "  ".join(f"{r:>16s}" for r in RULES) + "      any  med_valid_transits"]
    for name, base in (("all", has), ("C2clean", clean)):
        for lo, hi in BINS:
            m = base & (g >= lo) & (g < hi)
            e = m & (st_status != "NE")
            row = dict(set=name, grvs=[lo, hi], stars=int(m.sum()), NE=int((m & (st_status == "NE")).sum()),
                       evaluable=int(e.sum()), **{r: int((e & flags[r]).sum()) for r in RULES},
                       any=int((e & (st_status == "FAIL")).sum()),
                       median_valid_transits=float(np.median(nvalid[m])) if m.any() else None)
            out["bins"].append(row)
            lines.append(f"{name:7s} {lo:4.1f}-{hi:4.1f}  {row['stars']:6d} {row['NE']:4d}  {row['evaluable']:9d}  "
                         + "  ".join(f"{row[r]:16d}" for r in RULES)
                         + f"  {row['any']:7d}  {row['median_valid_transits'] if row['median_valid_transits'] is not None else '-'}")
    out["totals"] = dict(stars_in_sample=int(N), with_epoch_rows=int(has.sum()), evaluable=int(ev.sum()),
                         fail=int((st_status == "FAIL").sum()), clean=int(clean.sum()),
                         clean_fail=int((clean & (st_status == "FAIL")).sum()),
                         outside_bins=int((has & ((g < 4) | (g >= 14))).sum()))
    lines.append("totals: " + json.dumps(out["totals"]))
    (HERE / "ea1rv_failrules.json").write_text(json.dumps(out, indent=1) + "\n")
    (HERE / "ea1rv_failrules.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines[1:]))


if __name__ == "__main__":
    main()
