#!/usr/bin/env python3
"""VET1 ADDITION, OUTSIDE FROZEN_CRITERIA.md (written 2026-12-02 after the frozen rows; post hoc, counts only, no fits).

How many pairs each VET1 veto removes inside four sub-samples named by the post hoc lane DR4HC1
(closure_2026_12_03/DR4HC1_hidden_companion_diagnostics): the cleanest and the top tercile of the pair's larger RUWE
(edges 1.0127 and 1.0386, DR4HC1's tercile edges) and the low / high halves of total mass M1 + M2 (split at 1.2535 Msun,
DR4NZ1's MSPLIT). RUWE per star is read from the local DR4 bulk extract stage_A.npz (git-ignored), not fetched.
Veto masks come from vet1_rows.row_masks (the frozen rows' own code). No gamma-hat is fitted here; nothing here enters,
gates or replaces any frozen row, the headline or any registered label. VET1 has no verdict weight for any theory.

  python3 -B vet1_addition_splits.py --catalog CAT.csv --columns STARS.csv --spec vet1_spec_dr4.json --stage-a stage_A.npz
"""
import sys
sys.dont_write_bytecode = True
import argparse, json
from pathlib import Path
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import vet1_rows as vr  # noqa: E402  (installs its socket guard)

RUWE_EDGES = (1.0127, 1.0386)
MSPLIT = 1.2535


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog", required=True); ap.add_argument("--columns", required=True)
    ap.add_argument("--spec", required=True); ap.add_argument("--stage-a", required=True)
    ap.add_argument("--json-out")
    a = ap.parse_args(argv)
    spec = json.load(open(a.spec))
    header, rows, pairs = vr.read_catalogue(a.catalog); stars = vr.read_stars(a.columns)
    masks, counts = vr.row_masks(pairs, stars, spec)
    S = np.load(a.stage_a); sid = S["source_id"]; ru = np.asarray(S["ruwe"], float)
    o = np.argsort(sid); ss = sid[o]
    def ruwe_of(x):
        x = np.asarray(x, np.int64); j = np.minimum(np.searchsorted(ss, x), len(ss) - 1)
        return np.where(ss[j] == x, ru[o[j]], np.nan)
    s1 = np.array([p[0] for p in pairs]); s2 = np.array([p[1] for p in pairs])
    r1, r2 = ruwe_of(s1), ruwe_of(s2)
    rmax = np.where(np.isfinite(r1) & np.isfinite(r2), np.fmax(r1, r2), np.nan)
    iM1, iM2 = header.index("M1_msun"), header.index("M2_msun")
    mt = np.array([float(r[iM1]) + float(r[iM2]) for r in rows])
    groups = {"all": np.ones(len(pairs), bool),
              "ruwe_cleanest_tercile (max RUWE <= 1.0127)": np.isfinite(rmax) & (rmax <= RUWE_EDGES[0]),
              "ruwe_top_tercile (max RUWE > 1.0386)": np.isfinite(rmax) & (rmax > RUWE_EDGES[1]),
              "mass_low (M1+M2 < 1.2535)": mt < MSPLIT, "mass_high (M1+M2 >= 1.2535)": mt >= MSPLIT}
    P = np.array(masks["P"]); C = np.array(masks["V2c"]); V2 = np.array(masks["V2"])
    out = {"note": "ADDITION OUTSIDE FROZEN_CRITERIA.md; post hoc counts only; no fit; no verdict weight",
           "ruwe_null_pairs": int(np.sum(~np.isfinite(rmax))), "groups": {}}
    print("VET1 ADDITION (outside the frozen criteria; post hoc counts only, no fit, no verdict weight)")
    print(f"pairs {len(pairs)}; pairs with a NULL or unmatched RUWE {out['ruwe_null_pairs']}; V1 reading "
          f"{spec['v1'].get('reading')} (V1 / V12 counts only if a reading is set)")
    for g, m in groups.items():
        d = {"N": int(m.sum()), "V2c_dropped_from_P": int((m & ~C).sum()), "V2c_kept": int((m & C).sum()),
             "V2_removed_from_V2c": int((m & C & ~V2).sum())}
        d["V2_removed_frac_of_V2c"] = d["V2_removed_from_V2c"] / d["V2c_kept"] if d["V2c_kept"] else None
        for k in ("V1", "V12"):
            if k in masks: d[f"{k}_removed_from_P"] = int((m & ~np.array(masks[k])).sum())
        out["groups"][g] = d
        fr = f"{100 * d['V2_removed_frac_of_V2c']:.2f} %" if d["V2_removed_frac_of_V2c"] is not None else "-"
        extra = "".join(f"; {k} removes {d[k + '_removed_from_P']}" for k in ("V1", "V12") if k + "_removed_from_P" in d)
        print(f"  {g:45s} N = {d['N']:5d}; V2c keeps {d['V2c_kept']:5d} (drops {d['V2c_dropped_from_P']}); "
              f"V2 removes {d['V2_removed_from_V2c']} of V2c ({fr}){extra}")
    if a.json_out: json.dump(out, open(a.json_out, "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
