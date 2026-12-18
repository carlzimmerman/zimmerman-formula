#!/usr/bin/env python3
"""WBC16 final tiers (FROZEN_CRITERIA.md "Final tiers"; check order 0 parallax, 1 WDS, 4 SIMBAD, 5 literature, 2 decoys, 3 PS1).

NEW = not CATALOGUED_WDS, SIMBAD answered and not CATALOGUED_SIMBAD, recovered in the field screen, not BUSY_FIELD,
PS1 CONSISTENT (or NO_PS1 / NO_COVERAGE), and (addendum A) no Zenodo, OpenAlex or Skydex hit for its DR4 or DR3 id
and no lookup error. Otherwise the first failing reason is recorded in `fail`.

No names are assigned here (naming is Carl's call).

Usage: python3 WBC16_final.py   (run in the lane folder; reads the WBC16_*.csv inputs, writes WBC16_final.csv, WBC16_new.csv)
"""
import numpy as np
import pandas as pd


def main():
    T = pd.read_csv("WBC16_targets.csv")
    W = pd.read_csv("WBC16_wds.csv")[["third_sid", "CATALOGUED_WDS", "wds_match", "th_AC", "pa_AC", "th_BC", "pa_BC"]]
    S = pd.read_csv("WBC16_simbad.csv")[["third_sid", "status", "main_id", "otype", "double_ids"]].rename(columns={"status": "simbad", "main_id": "simbad_id", "otype": "simbad_otype"})
    D = pd.read_csv("WBC16_targets_decoy.csv")[["third_sid", "recovered", "own_field_decoy_R", "own_field_decoy_R_same_tier", "BUSY_FIELD"]]
    P = pd.read_csv("WBC16_ps1.csv")[["third_sid", "status", "resid_pm_mas", "n_det"]].rename(columns={"status": "ps1", "n_det": "ps1_ndet"})
    L = pd.read_csv("WBC16_literature.csv")
    X = pd.read_csv("WBC16_parallax.csv")[["third_sid", "plx_C", "err_C", "plx_host", "err_host", "z_plx", "PASS"]].rename(columns={"PASS": "plx_pass"})
    F = T.merge(X, on="third_sid", how="left").merge(W, on="third_sid", how="left").merge(S, on="third_sid", how="left").merge(D, on="third_sid", how="left")
    F = F.merge(P, on="third_sid", how="left").merge(L, on="third_sid", how="left")
    F["v_ratio"] = F.v_rel / F.v_esc
    fail = []
    for r in F.itertuples():
        if not r.plx_pass:
            fail.append("parallax")
        elif r.CATALOGUED_WDS:
            fail.append("WDS")
        elif r.simbad == "CATALOGUED_SIMBAD":
            fail.append("SIMBAD double")
        elif r.simbad not in ("NO_ENTRY", "ENTRY_NOT_DOUBLE"):
            fail.append("SIMBAD pending")
        elif r.lookup_error:
            fail.append("literature lookup error")
        elif (r.zenodo_hits or 0) > 0 or (r.openalex_hits or 0) > 0 or r.skydex_hit:
            fail.append("already published")
        elif not r.recovered:
            fail.append("not recovered")
        elif r.BUSY_FIELD:
            fail.append("busy field")
        elif r.ps1 not in ("CONSISTENT", "NO_PS1", "NO_COVERAGE"):
            fail.append("PS1 " + str(r.ps1))
        else:
            fail.append("")
    F["fail"] = fail
    F["NEW"] = F.fail == ""
    F.to_csv("WBC16_final.csv", index=False)
    cols = ["third_sid", "dr3_source_id", "tier", "sid_A", "sid_B", "ra", "dec", "G", "plx", "pmra", "pmdec", "th_min", "sep_AU",
            "v_rel", "v_esc", "v_esc_fw", "v_ratio", "simbad_id", "ps1", "chunk", "pair_id"]
    F[F.NEW][cols].sort_values("ra").to_csv("WBC16_new.csv", index=False)
    print("targets", len(F))
    print(F.fail.replace("", "NEW").value_counts().to_string())
    print("NEW by tier:", F[F.NEW].tier.value_counts().to_dict())


if __name__ == "__main__":
    main()
