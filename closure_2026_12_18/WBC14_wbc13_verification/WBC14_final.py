#!/usr/bin/env python3
"""WBC14 final tiers (FROZEN_CRITERIA.md "Final tiers" + addendum A) and informal names.

NEW = not CATALOGUED_WDS, SIMBAD answered and not CATALOGUED_SIMBAD, recovered in the field screen, not BUSY_FIELD,
PS1 CONSISTENT (or NO_PS1 / NO_COVERAGE), and (addendum A) no Zenodo, OpenAlex or Skydex hit for its DR4 or DR3 id
and no lookup error. Otherwise the first failing reason is recorded in `fail`.

Informal names (proposed, not IAU or WDS designations; BD+17 3346 C is Zimmerman 1):
  Bandit          the brightest NEW star (lowest G)
  Smokey          the widest NEW Newtonian-bound companion (largest projected separation)
  Crispy Chicken  the most tightly bound NEW companion (lowest v_rel/v_esc)
  Fried Okra      the nearest NEW Newtonian-bound companion (largest parallax)
  Zimmerman 2, 3, ...  every other NEW star, in order of right ascension.

Usage: python3 WBC14_final.py   (run in the lane folder; reads the WBC14_*.csv inputs, writes WBC14_final.csv, WBC14_new.csv)
"""
import numpy as np
import pandas as pd


def main():
    T = pd.read_csv("WBC14_targets.csv")
    W = pd.read_csv("WBC14_wds.csv")[["third_sid", "CATALOGUED_WDS", "wds_match", "th_AC", "pa_AC", "th_BC", "pa_BC"]]
    S = pd.read_csv("WBC14_simbad.csv")[["third_sid", "status", "main_id", "otype", "double_ids"]].rename(columns={"status": "simbad", "main_id": "simbad_id", "otype": "simbad_otype"})
    D = pd.read_csv("WBC14_targets_decoy.csv")[["third_sid", "recovered", "own_field_decoy_R", "own_field_decoy_R_same_tier", "BUSY_FIELD"]]
    P = pd.read_csv("WBC14_ps1.csv")[["third_sid", "status", "resid_pm_mas", "n_det"]].rename(columns={"status": "ps1", "n_det": "ps1_ndet"})
    L = pd.read_csv("WBC14_literature.csv")
    F = T.merge(W, on="third_sid", how="left").merge(S, on="third_sid", how="left").merge(D, on="third_sid", how="left")
    F = F.merge(P, on="third_sid", how="left").merge(L, on="third_sid", how="left")
    F["v_ratio"] = F.v_rel / F.v_esc
    fail = []
    for r in F.itertuples():
        if r.CATALOGUED_WDS:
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
    N = F[F.NEW].copy()
    names = {}
    nb = N[N.tier != "framework_only"]
    picks = [("Bandit", N.G.idxmin()), ("Smokey", nb.sep_AU.idxmax()), ("Crispy Chicken", nb.v_ratio.idxmin()), ("Fried Okra", nb.plx.idxmax())]
    for nm, ix in picks:
        if ix in names.values():
            rest = N.drop(list(names.values()))
            ix = {"Bandit": rest.G.idxmin(), "Smokey": rest.sep_AU.idxmax(), "Crispy Chicken": rest.v_ratio.idxmin(), "Fried Okra": rest[rest.tier != "framework_only"].plx.idxmax()}[nm]
        names[nm] = ix
    N["name"] = ""
    for nm, ix in names.items():
        N.loc[ix, "name"] = nm
    k = 2
    for ix in N[N.name == ""].sort_values("ra").index:
        N.loc[ix, "name"] = f"Zimmerman {k}"
        k += 1
    F = F.merge(N[["third_sid", "name"]], on="third_sid", how="left")
    F.to_csv("WBC14_final.csv", index=False)
    cols = ["name", "third_sid", "dr3_source_id", "tier", "sid_A", "sid_B", "ra", "dec", "G", "plx", "pmra", "pmdec", "th_min", "sep_AU",
            "v_rel", "v_esc", "v_esc_fw", "v_ratio", "simbad_id", "ps1", "chunk", "pair_id"]
    F[F.NEW][cols].sort_values("ra").to_csv("WBC14_new.csv", index=False)
    print("targets", len(F))
    print(F.fail.replace("", "NEW").value_counts().to_string())
    print("NEW by tier:", F[F.NEW].tier.value_counts().to_dict())
    print(F[F.NEW & F.name.isin(list(names))][["name", "third_sid", "G", "sep_AU", "v_ratio", "plx"]].to_string(index=False))


if __name__ == "__main__":
    main()
