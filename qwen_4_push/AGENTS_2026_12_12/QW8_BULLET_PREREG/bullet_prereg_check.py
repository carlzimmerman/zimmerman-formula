#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
bullet_prereg_check.py -- the frozen-rule checker for QW8_BULLET_PREREG.

Reads a results JSON of the shape written by bullet_prereg.py and exits 0 iff every
frozen rule below holds, non-zero otherwise.  It is run three times:

  * on QW8_BULLET_PREREG_results.json   -> must exit 0
  * on every file in twins/controls/    -> must exit 0 (legal variation)
  * on every file in twins/             -> must exit NON-zero (one mutation each)

RULES (from FROZEN_CRITERIA.md, sections 5 and 7):

  R1 structure      the required blocks are present.
  R2 footings       every footing token is canonical or alt; no pooled cell; every
                    amplitude cell either carries a footing or declares itself
                    footing-independent with a reason.
  R3 provenance     every input id in input_provenance has a non-empty carrier that
                    resolves as a repo-relative path from the repository root.
  R4 clause 1       for FORM_B rows the stored word must equal the recomputation
                    (FAIL iff offset > sigma or offset > 22 kpc); for CONDENSATE rows
                    PASS iff the stored offset is 0 and a_c_max is not None.
  R5 clause 2       PASS iff d_gas >= sigma_gas, recomputed.
  R6 amplitude      |M_pred/M_obs - 1| <= 0.15 recomputed from the stored masses, and the
                    stored ratio must equal M_pred/M_obs to 1e-6.
  R7 a_c_max        equals the largest scanned a_c whose d_BCG1 <= 22 kpc (or None).
  R8 thresholds     the stored frozen thresholds are exactly the frozen ones.
  R9 word           the headline word is "PRE-REGISTERED / NO-PREDICTION".

No network, no absolute path in the output.
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))

FROZEN = {"sigma_mult": 1.0, "z_gal_kpc": 22.0, "amp_tol": 0.15}
WORD = "PRE-REGISTERED / NO-PREDICTION"
FOOTINGS = {"canonical", "alt"}


def check(path):
    errs = []
    try:
        d = json.load(open(path, encoding="utf-8"))
    except Exception as e:                                   # unreadable is a failure
        return [f"unreadable JSON: {e}"]

    # ---- R1 structure
    for k in ("word", "frozen_thresholds", "apertures_300kpc", "two_point", "amplitude",
              "condensate_scan", "a_c_max_kpc", "verdicts", "input_provenance", "checks"):
        if k not in d:
            errs.append(f"R1: missing block {k}")
    if errs:
        return errs

    # ---- R9 word
    if d["word"] != WORD:
        errs.append(f"R9: word is {d['word']!r}, frozen is {WORD!r}")

    # ---- R8 thresholds
    for k, v in FROZEN.items():
        if k not in d["frozen_thresholds"]:
            errs.append(f"R8: threshold {k} missing")
        elif abs(float(d["frozen_thresholds"][k]) - v) > 0.0:
            errs.append(f"R8: threshold {k} = {d['frozen_thresholds'][k]}, frozen {v}")

    # ---- R2 footings
    for v in d["verdicts"]:
        if v.get("footing") not in FOOTINGS:
            errs.append(f"R2: verdict {v.get('system')}/{v.get('model')} footing "
                        f"{v.get('footing')!r} is not a single footing")
    for key in d["apertures_300kpc"]:
        parts = key.split("|")
        if parts[0] not in FOOTINGS:
            errs.append(f"R2: aperture key {key!r} has a non-single footing")
    for key, val in d["amplitude"].get("A1", {}).items():
        if isinstance(val, dict):
            if not val.get("footing_independent", False):
                errs.append(f"R2: A1 cell {key} neither carries a footing nor declares "
                            f"footing_independent")
            elif not val.get("footing_independent_reason"):
                errs.append(f"R2: A1 cell {key} declares footing_independence with no reason")
    for key in d["amplitude"].get("A2", {}):
        if key.split("|")[0] not in FOOTINGS:
            errs.append(f"R2: A2 key {key!r} has a non-single footing")
    for key in d["amplitude"].get("A3_required_condensate", {}):
        if key.split("|")[0] not in FOOTINGS:
            errs.append(f"R2: A3 key {key!r} has a non-single footing")

    # ---- R3 provenance
    for iid, prov in d["input_provenance"].items():
        car = (prov or {}).get("carrier", "")
        if not car:
            errs.append(f"R3: input {iid} has no carrier")
        elif os.path.isabs(car):
            errs.append(f"R3: input {iid} carries an absolute path")
        elif not os.path.exists(os.path.join(REPO, car)):
            errs.append(f"R3: input {iid} carrier does not resolve: {car}")

    # ---- R4 / R5 clause recomputation
    tp = d["two_point"]
    z_gal = float(d["frozen_thresholds"]["z_gal_kpc"])
    for v in d["verdicts"]:
        sid, model = v["system"], v["model"]
        sig_gal = None
        sig_gas = None
        if sid in tp:
            sig_gal = float(tp[sid]["sig"])
            sig_gas = float(tp[sid]["d_lens_gas_sigma"]) if "d_lens_gas_sigma" in tp[sid] else None
        if model == "FORM_B":
            off = v["c1_value"].get("offset")
            if not isinstance(off, (int, float)):
                errs.append(f"R4: FORM_B row {sid} has no numeric offset")
            elif sig_gal is None:
                errs.append(f"R4: FORM_B row {sid} has no sigma to grade against")
            else:
                want = "FAIL" if (off > sig_gal * FROZEN["sigma_mult"] or off > z_gal) else "PASS"
                if v["c1"] != want:
                    errs.append(f"R4: {sid} FORM_B clause 1 stored {v['c1']} but offset "
                                f"{off:.1f} vs sigma {sig_gal:.1f} / {z_gal:.0f} recomputes {want}")
        elif model == "CONDENSATE":
            off = v["c1_value"].get("offset")
            acm = v["c1_value"].get("a_c_max")
            want = "PASS" if (off == 0 and acm is not None) else "FAIL"
            if v["c1"] != want:
                errs.append(f"R4: {sid} CONDENSATE clause 1 stored {v['c1']} but offset "
                            f"{off!r} / a_c_max {acm!r} recomputes {want}")
        else:
            errs.append(f"R4: unknown model {model!r}")
        # clause 2
        dg = v["c2_value"].get("d_gas")
        sg = v["c2_value"].get("sigma")
        if isinstance(dg, (int, float)) and isinstance(sg, (int, float)) and sg > 0:
            want2 = "PASS" if dg >= sg * FROZEN["sigma_mult"] else "FAIL"
            if v["c2"] != want2:
                errs.append(f"R5: {sid} {model} clause 2 stored {v['c2']} but "
                            f"d_gas {dg:.1f} vs sigma {sg:.1f} recomputes {want2}")

    # ---- R6 amplitude
    a1 = d["amplitude"].get("A1", {})
    for lab, val in a1.items():
        if not isinstance(val, dict):
            continue
        mp, mo, ra = val.get("M_pred"), val.get("M_obs"), val.get("ratio")
        if None in (mp, mo, ra) or mo == 0:
            errs.append(f"R6: A1 {lab} incomplete")
            continue
        if abs(ra - mp / mo) > 1e-6 * abs(mp / mo):
            errs.append(f"R6: A1 {lab} ratio {ra} != M_pred/M_obs {mp/mo}")
        want3 = "PASS" if abs(ra - 1.0) <= FROZEN["amp_tol"] else "FAIL"
        if val.get("word") and val["word"] != want3:
            errs.append(f"R6: A1 {lab} word {val['word']} recomputes {want3}")
    for key, val in d["amplitude"].get("A2", {}).items():
        mp, mo = val.get("M_tot"), val.get("M_obs")
        ra = val.get("ratio")
        if None in (mp, mo, ra) or mo == 0:
            errs.append(f"R6: A2 {key} incomplete")
            continue
        if abs(ra - mp / mo) > 1e-6 * abs(mp / mo):
            errs.append(f"R6: A2 {key} ratio {ra} != M_tot/M_obs {mp/mo}")

    # ---- R7 a_c_max
    scan = d["condensate_scan"]
    ok_ac = [float(r["a_c"]) for r in scan
             if isinstance(r.get("d_BCG1"), (int, float)) and r["d_BCG1"] <= z_gal]
    want_acm = max(ok_ac) if ok_ac else None
    stored = d["a_c_max_kpc"]
    if want_acm is None:
        if stored is not None:
            errs.append(f"R7: a_c_max stored {stored} but no scanned a_c passes")
    else:
        if stored is None or abs(float(stored) - want_acm) > 1e-9:
            errs.append(f"R7: a_c_max stored {stored!r} but the largest passing a_c is {want_acm}")

    return errs


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    quiet = "--quiet" in sys.argv
    if not args:
        print("usage: bullet_prereg_check.py <results.json> [--quiet]")
        return 2
    rc = 0
    for path in args:
        errs = check(path)
        if errs:
            rc = 1
            print(f"  {'FAIL':>4}  {os.path.relpath(path, HERE)}")
            for e in errs:
                print(f"        - {e}")
        elif not quiet:
            print(f"  {'PASS':>4}  {os.path.relpath(path, HERE)}  ({len(json.load(open(path, encoding='utf-8'))['verdicts'])} verdict rows)")
    return rc


if __name__ == "__main__":
    sys.exit(main())
