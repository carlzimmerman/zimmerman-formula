#!/usr/bin/env python3
"""CLICK-D14 runner: pinned click_engine_v3 (read-only) with the D14-corrected sealed rule.

The only change vs click_target_runner.py: grading.sealed_rule is swapped in-process for the
corrected rule of regrade_d14.py (sealed quantities on masks & split = the sealed third; the
FROZEN_CRITERIA §4 text).  The pinned files are never edited.

  CLICK_RUNS_V3=/.../click_runs_v4 CLICK_TARGETS=G11a python3 d14_click_runner.py --run v22 --no-qwen
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
PIN = os.path.join(ROOT, "qwen_4_push", "AGENTS_2026_12_12", "QW11_MONKEY_REPIN", "pinned")
sys.path.insert(0, PIN)
import grading as G  # noqa: E402


def corrected_rule(tab, f, families, pred, split, perm, null_pred=None):
    """grading.sealed_rule with the sealed quantities on the sealed rows (masks & split)."""
    masks = {k: G.fmask(tab, k) for k in families}
    sealable = [k for k in families if (masks[k] & split).sum() > 0]
    ms = {k: masks[k] & split for k in sealable}                     # <- the D14 correction
    n_sealed = {k: int((masks[k] & split).sum()) for k in sealable}
    S = G.mean_fam_chi2(pred, tab, ms) if sealable else float('nan')
    law = G.law_alone(tab, ms) if sealable else float('nan')
    fam = G.family_mean_bar(tab, {k: masks[k] for k in sealable}, split) if sealable else float('nan')
    z = G.fam_z(tab, {k: masks[k] for k in sealable}, split, pred) if sealable else {}
    if null_pred is not None and sealable:
        null_S = G.mean_fam_chi2(null_pred, G._with_y(tab, tab.y[perm]), ms)
    else:
        null_S = None
    dec = G.decide(S, law, fam, null_S, z) if sealable else dict(
        A_sealed_lt_law=False, B_sealed_lt_fammean=False, C_sealed_lt_08_nullsealed=False,
        D_family_z_ok=False, pass_=False)
    return dict(footing=f, sealed=S, law_alone=law, family_means=fam, null_sealed=null_S,
                family_z=z, n_sealed=n_sealed, **dec)


G.sealed_rule = corrected_rule

import click_engine_v3 as E  # noqa: E402

names = [s.strip() for s in os.environ.get("CLICK_TARGETS", "G11a").split(",") if s.strip()]
E.TARGET_DEFS = {k: E.TARGET_DEFS[k] for k in names}

if __name__ == "__main__":
    E.main()
