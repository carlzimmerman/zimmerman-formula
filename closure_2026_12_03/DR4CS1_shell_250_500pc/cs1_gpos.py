#!/usr/bin/env python3
"""DR4CS1 G-pos hook (FROZEN_CRITERIA.md section 5; draft 4.4): the two positive-control subsets of the shell, from the shell
catalogue's NON-VELOCITY columns only (source ids) and per-star RUWE:

  cut12_removed   the pairs removed by cut 11/12 (multiple-star tables) = pairs of the NSS-off rung (every cut except the
                  multiple-star screen) that are absent from the catalogue (DR4HC1's H4 definition);
  top_ruwe_third  catalogue pairs whose larger RUWE lies above the catalogue's 2/3 quantile of pair-max RUWE (DR4HC1 H2 /
                  DR4BT1's top third; same quantile call).

The scoring script forms r_b for these subsets after unsealing; this file forms no velocity and reads no velocity column.

  python3 -I -B cs1_gpos.py --selftest250      (reproduces DR4HC1's 560 removed pairs and 2,472-pair top third on the 250 pc data)
kappa = 1/2 FITTED; footings never pooled; nothing adopted. No sentence here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import argparse, json, os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import cs1_field as CF  # noqa: E402  (socket guard, non-velocity CSV reader)


def ruwe_lookup(stage_a):
    """callable: source_id array -> RUWE array, from a base extract (stage_A-like npz); missing stars -> NaN."""
    z = np.load(stage_a)
    sid, ru = z["source_id"], z["ruwe"].astype(float)
    o = np.argsort(sid); ss = sid[o]

    def f(x):
        j = np.clip(np.searchsorted(ss, x), 0, len(ss) - 1)
        return np.where(ss[j] == x, ru[o[j]], np.nan)
    return f


def gpos_subsets(cat, rung, ruwe_of):
    """cat, rung: dicts with integer arrays source_id1, source_id2 (non-velocity columns of the catalogue and of the NSS-off
    rung). ruwe_of: callable as ruwe_lookup returns. Returns the two subsets and their bookkeeping."""
    ck = set(zip(cat["source_id1"].tolist(), cat["source_id2"].tolist()))
    rk = list(zip(rung["source_id1"].tolist(), rung["source_id2"].tolist()))
    extra = np.array([k not in ck for k in rk])
    rset = set(rk)
    cat_missing_from_rung = int(sum(k not in rset for k in ck))
    r1, r2 = ruwe_of(cat["source_id1"]), ruwe_of(cat["source_id2"])
    rnull = ~np.isfinite(r1) | ~np.isfinite(r2)
    rmax = np.where(rnull, np.nan, np.fmax(r1, r2))
    q1, q2 = np.nanquantile(rmax, [1 / 3, 2 / 3])
    top = ~rnull & (rmax > q2)
    return dict(cut12_removed=dict(source_id1=rung["source_id1"][extra], source_id2=rung["source_id2"][extra], rung_mask=extra),
                top_ruwe_third=dict(mask=top, edge=float(q2)), cleanest_ruwe_third=dict(mask=~rnull & (rmax <= q1), edge=float(q1)),
                n_ruwe_null=int(rnull.sum()), n_catalogue_pairs_missing_from_rung=cat_missing_from_rung)


def selftest250():
    out = []
    P = lambda s: (print(s, flush=True), out.append(s))
    cat = CF.read_pair_ids(CF.CAT250, cols=("source_id1", "source_id2"))
    rung = CF.read_pair_ids(CF.RUNG250, cols=("source_id1", "source_id2"))
    g = gpos_subsets(cat, rung, ruwe_lookup(os.path.join(CF.EXT4, "stage_A.npz")))
    n_rem = int(g["cut12_removed"]["rung_mask"].sum()); n_top = int(g["top_ruwe_third"]["mask"].sum())
    n_bot = int(g["cleanest_ruwe_third"]["mask"].sum())
    ok = (n_rem == 560) and (n_top == 2472) and (n_bot == 2472) and abs(g["top_ruwe_third"]["edge"] - 1.0386) < 5e-5 \
        and abs(g["cleanest_ruwe_third"]["edge"] - 1.0127) < 5e-5 and g["n_catalogue_pairs_missing_from_rung"] == 67
    P("DR4CS1 cs1_gpos.py --selftest250 (non-velocity columns only; DR4HC1 counts as the reference)")
    P(f"  catalogue {len(cat['source_id1'])} pairs, NSS-off rung {len(rung['source_id1'])} pairs; cut-11/12-removed pairs {n_rem} "
      f"(DR4HC1: 560); catalogue pairs absent from the rung {g['n_catalogue_pairs_missing_from_rung']} (DR4HC1: 67)")
    P(f"  top RUWE third {n_top} pairs above {g['top_ruwe_third']['edge']:.6f} (DR4HC1: 2,472 above 1.0386); cleanest third {n_bot} "
      f"at or below {g['cleanest_ruwe_third']['edge']:.6f} (1.0127); NULL RUWE pairs {g['n_ruwe_null']}")
    P(f"  SELFTEST {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "cs1_gpos.out"), "w").write("\n".join(out) + "\n")
    return ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest250", action="store_true")
    a = ap.parse_args()
    sys.exit(0 if (selftest250() if a.selftest250 else True) else 1)
