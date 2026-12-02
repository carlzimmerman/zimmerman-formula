#!/usr/bin/env python3
"""ARA7 engine -- reading (a') inputs (DEPARTURES.md D1): DR4BT1's cleanest RUWE third and its lowest-acceleration third.

POST HOC, information only. The DR4 wide-binary label is UNDECIDED on both footings; nothing here is a gate.
kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.

DR4BT1's machinery is imported read-only (closure_2026_12_03/DR4BT1_boost_or_contamination/bt1_run.py: hc.load_pairs, rb_sub,
wmean; the masks are rebuilt with the lines of bt1_run.main, lines 250-260, unchanged). Nothing is written outside this folder.
Output: ara7_bt1_masks.npz (per-pair masks and per-bin sigmas) and ara7_bt1_masks.json (checks).
Checks: K1 the cleanest third's measured weighted r_b equals DR4BT1's json (B2B3.t1.meas, err) to 1e-9;
        K2 the cell (a = 2, q = 0) measured weighted r_b equals DR4BT1's json (B1.cells[6].meas, err) to 1e-9.
Run: OMP_NUM_THREADS=1 nice -n 10 python3 ara7_bt1_masks.py
"""
import contextlib
import io
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
BT1 = os.path.join(ROOT, "closure_2026_12_03/DR4BT1_boost_or_contamination")
sys.path.insert(0, BT1)
with contextlib.redirect_stdout(io.StringIO()):
    import bt1_run as bt  # noqa: E402  (read-only)
sys.path.pop(0)


def main():
    S = np.load(os.path.join(bt.EXT, "stage_A.npz"))
    S = {k: S[k] for k in S.files}
    o = np.argsort(S["source_id"], kind="stable")
    cz = np.load(os.path.join(bt.EXT, "stage_G_corr_primary.npz"))
    c, star, meta = bt.hc.load_pairs(bt.CAT, S, o, cz)
    del S
    n = meta["n"]
    s_d, vt_d = bt.dp8.read_catalogue(bt.CAT)
    gN_d, _, _ = bt.wbp.ingest_csv(bt.CAT)
    Rv = np.fmax(star["ruwe1"], star["ruwe2"])
    qe = np.quantile(Rv, [1 / 3, 2 / 3]); ge = np.quantile(gN_d, [1 / 3, 2 / 3])
    q_idx = (Rv > qe[0]).astype(int) + (Rv > qe[1]).astype(int)
    a_idx = 2 - ((gN_d > ge[0]).astype(int) + (gN_d > ge[1]).astype(int))
    _, skm, vt1 = bt.dp8.model_population()
    bt.GL["skm"], bt.GL["vt1"] = skm, vt1
    t1 = q_idx == 0
    cell = (a_idx == 2) & (q_idx == 0)
    rb_t1, sg_t1, cnt_t1 = bt.rb_sub(s_d, vt_d, t1)
    rb_c, sg_c, cnt_c = bt.rb_sub(s_d, vt_d, cell)
    m_t1, e_t1 = bt.wmean(rb_t1, sg_t1)
    m_c, e_c = bt.wmean(rb_c, sg_c)
    ref = json.load(open(os.path.join(BT1, "bt1_results.json")))
    rt1 = ref["B2B3"]["t1"]
    rc = [x for x in ref["B1"]["cells"] if x["a"] == 2 and x["q"] == 0][0]
    k1 = abs(m_t1 - rt1["meas"]) < 1e-9 and abs(e_t1 - rt1["err"]) < 1e-9
    k2 = abs(m_c - rc["meas"]) < 1e-9 and abs(e_c - rc["err"]) < 1e-9
    print(f"[{'PASS' if k1 else 'FAIL'}] K1 cleanest third: weighted r_b {m_t1:+.6f} +- {e_t1:.6f} (DR4BT1 json {rt1['meas']:+.6f} +- {rt1['err']:.6f}), n {int(t1.sum())}")
    print(f"[{'PASS' if k2 else 'FAIL'}] K2 cell a=2,q=0: weighted r_b {m_c:+.6f} +- {e_c:.6f} (DR4BT1 json {rc['meas']:+.6f} +- {rc['err']:.6f}), n {int(cell.sum())}")
    print(f"  targets (Delta = measured - Newton+noise, DR4BT1 json): cleanest third {rt1['delta']:+.6f} +- {rt1['err']:.6f}; "
          f"lowest-acceleration third of it {rc['delta']:+.6f} +- {rc['sig']:.6f}")
    np.savez(os.path.join(HERE, "ara7_bt1_masks.npz"), t1=t1, cell=cell, q_idx=q_idx, a_idx=a_idx,
             sg_t1=sg_t1, sg_c=sg_c, rb_t1=rb_t1, rb_c=rb_c, n=n)
    json.dump(dict(K1=bool(k1), K2=bool(k2), meas_t1=m_t1, err_t1=e_t1, meas_cell=m_c, err_cell=e_c,
                   delta_t1=rt1["delta"], sig_t1=rt1["err"], nn_t1=rt1["nn"], delta_cell=rc["delta"], sig_cell=rc["sig"],
                   nn_cell=rc["nn"], law_cell_bt1=rc["law"], n_t1=int(t1.sum()), n_cell=int(cell.sum()),
                   ruwe_edges=qe.tolist(), gN_edges_over_a0can=(ge / bt.wbp.A0_CAN).tolist()),
              open(os.path.join(HERE, "ara7_bt1_masks.json"), "w"), indent=1)
    return 0 if (k1 and k2) else 1


if __name__ == "__main__":
    sys.exit(main())
