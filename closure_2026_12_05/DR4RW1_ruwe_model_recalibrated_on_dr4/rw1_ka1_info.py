#!/usr/bin/env python3
"""DR4RW1 KA1 diagnosis (POST HOC, information only; written after KA1 FAILED; changes no word).

Information only; the registered Gaia DR4 wide-binary label stays UNDECIDED on both footings; kappa = 1/2 and 5.41 FITTED;
adopts nothing.
Repeats KA1 (same seed, same draws) and reports |dc| and |dw|/w against the cell's own bootstrap errors, plus the scatter of
the estimator over 5 independent synthetic draws of one cell, to tell an estimator-noise failure from a model failure.
"""
import sys
sys.dont_write_bytecode = True
import json, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rw1_io as IO  # noqa: E402
import rw1_lib as LB  # noqa: E402
import rw1_model as RM  # noqa: E402
import rw1_checks as CK  # noqa: E402


def main():
    rng = np.random.default_rng(CK.SEED)
    T = RM.tables()
    zc, zw, dcs, dws = [], [], [], []
    for g in range(RM.NG):
        for c in range(RM.NC):
            for b in range(RM.NB):
                n = T["L3_nfin"][g, c, b]
                if not (n >= 2000):
                    continue
                m = int(min(n, 50000))
                x = RM.sample_single(np.full(m, CK.GREP(g)), np.full(m, CK.CREP[c]), np.full(m, CK.BREP[b]), rng, tail=True,
                                     with_missing=False)
                c_, w_, f_ = LB.core_stats(x)
                rng.random(m); rng.random(m); rng.standard_normal(m)       # keep the KA2 draws aligned with rw1_checks
                dc, dw = c_ - T["L3_c"][g, c, b], w_ - T["L3_w"][g, c, b]
                dcs.append(dc); dws.append(dw / T["L3_w"][g, c, b])
                zc.append(dc / max(T["L3_c_err"][g, c, b], 1e-6)); zw.append(dw / max(T["L3_w_err"][g, c, b], 1e-6))
    zc, zw = np.array(zc), np.array(zw)
    rep = []
    g, c, b = RM.gbin(15.2), RM.cbin(1.0), RM.bbin(15.0)
    for k in range(5):
        x = RM.sample_single(np.full(50000, 15.25), np.full(50000, 1.0), np.full(50000, 15.0), rng, tail=True, with_missing=False)
        rep.append(LB.core_stats(x)[:2])
    rep = np.array(rep)
    out = dict(hdr=IO.HDR + " POST HOC.", cells=len(zc), median_abs_dc=float(np.median(np.abs(dcs))),
               median_abs_dw_rel=float(np.median(np.abs(dws))),
               share_dc_within_3_boot=float(np.mean(np.abs(zc) <= 3)), share_dw_within_3_boot=float(np.mean(np.abs(zw) <= 3)),
               mean_dc=float(np.mean(dcs)), mean_dw_rel=float(np.mean(dws)),
               one_cell_5_draws_c_sd=float(rep[:, 0].std()), one_cell_5_draws_w_sd=float(rep[:, 1].std()),
               one_cell_table=dict(c=float(T["L3_c"][g, c, b]), w=float(T["L3_w"][g, c, b]), c_err=float(T["L3_c_err"][g, c, b])))
    print(json.dumps(out, indent=1))
    json.dump(out, open(os.path.join(IO.HERE, "rw1_ka1_info.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
