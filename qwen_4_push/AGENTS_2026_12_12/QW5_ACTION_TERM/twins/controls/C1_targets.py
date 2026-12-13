#!/usr/bin/env python3
"""CONTROL C1 -- the numeric targets, recomputed independently from the record files.

Asserts (to 1e-6 relative, or exactly where the formula is the same):
  Q_req = (C_law/M_b - 5.41) M_b, both footings, against the stored K2 values;
  the charitable target 1 - 5.41/(C_law/M_b) against the stored required_once;
  the device delivery fraction and the fold one-sided bound against the stored C6 values;
  the donor stock 0 against the stored K3 value.

Exit 0 iff every assertion holds.

Run from the repository root:
    python3 -B .../twins/controls/C1_targets.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import sys

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
W11 = "qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/"
WGP = "qwen_4_push/AGENTS_2026_12_12/QW5_G0B_POST/"
WGN = "qwen_4_push/AGENTS_2026_12_12/QW5_FORMATION_NORM/"


def rel(a, b):
    return abs(a - b) / abs(b) if b else abs(a)


def main():
    j = json.load(open(W11 + "QW5_G11A_WITNESS_results.json"))
    fx = json.load(open(W11 + "QW5GW_FLUX.json"))
    post = json.load(open(WGP + "QW5_G0B_POST_results.json"))
    norm = json.load(open(WGN + "QW5_FORMATION_NORM_results.json"))
    Mb = j["constants"]["M_b_Msun"]
    bad = []
    for f in ("canonical", "alt"):
        C = j["pairs"]["K2"][f]["C_law_R3"]
        Cprec = post["bench"]["B"][f]["C_over_Mb"]
        q = (C - 5.41) * Mb
        qp = (Cprec - 5.41) * Mb
        stored = j["pairs"]["K2"][f]["Q_req_R3_Msun"]
        ch = 1.0 - 5.41 / Cprec
        chs = post["bench"]["B"][f]["required_once"]
        dev = fx["C6"]["c|" + f]["device_delivered_over_Qreq"]
        half = fx["C6"]["c|" + f]["half_over_Qreq"]
        stock = j["pairs"]["K3"][f]["donor_stock_Mb"]
        A5 = norm["sections"]["candidates"]["checks"][1]["measured"]["A5"][f]["value"]
        qmb = C - 5.41
        q_req_json = fx["C6"]["c|" + f]["Q_req_Msun"]
        checks = [
            ("Q_req rounded", q, stored, 1e-6),
            ("Q_req precise vs rounded", qp, q, 1e-5),
            ("charitable", ch, chs, 1e-6),
            ("device fraction", dev,
             fx["C6"]["c|" + f]["device_delivered_Mb"] * Mb / q_req_json, 1e-9),
            ("fold bound", half, fx["C6"]["c|" + f]["dQ_half_Mb"] * Mb / q_req_json, 1e-9),
            ("donor stock", stock, 0.0, 0.0),
            ("share ceiling A5", 5.41 / C, A5, 1e-6),
        ]
        for name, a, b, tol in checks:
            ok = rel(a, b) <= tol if tol else abs(a - b) == 0
            print("%-10s %-18s %.12g vs %.12g  rel %.2e  %s" % (f, name, a, b, rel(a, b),
                                                                "PASS" if ok else "FAIL"))
            if not ok:
                bad.append((f, name))
    print()
    print("C1: %d checks, %d failed" % (7 * 2, len(bad)))
    if bad:
        return 1
    print("C1 PASS")
    print(TERM)
    return 0


if __name__ == "__main__":
    sys.exit(main())
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
