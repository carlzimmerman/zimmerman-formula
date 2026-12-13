#!/usr/bin/env python3
"""CONTROL C5 -- the donor, read from the witness lane's own member file.

Asserts: the record layout's donor stock is 0.000000 M_b on both footings; the donor's
carrier charge C_don is numerically 0 (< 1e-15); the device patch supply exceeds Q_req;
and the debit matches its own count (ledger residual < 1e-12 M_b) with the charge counted
once. Exit 0 iff all hold.

Run from the repository root:
    python3 -B .../twins/controls/C5_donor.py

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
"""
import json
import sys

TERM = ("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; "
        "adopts nothing; changes no gate word.")
W11 = "qwen_4_push/AGENTS_2026_12_12/QW5_G11A_WITNESS/"


def main():
    j = json.load(open(W11 + "QW5_G11A_WITNESS_results.json"))
    mem = json.load(open(W11 + "QW5GW_MEMBER.json"))
    Mb = j["constants"]["M_b_Msun"]
    supply = 59.5   # QW5_G0B_POST supply_over_Mb (read there; printed here)
    bad = 0
    for f in ("canonical", "alt"):
        q = (j["pairs"]["K2"][f]["C_law_R3"] - 5.41)
        stock = j["pairs"]["K3"][f]["donor_stock_Mb"]
        debit = j["pairs"]["K3"][f]["debit_Mb"]
        cd = mem["C3"]["c|" + f]["c_don"]
        resid = abs(mem["C3"]["c|" + f]["residual_Mb"])
        once = mem["C3"]["c|" + f]["counted_once"]
        checks = [
            ("donor stock == 0", abs(stock) == 0.0),
            ("C_don ~ 0 (<1e-15)", abs(cd) < 1e-15),
            ("patch supply >= Q_req", supply >= q),
            ("ledger residual < 1e-12", resid < 1e-12),
            ("counted once", once is True),
        ]
        for name, ok in checks:
            print("%-10s %-24s %s" % (f, name, "PASS" if ok else "FAIL"))
            if not ok:
                bad += 1
        print("%-10s stock %.6f M_b ; debit %.6f M_b ; C_don %.2e ; Q_req %.6f M_b ; supply %.2f M_b" %
              (f, stock, debit, cd, q, supply))
    print()
    print("C5 %s" % ("PASS" if bad == 0 else "FAIL"))
    print(TERM)
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
