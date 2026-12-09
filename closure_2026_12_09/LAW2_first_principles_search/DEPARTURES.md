# LAW2 departures

## D1 — K1's shuffled twin tied the plant to the shuffled label (after rule 0 had run)

Seen at that point: every rule-0 line (law2_rule0.py output). The shuffled twin re-labelled the rows and then planted
the +2 dex on the *new* labels, so it separated by construction and K1 read FAIL. Fix: the plant follows each row's
original group (`orig`), the labels are shuffled after it. Pass line unchanged.

## D2 — how the one separating pair is read against the frozen action clause (after rule 0 had run)

Seen at that point: every rule-0 line. The pair V4 x V7 (baryonic mass x stellar surface density at r_h) passes the
data test on both footings. Criteria section 1 says a pair counts "only if the pair's members are both computable
from one action's fields". V7 uses the stellar mass alone. A carrier field sees the baryon density, gas and stars
together, so a stars-only density needs a field that couples to stars and not gas. That is the same reduction the
criteria apply to the gas fraction (V6, LAW1 section 3): a state key, or an equivalence-principle violation if
carded. So the pair is read **SEPARATES IN THE DATA, NOT AN ACTION VARIABLE**, and its family is closed at that
clause, not searched. Beside that (diagnostic, sets no word), `law2_pair_diag.py` shows what switching the boost off
on the pair's lift side would do on the measured rows. With the Sigma_b version of V7 (M_b in place of M_star, which a
carrier can see), the pair is re-tested under the same rule; that line is also printed.
