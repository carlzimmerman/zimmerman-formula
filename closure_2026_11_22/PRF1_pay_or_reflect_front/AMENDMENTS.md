# PRF1 AMENDMENTS
A1 (2026-11-23, before any PRF1 number; the exact run had 3/10 cells done after 86 min, ~81 CPU-min per remaining run): a faster arm
prf1b_shells.py computes each candidate's conversion cost in closed form to first order in its own charge,
cost = dq Int_r^inf w'(S_h(<r')/r'^2) dr' with Int S/(x^2 - S) dx = (sqrt S / 2) ln((x - sqrt S)/(x + sqrt S)) per held segment
(the s -> 1 wall is an infinite cost: reflect). Same rule, gates and words. The exact arm (prf1_shells.py) keeps running; if it
finishes, its words govern and any disagreement is reported.
