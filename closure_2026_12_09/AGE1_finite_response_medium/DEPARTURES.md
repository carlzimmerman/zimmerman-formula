# AGE1 departures (append-only; each committed alone before it is used)

## D1 (2026-12-09, written AFTER the main run's numbers were seen): the tau-scan null is looser than section 7 says

`age1.py`'s tau scan counts a grid tau as "MOVES" when the HUD lift is >= 0.10 dex and the faithful PD1 G10a passes.
It does NOT apply the G10b test or A6, and it scans a GLOBAL tau only (the per-body taus TD / TO / TL / TK were not
scanned as a scale factor). The windows it prints are therefore UPPER bounds on the MOVES window, and the chance
numbers upper bounds on the look-elsewhere chance. No code is changed; the result file says so beside every number.
This cannot raise any word (the scan only drops words).

## D2 (2026-12-09, AFTER the main run's numbers were seen): G2 / G1 / G3 / G6 / G9 for TO by analytic bound

Section 5 asks for KMS1's machinery for taus whose member MOVES or CLOSES. Pre-null, one member moved (alt,
M2c / ramp / TO); after the frozen red team it dropped (5 of 20 draws), so the words are NO / NO and no G2 grade enters
any word. KMS1's own heavy run is live on this machine (its K0 stage), so AGE1 does not start a second copy of
MUT1's Solver. Instead `age1_bounds.py` computes KMS1's screen S = 1 / (1 + (v tau / r)^2) for tau = TO at the DR4
pairs (r <= 1 pc, Mt 0.5-3 Msun, v 180 / 229.8 / 280 km/s), at the Sun (planets, 1-10 AU), at Pal 4 (v 50 / 150 km/s,
r <= 25 pc), and maps it with KMS1's frozen rules: S_max <= 1e-3 at every pair reads as KMS1's tau -> infinity limit
(G2 (N) PASSES, G2 (B) FAILS); S <= 0.02 at Pal 4 reads G6 PASSES; the Sun's S bounds G1 / G3 / alpha1 / alpha2.
Labelled "bound, not KMS1's card" everywhere.
