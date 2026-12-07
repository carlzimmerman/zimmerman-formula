# SBC1 departure D2 (POST RESULT; committed alone before the rerun)

**What run 1 printed** (`sbc1_run1.out`, kept): every item word, and controls K1-K4 and KC PASS, but K5 FAILED on both
footings with "max diff nan dex". As frozen, item 6 therefore reads **GRADER FAILED** (section 4: controls required),
beside its own frozen words FAILS AT 6 on both b (b1: 2 points at Delta <= -0.3 dex; b2: 1 point).

**Cause: a code defect in K5, not in the estimator.** The estimator returns Delta = -inf where 1 + delta g/g <= 0.
At those points both G (b1) and RTS1's blend give -inf, and K5 subtracted them (-inf - -inf = nan).

**Fix (one line of the control only):** K5 compares G and the blend at points where both are finite and q >= 1, and
requires the non-finite points of the two to be the same points. The estimator, every line, threshold and word
definition, and every number of items 1-6 are unchanged. The rerun must reproduce run 1's item numbers exactly.

**Reading, not a word (printed beside item 6):** the Delta <= -0.3 points are the innermost radius of DDO 64
(R = 0.100 kpc; 1 + delta g/g = -6.0 / -6.8 at b1, -0.08 / +0.16 at b2) and, at b1, of UGC 7577 (R = 0.190 kpc,
0.455 / 0.395). There the frozen first-order estimator uses one-sided differences and |delta g/g| >~ 0.5, so it is
outside its own first-order range. RTS1's adopted blend through the same estimator gives the same points and count
(form B's own screen at L* = 25 pc). So item 6's FAILS AT 6 is a property of form B's 25 pc screen on this estimator,
not something the new G adds; at b2 the candidate shifts SPARC far less than form B does (median -9e-13 dex). A
non-perturbative solve of those two inner points would settle them; it is not done here.

The final word (FAILS AT 1, from item 1b) does not depend on item 6. kappa = 1/2 FITTED. Adopts nothing.
