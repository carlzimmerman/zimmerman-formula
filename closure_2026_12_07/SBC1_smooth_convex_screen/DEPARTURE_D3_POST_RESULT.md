# SBC1 departure D3 (POST RESULT; committed alone after run 2, no rerun)

**What run 2 printed** (after D2): every item number and word identical to run 1 (diff outside the K5 and exit lines:
none). Controls K1-K4 and KC PASS. K5 still FAILS on both footings, now with a finite reading: L* = 0 gives
max |Delta| 0.0e+00 (passes) and the non-finite points coincide (1 point; passes), but at b1 G and RTS1's blend differ
by max 1.2e-04 dex (canonical) / 1.3e-04 dex (alt) where both are finite and q >= 1, against the frozen 1e-6 dex.

**Cause: the frozen known answer of K5 was mis-specified (by this lane, in the criteria), not a defect in the code or
the estimator.** G = c_G K L*^2 b^2 q^6 / (1 + q^4) approaches RTS1's large-q stiffness K L*^2 b^2 q^2 / 4 only as
1 - 1/q^4 + ...: at q = 1 it is one half of it, at q = 10 it differs by 1e-4. "Agree within 1e-6 dex wherever q >= 1"
was therefore never the answer a correct grader should give; the threshold would have needed q >~ 30 or so for a
1e-6 relative agreement in the stiffness, and the estimator's dex shift is not the stiffness ratio in any case.

**Word, as frozen (section 4: controls required, GRADER FAILED otherwise):** item 6 reads **GRADER FAILED** on both b,
as it did in run 1 under D2's reading. The item-6 numbers and the script's own item-6 words (FAILS AT 6 on both b;
b1 2 points, b2 1 point at Delta <= -0.3 dex) are printed beside as a reading, not a word. No control is re-specified
and nothing is rerun: re-specifying K5 after seeing its value would be tuning a control to pass.

**Final word unchanged:** FAILS AT 1 on both b (item 1b, soft-side Hadamard), which no item-6 word can move. Item 5 and
items 2-4 have their own controls (K3, K4, KC, K1, K2), all PASS.

kappa = 1/2 FITTED. Adopts nothing.
