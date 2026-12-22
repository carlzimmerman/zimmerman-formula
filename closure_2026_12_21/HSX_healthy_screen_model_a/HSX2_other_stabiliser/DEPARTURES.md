# HSX2 DEPARTURES (from CANDIDATES.md and the frozen file)

D1. **S-b1 expectation wrong, recorded, not hidden.** CANDIDATES expected NO-GO for every lambda(k) of k alone with a
clock-borne charge, from the ratio |Pi_B2|/H0^2 at one k. That estimate left out form B's own K(Q) mass in B2: it caps the
B2 rate below k ~ mu_K, so B2 needs lambda only above mu_K, where the FRW clock mode is stable (the law is filtered on the web).
The pointwise test (hsx2.py section 5) finds no k where B2's need exceeds FRW's allowance. A first power-law scan, run before
the pointwise test and with the unfiltered web slope, reported no power n <= 40; it was replaced by the pointwise test with
model A's own web filter (l_hi = 30 pc). Both runs are in the lane's history; only the second is in hsx2.out.

D2. **Grading line for B2.** The frozen file passes the unfiltered theory's bounded rate as the record's class. Here a
stabiliser passes B2 if its largest rate is at most that class rate (printed also at 3 times it). The split "new mode against
local clumping" in CANDIDATES was not applied as a separate line: after D1 no new mode of a stabiliser grows in B2 above
the charge mode's own small-k rate (S-b2 0.49-0.54 of class; S-b3 0).

D3. **Growth machinery.** CANDIDATES allowed an approximation (SHO30's constant-lambda reduction at the instantaneous
lambda) if no sympy reduction were obtained. A reduction was obtained (section 6: the (D_i K)^2 term added to SHO30's
action, lapse and shift eliminated, equal to SHO30's equations at ls = 0, residual [0, 0]). It is integrated in first-order
(momentum) form; the law's key is solved by two fixed-point passes per state instead of SHO30's integrated delta.
Control: constant lambda through the new code gives SHO30's 1.000 (law off) and 1.35 (lambda 1e-4, k 0.05) at z = 2.
n >= 2 uses the same per-mode reduction with ls a function of time (the term carries no time derivative of ls).

D4. **B2 inputs.** SFR1's tabled charges are at 6.49 / 7.50 kAU (binaries) and 6.978 kAU (Sun, both footings); model A's
alt length is 7.234 kAU. The alt Sun charge is read at 6.978 kAU; the filter length used is model A's. Charges are not
recomputed at 7.234 kAU.

D5. **beta and the PPN alpha1 formula** (c_T^2 = 1/(1 - beta); alpha1 = -4 alpha at lambda = beta = 0) are taken from the
khronometric literature (Blas-Pujolas-Sibiryakov) as premises, not derived here.

D6. **Not computed** (listed in RESULT): moving bodies and the static limit of a clock-borne carrier in the frozen model
(it does not reproduce form B's static limit with K(Q)); CMB peaks; strong coupling of a high-order (D^n K)^2 term;
non-linear stability; G11b, G12, G15, G16; recomputation of G1, G2, G6 for S-a (its health already fails).

D7. **Literature (S-x)** read on the web only through a search summary, not full texts: Langlois-Mancarella-Noui-Vernizzi
(arXiv 1802.03394) and Takahashi-Kobayashi (arXiv 1708.02951): mimetic / DHOST dust with higher-derivative terms carries a
gradient instability or a ghost-like mode coupled to matter. It agrees with S-a and the control C0; it was not used for any
number.
