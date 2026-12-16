# QW29_FORM_HALVES — REPORT

**Word: FORM-REPLICATES / FORM-REPLICATES** (canonical / alt), criteria `259cc46ea3`, committed
alone first.

The one-parameter second-argument form is fitted on half A of the sky and validates on the
untouched half B:

**sigma_law^4 = (4/81) G M_ap a0 x 10^(4 beta z(s_q))**

| item | half A | half B |
|---|---|---|
| rows (Model E) | 5,156 | 4,698 |
| beta (coefficient on z(s_q), dex/SD) | **+0.0494** | **+0.0607** |
| SE (pixel jackknife) | 0.0050 | 0.0055 |
| z | **+9.81** | **+11.10** |
| difference z_diff | **(+0.0494 - 0.0607)/sqrt(SE_A^2+SE_B^2) = -1.52** | |

Held-out check (all coefficients held at the A values, applied to B): e_B = r_B - prediction;
slope of e_B on z(s_q) = **+0.0036 (z +1.21)** — no leftover slope. R^2_B with the E_A
coefficients **0.2304** (E_B refit 0.2334; form B alone = 0 by construction).

Controls: K0 full-sample Model E reprint +0.0543 / 0.0037 / z +14.63 / n 9854 PASS; K1
permutation of z(s_q) in Model E_A 0/200 at z >= 5, 0/200 at z >= 3 PASS; T1 twin on half A
(signal in orthogonalised z(lgR)): s_q z +0.64, w z +30.06 — BITES.

Printed: F4 version half A +0.0242 (z +4.32), half B +0.0331 (z +4.94), diff -1.02.

## Reading

- The s_q coefficient is the same on both halves within errors: beta_A +0.0494 vs beta_B
  +0.0607 (diff 1.5 sigma), each half z ~ 10-11 on its own. The effect is not carried by one
  part of the sky.
- In the form: 4 beta_A = 0.198, 4 beta_B = 0.243 -> the effective a0 is raised by a factor
  ~10^(0.20-0.24 z) = ~1.6-1.75 per SD of s_q.
- The held-out slope vanishes (z +1.21): with the A-fitted coefficients the B residual has no
  remaining s_q trend.

Information only: adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
