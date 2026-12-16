# QW31_FORMSHAPE — REPORT

**Word: FORM-LINEAR-ADEQUATE / FORM-LINEAR-ADEQUATE** (canonical / alt), criteria `13b879e891`,
committed alone first.

Is the shape of the s_q dependence linear in s_q (QW29's one-parameter form), or does some
nonlinear transform predict the untouched half better? **No alternative clears the bar.**

| shape | k cols | R^2_A | R^2_B | dR^2_B vs linear |
|---|---|---|---|---|
| **linear** (s_q) | 1 | 0.2350 | **0.2304** | 0 |
| logit | 1 | 0.2311 | 0.2213 | -0.0091 |
| sqrt | 1 | 0.2287 | 0.2231 | -0.0073 |
| square | 1 | 0.2352 | 0.2286 | -0.0018 |
| step (median_A) | 1 | 0.2237 | 0.2171 | -0.0133 |
| hinge | 2 | 0.2354 | 0.2298 | -0.0007 |
| deciles | 8 | 0.2370 | **0.2318** | **+0.0014** |

Base-only (no s_q term) R^2_B = 0.2104 -> the linear term carries +0.0200.

Controls: K0 = the linear baseline reproduces QW29 exactly (beta_A +0.0494 / 0.0050 / z +9.81;
beta_B +0.0607 / 0.0055 / z +11.10; R^2_B 0.2304) PASS; T1 planted step twin bites
(R^2_B linear 0.2012, step 0.2196, d +0.0184). Both footings identical.

Departures: D1 — the ninth decile indicator is degenerate (s_q = 1 for >10% of the groups), so
the deciles design has 8 columns (see DEPARTURES.md).

## Reading

- The linear z(s_q) term is the adequate shape: every smooth alternative is worse out-of-half
  (logit -0.0091, sqrt -0.0073, square -0.0018, step -0.0133, hinge -0.0007).
- The flexible deciles reference (8 columns) improves held-out R^2_B by only +0.0014, below
  the frozen 0.003 bar: the relation does not hide a materially better nonlinear shape.

Information only: adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
