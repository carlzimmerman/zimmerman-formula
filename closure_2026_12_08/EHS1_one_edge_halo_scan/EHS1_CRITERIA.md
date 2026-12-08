# EHS1 frozen criteria: one common halo edge r_e = f x r_ta on G11a's KiDS stack

2026-12-08. Committed alone, before any EHS1 script or number. kappa = 1/2 and 5.41 FITTED. Footings (canonical a0
9.3603e-11, alt 1.1312e-10) never pooled. The law is nu = 1/2 + sqrt(1/4 + 1/y). Cold dark energy is a gravitating
field component, never a particle. No new fetch. **Information only: adopts nothing; changes no gate word.** Rule 6 and
P9 stay ADOPTED; G11a and G0b stay FAILS.

**Post hoc, not blind.** Both fails that motivate the lane were read first (EFG1, `efg1.out` lines 4-8, g_ext 0):
- rule 6 (halo ends at R_set 51-105 kpc): G1M +0.142 / +0.139 dex (+6.2 / +6.0 sigma), G3M -0.316 / -0.317 (-8.6);
- the law to every radius (KRR1 form A): G100-G1M inside, G3M -1.457 / -1.498 dex (neighbours' unbounded halos).
The stack seems to want the law's own halo to about 1.1 Mpc and ended before about 1.3 Mpc; r_ta is 0.69-1.41 Mpc
(FBR1). The question: does ONE edge fraction f fit all five groups?

## Step 0, record check (done before this file)

`git log origin/main` and the closure folders hold no scan of one common edge f x r_ta applied to the lens, every
neighbour and the host with the law's unscaled halo. Nearest: TAE1 (origin b45294a39c / 9d310f9d8c) moved the edge of
rule 6's layout and CRL1's two-halo term for the lens on ISO1's harness (lambda 0.5-5): different harness, different
halo, neighbours not cut. KRR1, FBR1, OSK1, TAS1, EFG1 do not count (as stated in the brief). CFG16 / CFG644 / CFG801
cut other layouts (switch / settled edges) on older harnesses.

## 1. Harness

EFG1's (`closure_2026_12_08/EFG1_external_field_on_g11a/efg1.py`, origin 7e7dc56105): KRR1 with A2's a1 line patched,
rule 6 layout nodes from RGK1 (`rgk1_layout.npz`, z node 0.3), variant c, CENTRAL corner (dall 0.095, CENTRAL IMF
shift, c_F 0.013, a1 neighbours), KRR1's grader (group pass |A - 1| <= 2 sigma; chi^2 over 48 points). Model "A"
(the law, form A) is the carrier; isolated (g_ext 0) for the graded rows. Both footings, never pooled.

## 2. Layout

For every halo in the stack (each lens mass in the stack, every a1 neighbour, the host at 3 M_g), with x = r / r_M:
- x_ta from the RGK1 node nearest its log M_b (variant c, z 0.3), x_e = f x_ta, the SAME f for all;
- inside x_e: M = M_b (1 + M_ph(x)), M_ph(x) = sqrt(1/4 + x^2) - 1/2 (the law's halo, unscaled);
- **variant N:** beyond x_e nothing (M constant);
- **variant D:** beyond x_e the remaining supply R = max(X - M_ph(x_e), 0), X the node's supply (59.49 / 59.50 M_b),
  laid as rule 6's reference dust: M_b R (C(x) - C(x_e)) / (C(x_ta) - C(x_e)), C(x) = m_nfw(min(x, x_ta) / x_s), so it
  is all placed by x_ta. For f >= 1 (x_e >= x_ta) there is no room: D equals N (stated, not a departure).

**Frozen grid:** f in {0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 0.9, 1.1, 1.3, 1.5}.

## 3. Rows (per footing, per variant, per f)

- logA and sigma for G100, G200, G300, G1M, G3M; chi^2 / 48 and p;
- the phantom charge inside r_e, M_ph(x_e) in M_b, for each of the four B21 lens bins at CENTRAL masses: isolated, and
  at frozen actual ambient fields g_ext 0.01, 0.014, 0.02 a0 (EFG1's PhantomTable, e_N = g^2 / (1 + g)), against
  SWE1's supply 59.49 / 59.50 M_b (origin fc0ce530b3). The charge rows are bookkeeping; the graded stack is isolated.

## 4. Words (per footing, per variant)

- **ONE EDGE FITS ALL FIVE GROUPS:** some grid f with all five groups inside 2 sigma.
- **FITS INSIDE 1.1 MPC ONLY:** not the above, and some grid f with G100, G200, G300, G1M inside.
- **NO EDGE FITS:** neither.
- **Best f:** among f meeting the word's condition (five, else four inner), the smallest chi^2; for NO EDGE FITS, the
  smallest chi^2 overall.
- **Beside each, at the best f:** WITHIN SUPPLY iff M_ph(x_e) <= X in all four lens bins, else EXCEEDS SUPPLY. Primary
  at g_ext 0 (the graded layout); the same word also printed at 0.01, 0.014, 0.02 (information).
- chi^2 is reported, not used for the word.

## 5. Controls (all must pass, else NOT EVALUABLE)

- **K0:** EFG1's rule-6 row (model B, R6cX, g_ext 0) and form-A row (model A, no edge) reproduced from this harness:
  chi^2 within 1e-6 relative of `efg1.json` R1|f|g0 and R2|f|g0, both footings.
- **K0b:** the edge layout with f = 1e6 reproduces the form-A row within 1e-6.
- **MUTATE:** the lens alone cut at x_e, neighbours and host left unbounded (form A), variant N, at each footing's best
  f. It must bite: G3M logA at least 0.30 dex below the main row's (model up), both footings. (Expected from the physics:
  EFG1 places the G3M fail in the neighbours' unbounded halos.)
- **Lean:** `EHS1.lean` certifies the word map from the printed nsig (x 1000, integers) per f, group, variant and
  footing, plus the supply word from the printed charges (x 100); exit 0. `EHS1_MUTATE.lean` plants one false number
  that changes a word; it must exit 1. Certifies bookkeeping only.

## 6. Information stage 2 (no word)

Carry each footing's best f (variant N) to G13a's outer band by TAS1's analytic route (closed-form projection at the
bin centres 0.15-3 Mpc, TAS1's 8 log bins; outer band 1.42-3 Mpc): on M3's median cluster (r_ta 7.85 Mpc, M_ta 9.6e14
Msun, M_b = M_ta / 6.41) the ratio of DeltaSigma of the law's halo cut at f r_ta to the uncut law halo, per bin. No
grader run, no Z, no word.

## 7. Run

One script `ehs1.py`, run once, one thread, under `nice -n 15`; outputs `ehs1.out` / `ehs1.json`; then `RESULT.md`.
Any change after this file is a numbered departure in `DEPARTURES.md`, committed before the number it touches.
