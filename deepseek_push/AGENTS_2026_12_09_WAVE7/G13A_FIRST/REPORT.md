# G13A_FIRST — the cluster outer shear from the cold sector's charge profile plus the self-gravity band-pass

**RESULT (no gate word changes): G13a stays FAILS. The charge profile is the best route the row has had
— it moves the outer miss from +4.41 / +4.07 to +3.41 / +3.06 on the record's own KiDS-1000 cell and
from +3.66 / +3.38 to +2.64 / +2.54 on KiDS-Legacy — but the top of its justified bracket (1.211 in
pred) sits below the 1.228 the KLC1 line needs, so no repair can be claimed. The band-pass cannot supply
the balance: at the cluster outskirts q = g_self/g_ext ≈ 0.17, so S(q) is 0.79 with g_ext = a0 and 0 with
the record's EFE value; the first reading overshoots by 7.5–10.6 σ, the second is the charge-only
reading above.**

Written 2026-12-09, lane 2 of Wave 7. kappa = 1/2 and 5.41 are FITTED. Footings never pooled. Cold dark
energy is the record's gravitating field component, never a particle. No network. **Adopts nothing; changes
no gate word.** Form B, rule 6 and P9 stay ADOPTED.

- Code: `g13a_first.py` (all numbers, re-runnable; exit 0, every check PASS).
- Outputs: `g13a_first.out`, `numbers.json`.
- Lean: `G13A_FIRST.lean` (exit 0, zero sorry, axioms ⊆ {propext, Classical.choice, Quot.sound}),
  `G13A_FIRST_axioms.lean` / `.out`, `G13A_FIRST_MUTATE.lean` (the flipped bracket theorem: exit 1).

---

## 1. What is actually computed

Form B's charge is locked to the baryon current (`J^mu = |q| u^mu`, `grad_mu J^mu = 0`), so in a cluster
the charge density is the baryon density at 5.41 charge per baryon. The lane carries four readings of that
profile, all built from committed inputs only:

| id | charge profile | what it is |
|---|---|---|
| **S1** | rho_X = 5.41 rho_b, C* gas shape ("P": beta-model, measured r^-3 outskirt beyond 2.2 R500), cut at 3 Mpc | the retained baryons in the committed C* shape |
| **S1t** | the same r^-3 tail carried to the cluster's own r_ta (LFX1's committed `rta_mpc`, M3 median 7.85 Mpc) | the charge to the system's own boundary |
| **S2** | F1's `cold_mass`: NFW c* = 0.40 against the self-consistent R200c of Mb(1 + 5.364), rescaled to 5.41 | the record's settled component (CFG949 / L187) |
| **G0** | 5.41 rho_b without the r^-3 outskirt | a shape bracket |

`baryons = 1.2 x gas` (f* = 0.20, F1's primary), `Mgas500`, `R500`, `z` and the offsets are the committed
per-cluster values (`x2_replay_percluster.npz`), the data are X7's (KiDS-1000) and KLC1's (KiDS-Legacy)
per-cluster stacks, and the "measurement" is the same A_band estimator the graders use
(`A = sum w D / sum w P`, `w = 1/E^2`, OUTER = bins 6–7 = 1.42–3 Mpc, MID = bins 3–5 = 0.56–1.18 Mpc).

**The comparison is anchored on the record's own charge profile.** Every prediction is read as
`pred_X = pred_record x (sum w P_X / sum w P_ZN1)`, where P_ZN1 is the record's own native z = 0 profile
(ZN1 / `zn1_def.py`: fair-share M200 from the baryon profile, the simulated ln M(x) shape, fc = R/(1+R), a
power-law tail to r_ta). The grader's template normalisation cancels exactly; the only quantity measured is
the profile change. `pred_record` is the committed 1.037557 / 1.019302 (KLC1) and 1.040287 / 1.021575 (ZN4).

## 2. The profile integral

Median M3 cluster (i = 13: Mgas500 = 2.92e13 Msun, R500 = 0.988 Mpc, z = 0.29, r_ta = 7.07 Mpc):

| M_X(<R) [Msun] | 0.5 Mpc | 1.0 | 1.711 | 2.488 | 3.0 |
|---|---|---|---|---|---|
| S1 (r^-3, 3 Mpc cut) | 8.12e13 | 2.10e14 | 4.01e14 | 6.09e14 | 7.27e14 |
| S1t (r^-3 to r_ta) | 8.12e13 | 2.10e14 | 4.01e14 | 6.09e14 | 7.27e14 |
| S2 (settled NFW, truncated at R200c = 1.28 Mpc) | 5.65e13 | 1.90e14 | 2.85e14 | 2.85e14 | 2.85e14 |
| baryons alone (S1) | 1.50e13 | 3.89e13 | 7.40e13 | 1.13e14 | 1.34e14 |

The r^-3 tail dominates the outer integral: **45 % of the charge inside 3 Mpc lies beyond 1.7 Mpc**, and the
mean surface density it projects is what the G13a band measures.

**Closed form (K3, and the Lean file).** For `rho = rho_m (R_m/r)^3` the profile integral and projection are
`M(<R) = 4 pi rho_m R_m^3 ln(R/R_m)` and `Sigma(R) = 2 rho_m R_m^3/R^2`, so
`DeltaSigma(R) = (2 rho_m R_m^3/R^2)(2 ln(R/R_m) - 1)` — the excess **rises** outward relative to any
steeper profile (`DS2/DS1 = (R1^2/R2^2)(2L2-1)/(2L1-1)`), which is the shape the G13a data show (RTG13's
SI ratio 1.55 → 2.21). At 3/5/10 Rm the closed form matches direct quadrature to 2.6e-3.

**The measurement itself is reproduced exactly.** The lane's M3 stack at 1.711 / 2.488 Mpc is
49.82 / 41.98 Msun/pc^2, equal to RTG13's committed values to 2e-16 (K1). The record's own model for the
same profile ("ZN4's shape at M3's median", RTG13's committed 32.05 / 18.99) sits 0.826 of this lane's ZN1
re-implementation; that 17 % offset is carried as a bracket in section 5, not adopted.

## 3. The stacked outer amplitude and the Z

Model / ZN1 stacked ratios in the OUTER band (109 clusters; h 0.672 / h 0.686):

| reading | ratio | pred on KLC1 (1.0376) | Z KLC1 | Z KiDS-1000 (pred 1.0403) |
|---|---|---|---|---|
| S1, Newton | 1.1128 / 1.1210 | 1.155 / 1.143 | **+2.64 / +2.54** | **+3.41 / +3.06** |
| S1t, Newton | 1.0819 / 1.0907 | 1.123 / 1.112 | +2.92 / +2.75 | +3.68 / +3.31 |
| G0, Newton | 1.1024 / 1.1096 | 1.144 / 1.131 | +2.73 / +2.65 | +3.43 / +3.20 |
| S2, Newton | 0.9353 / 0.9219 | 0.970 / 0.940 | +4.25 / +3.92 | +4.98 / +4.73 |
| S1, AQUAL on total (S = 1) | 2.577 / 2.624 | 2.674 / 2.675 | −10.63 / −7.84 | −9.51 / −9.55 |
| S1, band-pass switch (g_ext = a0) | 2.567 / 2.573 | 2.663 / 2.623 | −10.54 / −7.49 | −9.43 / −9.12 |
| S1, band-pass on baryons | 1.779 / 1.783 | 1.846 / 1.818 | −3.40 / −2.03 | −2.47 / −2.50 |
| baryons only, band-pass (no charge mass) | 0.170 / 0.171 | 0.176 / 0.175 | +11.19 / +9.11 | +11.74 / +11.03 |

**The requirement.** To reach |Z| = 2 the prediction must rise by `pred_needed/pred_record − 1`:
**+18.3 %** on KLC1 h0672 (`1.227902 / 1.037557`) and **+27.3 %** on the record's KiDS-1000 cell
(`1.324008 / 1.040287`). The best charge profile delivers **+11.3 % / +12.1 %** (S1) and +8.2 % / +9.1 %
(S1t). The profile undershoots the line by 7.0 percentage points on KLC1 (0.6 σ) and by 16 points on
KiDS-1000 (1.4 σ).

**The 0.5–1 Mpc band is worse, not better.** On ZN4's G-MID-T3 cells (record +2.17 / +2.54) the charge-only
reading gives r = 0.741 / 0.747, pred 1.244 / 1.232, **Z +3.78 / +4.03**. The r^-3 charge moves mass from
0.5–1.2 Mpc to 1.7–2.5 Mpc: it repairs the outer *shape* and breaks the middle one. The profile route does
not fit both bands at once.

## 4. The self-gravity band-pass, and why it cannot be the mechanism

`q = g_self(R)/g_ext`, `S(q) = q^8/(q1^8+q^8) x q2^8/(q2^8+q^8)`, q1 = 0.16, q2 = 4. The lane's own
g_self (Newton, baryons + charge) at M3's bin centres is 6.5e-11 … 1.6e-11 m/s², i.e. **0.17 a0 at
2.49 Mpc**. Median q and S per bin (0.18, 0.26, 0.38, 0.56, 0.81, 1.18, 1.71, 2.49 Mpc):

| g_ext | q at 1.71 / 2.49 Mpc | S at 1.71 / 2.49 Mpc | reading |
|---|---|---|---|
| a0 = 9.36e-11 | 0.240 / 0.170 | 0.963 / 0.624 | boost ON: pred 2.66, Z −10.5 |
| a0/10 | 2.40 / 1.71 | 0.983 / 0.999 | boost ON: pred 2.66, Z −10.5 |
| record EFE 7.31e-14 | 308 / 218 | 0 / 0 | boost OFF: the charge-only row above |

So the band-pass has **two regimes and both fail**: S ≈ 1 adds the full AQUAL boost on top of the charge
mass and overshoots G13a by 7.5–10.6 σ; S = 0 leaves the charge-only prediction, which undershoots by
0.6–1.4 σ.

**The one external field that lands on the line is fine-tuned, not predicted.** The S that would just reach
|Z| = 2 is 0.048 (KLC1 h0672), 0.052 (h0686), 0.109 (KiDS-1000 h0672), 0.084 (h0686) — a *small* boost
admixture. With n = 8 that is q = 0.11–0.13, hence g_ext = 1.3–1.45e-10 m/s² = **1.4–1.55 a0**: 15× the
MOND scale and 3.7 orders of magnitude above the record's own external-field estimate (7.3e-14). Between
that value and the record's, the model jumps from a 3–4 σ overshoot (S ≈ 0.5 at g_ext = 1e-10) to no boost
at all. **Cluster outskirts are not self-gravity screened**: their g_self (~0.2 a0) is inside the same
window as a dwarf galaxy's inner curve, so a band-pass calibrated to give SPARC a full boost must give the
cluster outskirts one too — and then the charge mass and the boost double-count.

## 5. The bracket: shape x hydrostatic aperture x miscentering

OUTER, model/ZN1 ratio, canonical h0672 (the ratio is footing-free for the Newton charge models):

| variant | ratio |
|---|---|
| S1, R500 x 0.94 (hydrostatic +20 % mass) | 1.1672 |
| S1, R500 nominal, offsets x 0 | 1.0833 |
| **S1, nominal (R500, measured offsets)** | **1.0819** |
| S1, offsets x 3 | 1.0716 |
| S1, R500 x 1.077 (hydrostatic −20 %) | 0.9865 |
| G0, nominal | 1.0564 |
| S2, nominal | 0.9353 |
| S2, R500 x 1.077 | 0.8320 |

The bracket spans **0.832 to 1.167**, i.e. pred 0.863 to 1.211 on KLC1 h0672. **Its top (1.211) is below
the 1.2279 the line needs**; the hydrostatic and miscentering legs move the nominal S1 ratio by −8.8 % to
+7.9 %, the charge shape by −13.6 % (S2) to −2.4 % (G0). The decisive term is the charge shape — r^-3
retained vs the settled NFW — not the hydrostatic bias and not miscentering (the catalogue offsets are
~0.002 deg, worth 1 %).

The one thing that would cross the line is the 17 % normalisation offset between this lane's ZN1 and
RTG13's committed "ZN4 shape at M3's median" (factor 0.826): with it, S1 reads pred 1.398 / 1.401 and
Z +0.52 (KLC1) / +1.34 (KiDS-1000) — a pass on both. The lane does not adopt it: RTG13 and DR6 both call
those numbers "a side calculation, not the grader's number", and the offset is a calibration of this
lane's re-implementation, not a profile variant. It is carried as the named debt below.

## 6. The kill, and the word

The pre-registered kill: *if the profile undershoots KLC1 by more than the justified bracket, G13a stays
FAILS.* The profile's own justified bracket tops out at pred 1.211 on KLC1 h0672, below the 1.2279 the line
needs, and at 1.214 on KiDS-1000 h0672, below 1.3240. **The profile undershoots KLC1 by more than the
bracket: the kill fires. G13a stays FAILS.**

What the lane adds, without moving any word:

1. **The row is profile-limited, not law-limited.** The charge profile is worth +11 % of the +18/+27 %
   needed. That is the largest *derived* change the row has had, and it lands where OSK1's fitted
   multiplier landed (m-hat 1.454 gave +2.59 / +2.34 on KiDS-1000; the charge profile gives +3.41 / +3.06
   there and +2.64 / +2.54 on Legacy) — but it is derived from 5.41 and the baryon profile rather than
   fitted, and it does not depend on a multiplier that OSK1 itself showed to be inadequate on KiDS galaxy
   lensing.
2. **The remaining gap is the outer charge normalisation**, and the record owns two readings of it that
   differ by 17 %: the r^-3 retained profile (this lane's S1) and the settled/ simulated shape (ZN1, S2).
   That single number is now the datum that decides G13a.
3. **The band-pass is not the mechanism.** Its q window puts cluster outskirts fully inside the boost,
   where the charge mass and the boost double-count and overshoot by ~10 σ; switching the boost off leaves
   the charge-only row short by 0.6–1.4 σ. Any future form-B cluster statement has to say which of the two
   it is, and the record has no datum that decides g_ext at cluster outskirts.
4. **No multiplier can be tuned to hide this**: the charge-only reading and the S = 1 reading differ by a
   factor 2.6 in pred, and both are fixed by the same two constants (5.41, q1/q2).

## 7. What would settle it

- **The outer charge/baryon profile at 1.4–3 Mpc, for the same M3 sample**: a stacked SZ or X-ray gas
  profile to 3 Mpc, or a WL profile from an independent survey (DES, HSC, Euclid), normalised the same way.
  The r^-3 tail's amplitude at 2–3 Mpc is the deciding number; 17 % decides the row.
- **g_ext at cluster outskirts**, to say whether S is 0 or 1 there. A measured external-field estimate for
  the M3 clusters (neighbour catalogue, as Chae+21 do for galaxies) would do it.
- Not needed: more multiplier variants. OSK1/CRL1/TAS1 closed those; this lane shows why they could not
  work — the profile's shape, not its normalisation, is what the data reject.

## 8. Files

- `g13a_first.py` — everything above, from committed inputs, one process, ~50 s.
- `g13a_first.out` — the run log; `numbers.json` — every number, including the per-bin tables, the q/S
  table, the bracket, the two Z tables (central anchor and RTG13 anchor) and the MID band.
- `G13A_FIRST.lean`, `G13A_FIRST_axioms.lean/.out`, `G13A_FIRST_MUTATE.lean` — the algebraic core
  (profile integral, two-radius shape identity, band-pass bounds and edges, and the requirement/bracket
  arithmetic), zero sorry, axioms clean, mutant bites.
- `lean_path.txt` — the LEAN_PATH used (the repo's local Mathlib build; no network); `run_lean.sh`
  recompiles the three Lean files and re-checks the mutant's exit 1.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing; changes no gate word.
