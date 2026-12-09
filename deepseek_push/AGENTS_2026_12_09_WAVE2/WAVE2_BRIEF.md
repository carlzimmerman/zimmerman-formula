# Wave 2 brief (2026-12-09): the three live questions after the falsification

**State the children must take as given (read the verdicts, do not re-derive):**

- Form B on the committed words: **10 PASSES / 5 FAILS / 2 NOT DECIDED**. The corrected ceiling is
  **11/4/2** (fixing G0b adds one pass; fixing G2 costs G6). 12/3/2 only under P4R1's Pal 4 corner.
  `deepseek_push/AGENTS_2026_12_09/THEORY_SWARM_VERDICT_BATCH3_2026_12_09.md` and
  `..._BATCH4_2026_12_09.md`.
- **Kappa = 1/2 is FITTED.** Channel count (KAPPA_SLIP, KAPPA_DHOST, KAPPA_CLOSURE), non-channel
  structures (KAPPA_ACTION, KAPPA_HORIZON) and two-fluid (KAPPA_TWOFLUID) are all closed. The only
  coefficient-free number on record is 0.460659. Do not propose another kappa derivation.
- **G10c is a robust FAIL** (G10C_BIAS): the inclination channel cannot move the 105-system median
  (predicted -0.012 to +0.009 dex against the observed -0.647/-0.686); the edge-on sample keeps the
  offset (-0.664 for the 105's b/a<0.5 fifth; -0.632/-0.667 for resolved-HI i>=60; SPARC control
  +0.017). Maximum justified shift +0.030 dex, leaving -0.617. The law is falsified on the edge-on
  sample (n=3 resolved, qualified by no primary distances).
- **The only new-physics candidate** is SYNTH2's one-object cold sector (two-channel U(1) order
  parameter, rho_E=|q|). Its kappa claim is withdrawn to FITTED (A2 is dust, eps=0, so the verified
  identity gives kappa=1, not 1/2); its G10c forecast is retracted. Its open tests: K1 (CMB sound
  speed), K2 (phase-key S' at the Sun), K3 (null surface vs Pal 4 / 20 kAU binary).
- **NOGO2 theorem**: over the six recorded families, matter-stable implies neither tide-keyed nor
  kAU-reaching; the minimal assumption to drop is A4 (the key is local and instantaneous); the
  formation-keyed class is the only live structural route, and its first calculation needs a
  1.557-dex Pal 4 / DR4 contrast.

**Rules for every lane (standing):** write only in your own folder under
`deepseek_push/AGENTS_2026_12_09_WAVE2/<LANE>/`; read the files named; adopt nothing; change no gate
word; no network; footings never pooled; kappa = 1/2 and 5.41 are FITTED; Lean only if fully
proven (zero sorry, axioms subset {propext, Classical.choice, Quot.sound}); fabricate no number.
The parent re-runs every script before committing.

## Lane 1 — K1_CMB: the candidate's first kill

Compute the cold sector's sound speed at recombination for SYNTH2's two-channel condensate and
compare it with the record's own CMB cold-sector bound.

- Read `SYNTH2/REPORT.md` (A1, A2), `SYNTH2/synth2_channel.py`, and the CJ1 likelihood on record
  (3732.7558 against LCDM's 3732.7550 with 5.41 fitted).
- Model: one complex order parameter with modulus energy `rho_E = |q| c^2`, background `w = 0`
  exactly (dust), phase current `J^mu = |q| u^mu`; derive the linear perturbation equations for
  the modulus and the phase, the sound speed `c_s^2 = delta p / delta rho` in the synchronous
  gauge, and evaluate at z = 1100 for the 5.41 share and the frozen a0.
- The line: the record's CJ1 cold-sector bound. If `c_s^2` at z = 1100 exceeds it, A1 dies and the
  candidate's kappa premise dies with it. If it passes, give the number and the margin.
- Do not fit anything to the CMB; the comparison is one number against one existing line. Report
  the derivation, the number, the sign, and the verdict. If the model is underdetermined, say
  exactly which premise is missing.

## Lane 2 — G10C_KEY: the new-physics demand from the falsification

The 105 HUDs sit 0.647 dex below the law and the inclination channel is dead. Test whether a new
**key** can suppress the law's boost in those systems while keeping SPARC and the other gates.

- Read `G10C_BIAS/REPORT.md` and its numbers, `HCR1`, `UDP1`, `QMD1`, and the SPARC rows on record.
- Candidate keys (one or two parameters, no more): gas fraction `f_gas`, specific angular momentum
  `j_b`, baryonic surface density `Sigma_b`, or a dimensionless combination. The key multiplies the
  law's boost, `g_obs = g_bar [1 + S(key)(nu(g_bar/a0) - 1)]`, with `S` in [0,1].
- Fit the minimal key to the 105 median and check, on both footings: SPARC (all, faint quartile,
  gas-rich), the 105's edge-on fifth, G1 (Cassini/Sun), G2 (wide binaries), G3 (planets), G5
  (lensing), and the sign of the key in the 105 vs SPARC.
- If no <= 2-parameter key reconciles the 105 with SPARC, report the no-go with the numbers (the
  105 needs a 0.647-dex suppression; what does that do to SPARC's faint quartile at -0.068?). If a
  key works, give its parameters, the residuals, and the gate cost. Do not touch G10c's word; this
  is a candidate only.

## Lane 3 — LEAN_CLOSURE: the certificate of what is true

Write and compile a Lean file that certifies the closure state, not a false all-pass.

- Read `CLOSURE2026.lean`, `NOGO2.lean`, the batch-3/4 verdicts, and `FRZ1.lean`.
- Prove, in the `fable_independent_2026/lean_2026` project (`lake env lean`):
  1. the tally arithmetic 10/5/2 (pass + fail + undecided = 17);
  2. the ceiling swap: fixing G2 costs G6, so the maximum is 11/4/2 (not 12/3/2); a conditional
     form with the P4R1 corner as the only route to 12/3/2;
  3. the G10c bound: the observed -0.647 + the maximum justified shift 0.030 = -0.617 < -0.10, and
     the edge-on fifth -0.664 < -0.10, so no justified correction passes the row;
  4. the kappa identity: `kappa = 1/(1+eps)`, `eps = 0` for dust gives `kappa = 1`; `kappa = 1/2`
     is equivalent to `eps = 1`; no dust source has `eps = 1` at cold velocities.
- Zero proof-term sorry; `#print axioms` subset {propext, Classical.choice, Quot.sound}; a mutant
  file with flipped expectations must exit 1. If a step cannot be fully closed, say which and
  leave it out rather than assume it.
