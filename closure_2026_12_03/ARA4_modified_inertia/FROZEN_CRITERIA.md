# ARA4 — FROZEN CRITERIA: the MODIFIED-INERTIA family, built on the bare law, checked against every constraint

> **The Gaia DR4 wide-binary fit carried NO registered label when this file was written.** The registered primary fit
> of 2026-12-02 (gamma-hat 1.1375 +- 0.0475 canonical, 1.1575 +- 0.0487 alt, 7,416 pairs at 2 to 30 kAU, statistical
> error only) has no systematic error and no label on either footing. Contamination by unseen companions can only raise
> the ratio. Nothing in this lane scores the fit as a pass or a fail, and no sentence here says the data confirm anything.
> kappa = 1/2 FITTED; footings never pooled; rule 6 stays ADOPTED; form B stays the form the record closes on; this lane
> adopts nothing.

Committed ALONE, before anything in this lane is derived or computed. A needed change after that is a dated departure in
`DEPARTURES.md` in this folder, with its reason; this file is not edited.

## 0. The hypothesis (tested, not assumed)

The departure from Newton depends on the test body's own acceleration along its trajectory (modified inertia, MI), not on
a potential. Law: a0 = kappa c sqrt(G rho), kappa = 1/2 FITTED, canonical a0 = 9.36e-11 m/s^2 (rho = rho_DE), alt
a0 = 1.13e-10 m/s^2 (critical density); kernel nu(y) = 1/(1 - exp(-sqrt y)), and its inverse mu with x mu(x) = y.
For circular orbits every MI formulation must give a = nu(g_N / a0) g_N exactly (Milgrom 1994).

## 1. Steps, in order

1. **Record.** What Amendment 8's Route A assumed; how 1.1582 and the 1.09 band were derived; why MI was superseded
   (file:line quotes); every other MI calculation in the record and what killed or parked it.
2. **Literature.** Milgrom 1994 (Ann. Phys. 229, 384), 2011 (Acta Phys. Pol. B 42, 2175), 2022 (PRD 106, 064060) and
   follow-ups; McCulloch / Unruh-type proposals only if they give equations of motion. Every look-up is marked READ (source
   text read) or PROVISIONAL (memory or summary only).
3. **Covariant level.** Whether a covariant LOCAL action exists in print or can be written tonight whose slow weak-field
   limit is an MI formulation, with c_T = c and lensing consistent with dynamics. A nonlocal ansatz is never called a
   local action.
4. **Score** every gate below, with an independent SI re-check of every number and at least two twins.
5. **RESULT.md** leads with one line: family ALIVE (formulation, gates passed, gates not evaluated) or DEAD (the gate
   that killed it and why).

## 2. Gates (ARA2's names and bounds reused; new gates marked NEW)

Every gate gets exactly one of **PASSES / FAILS / NOT EVALUATED**, with a committed script output line or a source
(`path:line`, or a reference marked READ or PROVISIONAL). A gate whose number rests only on a PROVISIONAL look-up can be
PASSES or FAILS only if the record also holds a committed calculation of it; otherwise NOT EVALUATED.

| gate | constraint | rule |
|---|---|---|
| W | Wide binaries 2-30 kAU | **NOT EVALUATED by rule** (no registered label). Print the MI prediction on Amendment 8's own definition (radial and magnitude conventions, both footings, both external fields), the fit lines, and the difference (fit - prediction)/sigma_fit, with no verdict word and no word of support. |
| S1 | PPN gamma, beta | PASSES iff \|gamma-1\| < 2.3e-5 and \|beta-1\| < 1e-4 at 1 AU, from the formulation. |
| S2 | Planetary anomalous acceleration | PASSES iff the anomalous acceleration is below 1.4e-15 m/s^2 at Mars and 7.0e-15 m/s^2 at Saturn on both footings, including the Sun's own motion (Jupiter reflex) and the Galactic field. |
| S3 | External-field quadrupole Q2 / secular anomaly from the Galactic field | PASSES iff the anomalous tidal (quadrupole-like) acceleration gradient \|Q2\| <= 5.2e-27 s^-2 (Park et al. 2026, 2 sigma) on both footings at the prereg primary field 1.778e-10 and alt 2.078e-10 m/s^2, and any secular anomaly is below S2's bounds. |
| S4 | PPN alpha1, alpha2 | PASSES/FAILS only if computed for the formulation; else NOT EVALUATED. |
| R | Rotation curves / RAR | Circular-orbit relation derived exactly; the data word only from the record's committed labelled SPARC score for this kernel at the framework a0 (both footings); else NOT EVALUATED. |
| N (NEW) | Non-circular orbits, vertical dynamics, pressure-supported systems | PASSES/FAILS only from a committed calculation in the record or here against a stated bound; else NOT EVALUATED, with what the formulation predicts. |
| L1 | Lensing consistent with dynamics | PASSES iff the formulation (with its covariant completion, if any) derives that light responds to the same enhanced acceleration as slow matter, i.e. lensing mass = dynamical mass in the MOND regime. FAILS iff the formulation's metric is baryon-sourced only, so lensing mass = baryonic mass while dynamical mass = nu x baryonic. |
| L2 | Galaxy-galaxy lensing data | From the record's scored rows; else NOT EVALUATED unless L1's structural result plus a published measurement (READ) fixes the word. |
| C | Clusters (lensing vs dynamics; X-COP) | From the record's scored rows for MI (quoted); else NOT EVALUATED. |
| G | Gravitational-wave speed | PASSES iff c_T = c is derived for the covariant completion; NOT EVALUATED if there is none. |
| A (NEW) | One covariant LOCAL action | PASSES iff a covariant action, local in time, is in print or written here whose slow weak-field limit is an MI formulation with the kernel above. FAILS iff the only routes are nonlocal in time or no covariant action exists. |
| H1 / H2 | Ghost / gradient instability | From the formulation's action if it has one; else NOT EVALUATED. |
| E (NEW) | Conservation laws | State which energy / momentum / angular momentum are conserved and from what (time-translation, Galilean invariance of the action); words PASSES iff the formulation conserves energy, momentum and angular momentum for isolated systems, by derivation or by a READ source. |
| B | CMB-era | From the record's scored rows; else NOT EVALUATED. |

**Verdict rule.** A formulation is DEAD iff any of S1, S2, S3, L1, C or A FAILS for it (A counts because the owner's
target is a relativistic theory: a formulation with no covariant local action is not that theory). The family is DEAD iff
every formulation examined is DEAD; the line names the first killing gate in the order L1, C, A, S3, S2, S1 and why.
Otherwise ALIVE, naming the formulation, its PASSES gates and its NOT EVALUATED gates. W never enters the verdict.

## 3. Independent SI checks (a second calculation, never a re-run)

- a0 on both footings from kappa c sqrt(G rho) and again from c^2 sqrt(Lambda/32 pi) / c H0 / sqrt(32 pi/3).
- Every planetary / solar anomaly: closed form (exp(-sqrt y) asymptote) and direct numerical evaluation of nu - 1 in
  log space (mpmath).
- The wide-binary MI number: re-derived independently (own code: per-star acceleration magnitude including the external
  field, orientation average) and compared with the record's committed value to 1e-3, or the discrepancy reported.
- Fit distances: (fit - prediction)/sigma_fit computed twice (Python float and exact rationals).

## 4. Twins (planted errors the checks must catch)

- **T1 wrong acceleration argument:** the MI factor evaluated at the external field alone instead of the body's total
  acceleration. The planetary check (S2/S3) must flip to FAILS or the SI check must disagree.
- **T2 wrong kernel limit:** nu replaced by the simple nu (power-law approach to Newton). The planetary check must fail
  its bound (record: power-law kernels fail the Solar System).
- **T3 wrong fit distance:** sign or footing swapped in the W distance; the two-way check must disagree.

Done only if every twin is caught and the clean run passes.

## 5. Standing rules

No home paths, personal names or e-mail addresses. Explicit-path commits; never push; never rewrite history. Never touch
`project_apeiron`, `closure_2026_12_02/`, or `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/` (read only). No
dark-matter particle. At most 4 cores at nice 10. Stop and write what exists at about 75 minutes.
