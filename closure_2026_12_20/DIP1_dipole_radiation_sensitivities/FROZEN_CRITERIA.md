# DIP1 — FROZEN CRITERIA (written before any script, Lean file or number)

**Question.** PFT1 (2026-12-19) tested the preferred frame of the CONE1 khronon window against the Solar System, BBN,
the gravitational-wave speed and weak-field binary-pulsar radiation, and passed all four. It left one item NOT
EVALUABLE: dipole radiation, which needs the sensitivities of compact bodies (how a body's mass depends on its speed
through the preferred frame). It also transferred the strong-field pulsar bounds with sensitivities set to zero. Binary
pulsars are the classic way a preferred-frame theory dies. DIP1 asks:

- How large are the sensitivities of neutron stars and white dwarfs in the khronon + P realisation?
- Does the dipole radiation they source exceed the measured orbital-decay bounds?
- Does the difference in fall of a neutron star and a white dwarf exceed the triple-system bound on the strong
  equivalence principle?

Both candidates are tested: CONE1's subluminal one (β = 1e-3, η = 1.25 γ_L, γ_F = γ_L, μ_K = 0, L★ = 24 pc) and SPC1's
superluminal causal one (same, with η = 0.99 γ_L).

Information only. Adopts nothing; no gate word moves. Frozen v3s κ = 1/2 stays FITTED. The law, a0 and κ are untouched
(CONE1 C6). Canonical (9.360324825027975e-11 m s⁻²) and alt (1.1312035414413022e-10 m s⁻²) footings are computed
separately and never pooled. Nothing here is for or against string theory.

## Order of work (each step committed before the next)

1. This charter, alone.
2. Addendum A1, alone, before any script or number: the literature read at source (formulas with equation numbers, the
   pulsar systems and their measured numbers), the exact calibration targets, and the third mutation.
3. The script, before its first run in the repository.
4. The graded run, the mutation runs (separate `_MUTATE_` outputs), the Lean certificate and its false twin.
5. The result note.

## Machinery

PFT1's committed `pft1_frame.py` (which executes C5's `c5_health.py` unedited up to its H4 block): the 10-field
quadratic action matrix, `respond`, `ppn`, the backgrounds (a) record convention and (b) local saturation, and the
radiation solver. Functions are taken by executing the committed source with its graded loops skipped; no formula in
them is edited. The blob must equal HEAD.

## Two parts

**Part K (khronon sector; literature premise P-K).** LVUV1 H1 maps the candidate's khronon sector onto the healthy
Hořava (BPS) variables λ = 1 + β, ξ = 1, α = 0, i.e. the khronometric corner α = β_kh = 0 with λ' = β. Premise P-K, to be
read at source in A1: in that corner, with λ' generic, the sensitivities of compact bodies vanish, so the khronon sector
alone sources no dipole radiation and no strong-equivalence violation at leading post-Newtonian order. If A1 finds that
the sources do not say this, Part K is NOT EVALUABLE and the best word available is the leading-order one.

**Part P (P sector; computed here).** The P field mixes with the lapse and gives scale-dependent preferred-frame
effects (PFT1). Its contribution to a body's sensitivity is computed at leading order from the velocity dependence of
the body's gravitational self-energy:

- For a source moving with velocity v through the preferred frame, the self-interaction at wavenumber k is
  L(k, v) = −½ c(v)ᵀ M(ω = k·v, k)⁻¹ c(v), with c(v) the full matter coupling vector (T⁰⁰, T⁰ⁱ, Tⁱʲ to order v²).
- κ(k) is the v² coefficient of L(k, v)/L(k, 0), averaged over the three directions of v, minus the same quantity for
  the P-free reference with α = 0 at the same λ' (which carries the Lorentz kinematics only).
- The sensitivity bound is s_max = 2 · max over the grid of abs(κ) · C, with C a cap on abs(binding energy)/mass:
  C = 0.5 for a neutron star and C = 1e-3 for a white dwarf. Both caps are deliberately above any realistic value.
- Grid: both footings; both candidates; backgrounds (a) and (b); θ ∈ {0, π/4, π/2}; body scales k = 1/R with R ∈ {1.0e4,
  1.2e4, 1.4e4} m and masses {1.2, 1.4, 2.0} M_sun for neutron stars, R = 1e7 m and masses {0.2, 1.0} M_sun for
  white dwarfs; and k = 1/(2R), 2/R as a spread check.

A body with sensitivity σ couples to the shift as m(1 + σ) v·N (from −∫ m(γ) dτ with γ − 1 = (v + N)²/2 in unitary
gauge). In the centre-of-mass frame a binary therefore carries a dipole current μ v (σ_A − σ_B) at the orbital
frequency. The power it radiates into every non-tensor mode is computed with the radiation solver and divided by the GR
quadrupole power of the same binary.

## Checks

- **D0a calibration of the sensitivity kernel.** P-free khronometric with BPS α ≠ 0 (the three (α, λ') pairs of PFT1
  C0): κ must equal (α1 − ⅔ α2)/2 with α1, α2 from BPS eqs. (89)–(91), to the tolerance PFT1 C0 used
  (10 max(α, λ')). The sign convention is fixed by this check and reported.
- **D0b calibration of the radiation paths.** (i) Quadrupole path: the tensor power of a circular binary from the
  solver equals the GR quadrupole formula (32/5) G μ² a⁴ Ω⁶/c⁵ to 1e-6. (ii) Dipole path: for the P-free khronometric
  theory with α ≠ 0 and bodies of given sensitivities, the dipole power equals the published khronometric formula, at
  the pairs and tolerance A1 fixes. If A1 cannot read that formula at source, (ii) is replaced by an analytic
  derivation from the reduced scalar action, stated in A1 before any number, and the word is capped at leading order.
- **D1 sensitivities.** Report s_max for neutron stars and white dwarfs on the grid above. Not graded by itself.
- **D2 dipole radiation.** For each system frozen in A1, with Δσ = s_max(pulsar) + s_max(companion) (worst case, signs
  opposed), on backgrounds (a) and (b) at r = c/Ω_orb, θ ∈ {0, π/4, π/2, 3π/4, π}: dipole power / GR quadrupole power.
  Pass: below the system's measured 2σ bound on a fractional excess in orbital decay, for every system, both
  candidates, both footings.
- **D3 strong equivalence.** abs(Δ) ≤ s_max(neutron star) + s_max(white dwarf) below the triple-system bound read in
  A1 (95 %), both candidates, both footings.
- **D4 margin.** D2 and D3 still pass with every s_max multiplied by 1e6. This is the registered allowance for
  strong-field corrections to the leading-order transfer of Part P.
- **D5 window (information).** D1–D3 at η/γ_L ∈ {1.25, 0.99, 0.9, 0.5, 0.25, 0.1}.

## Words

- **DIP1-PULSARS-PASS**: D0a and D0b pass, premise P-K holds as read at source, and both candidates pass D2, D3 and D4
  on both footings.
- **DIP1-PASS-LEADING-ORDER**: D0a and D0b(i) pass and both candidates pass D2 and D3 on both footings, but P-K is not
  confirmed at source, or D0b(ii) had to be replaced, or D4 fails.
- **DIP1-CANDIDATE-EXCLUDED**: D0a and D0b(i) pass and a candidate fails D2 or D3 on either footing. The note says
  which candidate, which system and by how much, and reports D5.
- **NOT EVALUABLE**: D0a or D0b(i) fails, or the machinery cannot be run as committed.

## Mutations (each must fail its registered check; separate `_MUTATE_` outputs; exit 1)

- **M1** add the BPS term α a_i a^i with α = 1e-2, P kept (PFT1's M1): registered bite D2.
- **M2** drop the reference subtraction in κ: registered bite D0a.
- **M3** registered in A1 before any script (a fault in the dipole path; bite D0b(ii) or its replacement).

Bite lines are one-sided with wide margin and are taken from computed values.

## Lean

`DipoleBound.lean`, standard axioms only, with a false twin that must fail on exactly its false claims:
(a) abs(σ_A − σ_B) ≤ S_A + S_B when abs(σ_A) ≤ S_A and abs(σ_B) ≤ S_B; (b) a dipole fraction of the form
c · Δσ² · x with c, x ≥ 0 is monotone in abs(Δσ) and vanishes at Δσ = 0; (c) the pass inequality from the bounds;
(d) the conditional word, with P-K and the leading-order transfer as explicit premises.

## What this lane does not do

- It does not solve for a neutron star in the full nonlinear theory. Part P is a leading-order (weak-field) transfer
  with a registered margin; Part K rests on a literature premise.
- It does not address gravitational Cherenkov radiation (CHER1, CUT1, SPC1), graviton decay on the superluminal branch
  (GDK1), the UV scale, or the S2 reading of SPC1.
- Linear order in GM and order v² only, on homogeneous backgrounds, as PFT1.
