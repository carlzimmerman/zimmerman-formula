# DR4LIT8 — word: **DR4LIT8-EXCLUSION-SURVIVES**

Lane `deepseek_push/AGENTS_2026_12_21_DR4_SWING3/DR4LIT8_spherical_equivalent_p3`. **Information only.** No gate word
moves; card stays 11 PASS / 4 FAILS / 2 NOT DECIDED. κ = ½, the share 5.41 and L\* stay FITTED; footings never pooled.
Charter `FROZEN_CRITERIA.md` committed alone first (`02ec1320af`). **DR4LIT7's sealed P3 label stands as that lane's
label** — nothing here re-labels it, adopts a value, or answers the owner's question for him.

## 1. The answer

**The Khoperskov P3 row is like-for-like once form B's flattened phantom is converted, and the exclusion survives —
it gets stronger, not weaker.** The conversion asks for the angular average of the phantom density on the sphere
r = R₀ (identically dM(<r)/dr / 4πr², the density a q = 1 spherical halo fitted to the same mass distribution
returns):

| quantity (PD = the full QUMOND phantom on the McMillan17 census baryons) | canonical | alt |
|---|---|---|
| phantom density at (R₀, 0), M⊙ pc⁻³ (GeV cm⁻³) | **0.05297** (2.011) | 0.06165 (2.341) |
| … as a fraction of the local baryon density ρ_b(R₀,0) = 0.10711 | 0.495 ρ_b | 0.576 ρ_b |
| mean over \|z\| < 1.1 kpc | 0.01637 (0.621) | 0.01889 (0.717) |
| mean over 1.1 < \|z\| < 2.0 kpc | 0.00629 (0.239) | 0.00707 (0.268) |
| **spherical equivalent at R₀** (frozen definition) | **0.006700 [0.006467, 0.006914]** | **0.007570 [0.007293, 0.007824]** |
| … in GeV cm⁻³ | 0.254 | 0.287 |
| … at Khoperskov's R₀ = 8.17 kpc (robustness) | 0.006639 | 0.007498 |
| pole / plane ratio of the phantom | 0.084 | 0.080 |

Khoperskov's 0.0117 ± 0.0008 M⊙ pc⁻³ (0.44 ± 0.03 GeV cm⁻³) therefore sits **5.98σ above** the canonical spherical
equivalent and **4.85σ above** the alt one. DR4LIT7's numbers against the sealed round bands were 3.61σ and 2.34σ
(alt: NO VERDICT). The conversion moves form B's prediction **down** by a factor 7.9 from its midplane value, so the
q = 1 caveat does not rescue the row — it removes the alt-footing ambiguity in the direction of a stronger exclusion.

## 2. How the spherical equivalent was obtained (two routes, both the record's own)

- **Route A** — Gauss–Legendre quadrature (200 nodes) of the PD phantom density field on the sphere r = R₀:
  (1/2)∫ρ_ph(R₀√(1−μ²), R₀\|μ\|)dμ.
- **Route B** — dM_ph/dr / 4πR₀² from the Gauss-flux enclosed phantom mass of the same field (CFG516's `Mcold_phi`,
  the construction CFG516 calls **RM-φ**, "spherical cold energy with the shell-averaged phantom's enclosed mass").

The two agree to **0.01 %** on every one of the ten cells (C4). Route B reproduces the sealed RM-φ local density to
0.00 % (C3), and the PD midplane density to 1.6e-12 (C2). **So the record already contained the spherical-equivalent
reading — it is RM-φ — and this lane confirms by direct integration that RM-φ is exactly the angular average of the
flattened phantom.** The sealed bracket that the P3 row is scored against therefore does contain the spherical
equivalent of the flattened model (planted probe, C8: the value 0.006700 ± 0.000224 reads NO VERDICT FOR FORM B on
both footings). The comparison the paper's number is put to is a comparison of the same quantity.

## 3. σ distances (MWB1's own rule; DR4LIT7's values, no new fetch)

| measurement | vs spherical equivalent (canonical / alt) | vs sealed RM-v | vs sealed RM-φ | vs sealed PD |
|---|---|---|---|---|
| primary 0.0117 ± 0.0008 | **5.98σ above / 4.85σ above** | 3.61σ above / 2.34σ above | 5.98 / 4.85 above | 50.7 / 61.6σ below |
| slow 0.0118 ± 0.00065 | 7.52σ above / 6.12σ above | 4.59 / 3.03 above | 7.52 / 6.12 above | 62.2 / 75.7σ below |
| fast 0.0116 ± 0.0007 | 6.69σ above / 5.39σ above | 3.98 / 2.53 above | 6.69 / 5.40 above | 58.1 / 70.6σ below |

Under the frozen rule §5 (d ≥ 3 on both footings) the word is EXCLUSION-SURVIVES. Counterfactually, if the P3 row's
prediction were the spherical equivalence alone, the row would read EXCLUDED (vertical) on **both** footings.

## 4. What the exclusion is, and what it is not (post hoc; declared in `DEPARTURES.md` 3)

The residual factor is 1.75, and it is **not a shape effect** — it is the mass normalisation, the same one the P2 row
carries. The record's spherical phantom gives v_c(R₀) = 212.2 km s⁻¹ (its sealed `P2_Vc_R0`), while the paper measures
236.8 ± 2.1. Renormalising the same spherical profile to their v_c (factor 1.81 in mass, canonical) gives a local
density of **0.01215 M⊙ pc⁻³ (0.461 GeV cm⁻³) — 0.6σ from their 0.0117** (alt: 0.01182, 0.1σ). So:

- on the **frozen** quantity (the spherical equivalent of form B's own mass model) the row excludes form B at ~6σ;
- on a **q = 1 fit anchored to the paper's own rotation curve** the same phantom returns their number almost exactly.

Both are true and they are the same statement twice: P3 is P2 re-expressed as a density. The mirror check makes it
sharper — a spherical model renormalised to their **K_z(R₀, 1.1)** instead needs 3.38× the phantom mass
(ρ = 0.02267) and would then predict v_c(R₀) = 278 km s⁻¹, 19.7σ above their own 236.8. No spherical model reproduces
both their in-plane and their vertical force; that is what a flattened phantom does and a q = 1 halo cannot. The
paper's ρ_DM sits at the v_c end of that contradiction, which is where form B's flattened phantom also lands.

**So: the P3 kill is not a shape artefact, but it is not independent evidence either.** It is the P2 tension in
density units. Read as a pair, the two rows say one thing: a single renormalisation of form B's phantom (×1.8, which
is what their higher v_c asks for) reproduces both their v_c and their ρ_DM at once.

## 5. Checks, twins, files

`dr4lit8.out` — 8/8 checks PASS, exit 0: C1 hash gates (sealed CFG553 `f8bea44f…`, decision `f060081b…`, scorer
`661cc415…`); C2 PD midplane = sealed (1.6e-12); C3 route B = sealed RM-φ (0.00 %); C4 route A = route B (0.01 %);
C5 spherical < midplane on every cell (max ratio 0.132); C6 K_z-equivalent > spherical equivalent everywhere (min
ratio 3.33); C7 the unedited scorer on DR4LIT7's own file still reads EXCLUDED (vertical) canonical / NO VERDICT alt;
C8 the planted spherical-equivalent value reads NO VERDICT both footings.
**M1** (`DR4LIT8_MUTATE=1`, `dr4lit8_MUTATE1.out`, exit 1): the midplane value substituted for the angular average —
fails C4 (755.8 %), C5 (1.000), C6 (0.40) and C8. **M2** (`=2`, exit 1): the word rule flipped — produces
MODEL-MISMATCH on the same distances, i.e. the word is the frozen rule's, not the numbers'.
Planted probes (`dr4lit8_planted_sph_equiv.json`, `dr4lit8_planted_kz_equiv.json`) are **not data**; the kz probe
reads EXCLUDED both footings. `dr4lit8_results.json` carries every number. `dr4lit8_score_regression.out` is the
unedited scorer's output on DR4LIT7's file.

## 6. What is not settled, and what this lane does not say

- **Whether a spherical-halo local density is the quantity CFG553 sealed is still Carl's question.** This lane says
  what a q = 1 fit returns for form B's flattened model (0.0067), and that a fit anchored to the paper's own v_c
  returns 0.0121. It does not choose between them.
- **The baryon-model leakage.** ⟨ρ_b⟩ on the same sphere is 0.00369 M⊙ pc⁻³ (0.140 GeV cm⁻³), 55 % of the phantom's
  spherical equivalent. Khoperskov's local stellar surface density (30.5 M⊙ pc⁻²) is lower than the census held here,
  and their own baryon model is theirs, not the record's; a 20 % baryon-column difference is ±0.0007 M⊙ pc⁻³ in the
  "dark" residual, comparable to their 0.0008 error. Not quantified further here.
- **The record's own DR4 vertical data do not bite.** KZD1's self-built slab 1.1–2.0 kpc reads 0.45 ± 0.68 GeV cm⁻³;
  the PD model predicts 0.239 (canonical) and 0.268 (alt) there — 0.31σ / 0.27σ. The same flattening question is
  invisible to KZD1 because its error is ~3× the signal.
- **Not a gate, not a re-label.** κ = ½ stays FITTED; the sealed CFG553 bands, the DR4LIT7 label and every gate word
  are untouched. No new paper was read, no halo was fitted to data, no footing was pooled.
