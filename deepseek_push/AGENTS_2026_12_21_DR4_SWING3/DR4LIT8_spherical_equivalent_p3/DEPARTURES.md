# DEPARTURES — DR4LIT8

Append-only record of corrections and deviations. Nothing is deleted from this lane.

1. **2026-12-21, import route (before any number was computed).** `FROZEN_CRITERIA.md` §2 says the record machinery is
   entered "exactly as CFG553 imports it". It is not: CFG553's first step is `exec` of CFG532's committed head, and
   that head loads `_external_data/cfg532_work/src/MW_RC_review_corrected_6_11.tex`, which does not exist in this
   checkout (the path resolves to `<the folder above the repository>/_external_data/…`). The chain is therefore
   entered one level lower — CFG514's committed head (which defines `Grid`, `Model`, `nu_mono`, the McMillan17
   baryons and the constants), then CFG516's committed definition block (its lines 100–234: `flux_mass`, `Mtab`,
   `Base`, `FieldModel`, `build_PD`, `Mcold_phi`, `Mcold_v`), verbatim, skipping CFG516's main loop. Nothing is
   edited and no value is hard-coded. That this route is the same machinery is not asserted, it is measured: C2
   reproduces the sealed PD midplane density to 1.6e-12 relative and C3 reproduces the sealed RM-φ local density to
   0.00 %, and the PD/RM-φ `v_c(R0)` values it produces equal the sealed `P2_Vc_R0` (212.2 km s⁻¹). The only
   difference from CFG553's route is that the baryon variants are built as `Base(rho_b1(s))` rather than CFG532's
   `Mix([(stars, s), (gas, 1)])`; those are the same density field and the same linear boundary potential, and C2/C3
   confirm the equality on the two cells that matter.

2. **2026-12-21, the vertical-force equivalent (implementation choice).** `FROZEN_CRITERIA.md` §3(c) named "locally
   uniform … and isothermal ρ ∝ r⁻²" shapes. Implemented instead as the record's own object: the spherical profile
   with the phantom's own radial shape, renormalised so that its `K_z(R0, 1.1)` equals the flattened model's. The
   reason is that a single `K_z` at one height cannot fix a local density without a profile, and inventing two
   profile shapes adds freedom the record does not have; renormalising the record's own profile adds none. The
   result (×3.38 / ×3.40 in M(<r₁₁), ρ = 0.02267 / 0.02577) is reported as a sensitivity and does not enter the word.

3. **2026-12-21, an analysis added after the primary numbers were seen (post hoc; flagged).** The v_c-anchored
   diagnostic of `RESULT.md` §4 — the same spherical profile renormalised to Khoperskov's own `v_c(R0) = 236.8 km s⁻¹`
   rather than to `K_z` — is **not** in the charter. It was added because the first run showed that the record's own
   spherical phantom predicts `v_c(R0) = 212.2 km s⁻¹` against the paper's 236.8, i.e. that the P3 discrepancy and the
   P2 discrepancy could be one mass normalisation. It is labelled post hoc wherever it appears, it does **not** enter
   the word, and no frozen number was changed because of it.

4. **2026-12-21, twin M2.** `FROZEN_CRITERIA.md` §7 named M2 as a sign flip of the distance rule, "which must fail
   C7". Implemented instead as a flip of the word rule itself (§5's mapping), which must produce
   `DR4LIT8-MODEL-MISMATCH` on the same distances; it does, and the script exits 1. The purpose — showing that the
   word is the frozen rule's and not the numbers' — is met more directly this way; the distance rule itself is
   exercised by M1, which fails C4 (756 %), C5 (ratio 1.000), C6 (ratio 0.40) and C8.

*(26 December 2026, before this lane went public: a home path was taken out of point 1. Nothing else changed.)*
