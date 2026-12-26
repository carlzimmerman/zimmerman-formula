# DR4LIT8 — FROZEN CRITERIA (committed ALONE, before any script, number or score)

Lane `deepseek_push/AGENTS_2026_12_21_DR4_SWING3/DR4LIT8_spherical_equivalent_p3`. **Information only.** No gate
word moves; card stays 11 PASS / 4 FAILS / 2 NOT DECIDED. κ = ½, the share 5.41 and L\* stay **FITTED**; footings
never pooled (canonical a₀ = 9.360324825027975e-11, alt 1.1312035414413022e-10 m s⁻²). Append-only; corrections go
to `DEPARTURES.md`; nothing is deleted; nothing is pushed. Nothing is adopted here, and the sealed label printed in
`AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score/RESULT.md` stands as **that** lane's label.

The parent charters are inherited by reference and are not edited: `closure_2026_12_20/DR4LIT6_scan_and_mwb1_score/`
`FROZEN_CRITERIA.md` (re-committed verbatim in DR4LIT7), and `closure_2026_11_24/MWB1_milky_way_dr4_scorer/`
`FROZEN_CRITERIA.md`. Its §5 caveat — the P3 model-dependence caveat — is the question this lane exists to answer.

---

## 0 · Declaration of non-blindness (what was known before this file was written)

The brief, DR4LIT7's `RESULT.md`/`VALUES.md`, and CFG553's sealed `PREDICTIONS.md` were read first. What is
therefore **known, not blind**:

1. Khoperskov et al. arXiv:2612.26826 infer ρ_DM(R_ref) = 0.0117 ± 0.0008 M⊙ pc⁻³ (slow 0.0118 ± 0.00065;
   fast 0.0116 ± 0.0007) inside a **spherical Einasto halo, axis ratio q = 1** (Table 1 Notes, p. 5).
2. The sealed MWB1 bands at R0 for `P3_rho_dark_Msun_pc3` are, canonical: RM-v 0.008169–0.008815,
   RM-φ 0.006466–0.006913, PD 0.05226–0.0538; alt: RM-v 0.009093–0.00983, RM-φ 0.007293–0.007823,
   PD 0.06101–0.06241. DR4LIT7's labels: EXCLUDED (vertical) canonical, NO VERDICT FOR FORM B alt.
3. CFG516 defines **RM-φ** as *the shell-averaged phantom's enclosed mass* — i.e. the record's own
   spherical-equivalent reading of the flattened QUMOND phantom (PD). Its sealed local density is 0.0067
   (canonical) / 0.007569 (alt) M⊙ pc⁻³. So the record may already contain the conversion this lane is asked to
   compute, and the answer is likely to be "the exclusion survives, and is stronger than 3.6σ".

That expectation is declared here so that the rules below cannot be tuned toward it. What is **not** known before
the run: the direct angular average of the record's axisymmetric phantom field on the sphere r = R₀; whether it
reproduces the RM-φ route (the identification is an assertion until computed); the baryon leakage; the
vertical-force-equivalent value; and every σ distance under the frozen rule below.

---

## 1 · The quantity, and the frozen definition of "spherical equivalent"

Khoperskov et al. report the **local density of a spherical (q = 1) Einasto halo** at R_ref. Form B's near-Sun
extra field is **flattened** (in-plane phantom ≈ 0.44 ρ_b; DRX1 rank 4; PD = the full QUMOND field). The question
is whether the two numbers are the same quantity.

**Frozen definition (this lane's operational meaning of "the density a q = 1 spherical fit would recover").** For an
axisymmetric density ρ(R, z) the spherical equivalent at radius r is its angular average on the sphere of radius r,

    ρ_sph(r) = (1/2) ∫_{-1}^{+1} ρ( r√(1-μ²), r|μ| ) dμ ,        μ = cos θ ,

which is identically dM(<r)/dr / (4πr²) — the monopole / enclosed-mass-equivalent density. This is the definition
used for the word, and only this one. It is the definition the brief fixes ("the spherical equivalent at R0 is the
angular average of the density on the sphere of radius R0"), and it is profile-independent: one number, no shape
assumption beyond axisymmetry.

Evaluated at **r = R₀ = 8.122 kpc** (the record's own R₀, CFG553/CFG514) with **R₀ = 8.17 kpc** (Khoperskov's) as a
robustness line, on **both footings**, for the census baryon variants B1\_s−, B1\_s−/2, B1\_s1, B1\_s+/2, B1\_s+
(stars × [0.895, 1.105], gas held), exactly as CFG553's bands are built. Footings are never pooled.

Units: M⊙ pc⁻³ primary; GeV cm⁻³ by the record's own constant (1 M⊙ pc⁻³ = 37.966 GeV cm⁻³, CFG553 check K5b).

## 2 · Sources (all read-only; nothing outside this folder is edited)

| what | where | how used |
|---|---|---|
| The axisymmetric phantom density ρ_ph(R, z) | `campaign_fresh_gravity/CFG516_round_cold_energy/cfg516_mw.py::build_PD` → `GR.phantom_source`, on `CFG514_directional_milky_way/cfg514_directional.py`'s 200×200 (R, \|z\|) grid | the object of the conversion (a) |
| The same field's Gauss-flux enclosed mass | `cfg516_mw.py::Mcold_phi` (= `flux_mass(pd.gm.gRz, RS) − A·M_baryon`) | route B of (b), and the identification with RM-φ |
| Sealed model values and bands | `CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json`, sha256 `f8bea44f…` | hash gate, and the RM-v / RM-φ / PD numbers compared against |
| The measured values | DR4LIT7 `VALUES.md` §1.1 and §1.2 (Khoperskov, verbatim, read twice) | the measurement side; **no new fetch, no re-reading of the paper** |
| The scorer | `closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py`, sha256 `661cc415…`, unedited | regression on the DR4LIT7 measurement file, and one planted probe |

The machinery is imported exactly as CFG553 imports it (read-only `exec` of CFG532's committed head and
comparators, which exec CFG516 and CFG514). No number below comes from a model summary. No new data are downloaded.

## 3 · What is computed

**(a) Form B's own local dark density at the Sun.** From the PD model on B1\_s1: the midplane phantom density
ρ_ph(R₀, 0); the slab mean over |z| < 1.1 kpc (Σ₁.₁,dark / 2.2 kpc, the quantity a K_z measurement delivers); and,
for reference, the sealed RM-v and RM-φ local densities. Both footings, in both unit systems.

**(b) The spherical equivalent.** Two independent routes, both from the record's committed code:
- **Route A** — direct Gauss–Legendre quadrature (200 nodes) of `Model.rho_d` on the sphere r = R₀.
- **Route B** — dM_ph/dr / (4πR₀²) from the Gauss-flux enclosed phantom mass (CFG516's `Mcold_phi`), which is the
  record's own spherical-equivalent construction (RM-φ).

**(c) Declared diagnostics, which do not enter the word.**
- **Baryon leakage** ⟨ρ_b⟩ on the same sphere: the fraction of Khoperskov's "dark" density that a spherical fit
  without a flattened baryonic disc could absorb from the disc itself.
- **Vertical-force equivalent** (sensitivity only, profile-dependent): the local density a spherical profile would
  need at R₀ to reproduce the PD phantom's K_z(R₀, 1.1), for two declared shapes — locally uniform
  (ρ = 3K_z/(4πGz)) and isothermal ρ ∝ r⁻² (ρ = K_z/(4πGr²)·r²/z = K_z/(4πG z)·... evaluated in the script).
  Reported because a q = 1 fit carrying vertical kinematics is partly constrained by K_z; **not** the word.

## 4 · σ distances and the counterfactual label

For a measurement m ± σ and a band [lo, hi]: d(m, B) = 0 if lo ≤ m ≤ hi, else min(|m − lo|, |m − hi|)/σ, with the
**sign** of the side reported (above / below). Computed for the primary, slow and fast values of DR4LIT7's
`VALUES.md`, on both footings, against:
1. **B_sph** — this lane's spherical-equivalent census band (min/max over the five B1 variants);
2. the sealed RM-v, RM-φ and PD bands (as printed, for the like-for-like reading of the existing row);
3. the vertical-force-equivalent values of (c), as a declared sensitivity.

**Counterfactual label.** If the P3 row's form-B prediction were the spherical-equivalent density, the MWB1
vertical rule applied to it gives the label the row *would* carry. Because the sealed bands are hash-gated and may
not be re-weighted here, that label is computed arithmetically (the same `dist` rule the scorer uses) and is
additionally probed by **planting** the spherical-equivalent value as a measurement in the unedited scorer: the
scorer's own answer on the planted value states whether form B's sealed bracket admits the spherical equivalent of
form B's flattened model. A planted file is labelled as such; it is not data.

## 5 · Word rule (frozen; three words)

With m = the primary value 0.0117 ± 0.0008, and B_sph(foot) as in §4:

    DR4LIT8-EXCLUSION-SURVIVES   iff  d(m, B_sph(canonical)) ≥ 3  AND  d(m, B_sph(alt)) ≥ 3
    DR4LIT8-MODEL-MISMATCH       iff  d(m, B_sph(foot)) < 3 on either footing
    DR4LIT8-NOT-EVALUABLE        iff  the record has no axisymmetric phantom density to convert, or route A and
                                     route B disagree by more than 10 % (the conversion is then not determined
                                     by the record), or the PD model cannot be built on the census baryons

The word is about **the like-for-like comparison only**. It does not move, and cannot move, the sealed label of
DR4LIT7; it says whether that label was a comparison of the same quantity. `EXCLUSION-SURVIVES` means the spherical
equivalent does not rescue the row; `MODEL-MISMATCH` means the row's exclusion is an artefact of the q = 1
assumption and the row should be read as NOT-EVALUABLE-by-shape until the owner rules otherwise.

## 6 · Checks (each printed PASS/FAIL; the script exits 2 on any FAIL)

| id | check | bar |
|---|---|---|
| C1 | hash gates: sealed CFG553 JSON and the owner decision file equal MWB1's sealed sha256 | exact |
| C2 | PD midplane density re-derived equals the sealed PD `P3_rho_dark_Msun_pc3` (0.05297 / 0.06165) | 1e-6 rel |
| C3 | RM-φ local density re-derived equals the sealed value (0.0067 / 0.007569) | 2 % |
| C4 | route A (direct angular average) = route B (Gauss-flux derivative) | ≤ 5 % |
| C5 | the spherical equivalent is **smaller** than the midplane value (the model is flattened) | ratio < 0.5 |
| C6 | the vertical-force equivalent exceeds the spherical equivalent (flattening adds K_z at fixed M(<r)) | strict |
| C7 | the unedited scorer, on the existing DR4LIT7 primary file, still reads EXCLUDED (vertical) canonical and NO VERDICT alt (regression, no drift) | exact |
| C8 | planted probe at the spherical-equivalent value reads NO VERDICT FOR FORM B (form B's own bracket admits the spherical equivalent of its flattened model) | exact |

## 7 · Mutant (house convention: nonzero exit == the designed failure happened)

**M1.** Replace the angular average by the **midplane** value and assert the identification still holds. It must
fail — on C4 (the midplane value is ~8× the Gauss-flux derivative) and on C5 is unaffected but C4 bites. This is
the exact error the lane exists to rule out: treating the in-plane phantom density as the spherical equivalent.
A second, cheaper twin: **M2**, sign-flip the distance rule in §4, which must fail C7 (the regression label).

## 8 · What this lane does not do

It does not re-open, edit or reinterpret DR4LIT7's label; does not re-weight, re-seal or edit CFG553; does not fit
any new Einasto or NFW halo to any data; does not read a new paper; does not pool footings; does not treat the
vertical-force equivalent as the frozen quantity; does not move a gate word; and does not decide whether a
spherical-halo local density is the quantity CFG553 sealed — that remains the owner's question, and this lane
supplies the number that question needs.
