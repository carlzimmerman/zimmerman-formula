# ARA1 — MISSING: what no candidate meets together with Arm A's kernel

> **The Gaia DR4 wide-binary fit carried NO registered label when this was written.** Nothing here scores any theory
> against it. kappa = 1/2 FITTED; footings never pooled; rule 6 stays ADOPTED; adopts nothing. Paths and lines are at
> the pinned commit 8231835034 unless a commit is named.

## 1. The requirement no row meets

No row of table A or table B meets all of these at once:

1. **WB:** a wide-binary limit that is Arm A's kernel (REDUCES, or REDUCES ONLY BY CHOICE);
2. **SS:** the Solar-System external-field quadrupole Q2 inside the Cassini / ephemeris bound;
3. **GW, LG:** tensor waves at c and light bent by the dynamical potential;
4. **NP:** no dark-matter particle;
5. **A0:** a0 = kappa c sqrt(G rho) built in (kappa fitted), or at least accepted as an input;
6. **CL, CM, HL:** no FAILS on clusters, the CMB era or health.

**Item 2 is the one that breaks every candidate that meets item 1.**

- The rows whose limit is Arm A's kernel exactly are A1 (the kernel itself) and A6 (THE COMPLETION v9, the record's AeST
  embedding). Both read **SS FAILS**:
  - A1: the record's exact-AQUAL quadrupole for this nu is 7.70x (canonical) and 8.83x (alt) the Park 2026 two-sigma
    ceiling at g_ext = 2.32e-10 (`hunt_2026/f24_aqual_quadrupole_rar_kernel.out` lines 8, 11).
  - A6: 6.2x / 6.8x in QUMOND (`opus_48_extended_research/papers/THE_COMPLETION.md` line 16), with alpha1 untunable
    (`qwen_claude_field_theory/closure_2026/V9_PPN_KILL_VERDICT.md` line 27). A6 also reads CM FAILS: its single-field
    dark sector is excluded.
- The literature rows that reach the kernel by choosing a free function are B1 (AQUAL / RAQUAL), B3 (BIMOND), B5 (AeST),
  B7 (Horava-MOND) and B9 (generalised Einstein-aether).
  - As published, B1 reads LG FAILS and CL FAILS, and B9 reads CM FAILS (as a dark-matter substitute).
  - B3, B5 and B7 are **not shown inconsistent** as published, because no paper computes their Solar-System quadrupole.
  - Given Arm A's nu, each has AQUAL or QUMOND as its quasi-static limit, so each inherits row B10: Q2 = 31e-27 s^-2 at
    g_e = 1.9e-10 (Hees et al. 2016, outside the one-sigma Cassini range), 8.7 sigma (Desmond, Hees & Famaey 2024), and
    15.0 sigma fiducial (Park et al. 2026, 2.8-15.9 sigma over mass-to-light models).
  - Park et al. 2026 state that post-Newtonian corrections are negligible for a theory that asymptotes to AQUAL or QUMOND
    (look-up L3, Q1). That is how a relativistic theory with this limit inherits the result.
  - One exception stays open in print: AeST's two-field quasi-static limit (m× -> 0; Mistele 2024). Its external-field
    effect differs from one-field AQUAL by about 1.5 percentage points in wide binaries, and no paper computes its
    quadrupole. The record computed the AeST vector sector itself and reports the lock below in its analysed regime.
- The record's own statement of the class, for form B's law: "NO UNSCREENED ACTION GIVES THE LAW AND PASSES THE SOLAR
  SYSTEM" (`rebuild_2026_10_22/AX1_action_for_law/README.md` line 1).
- The record's reason it cannot be repaired by a choice of kernel: "Cassini's Q2 is made at r ≈ 7000 AU around the Sun,
  where g ≈ a0. That is the range SPARC pins, so no static interpolation can both reproduce SPARC and stay quiet there in
  AQUAL form" (same file, line 36).

## 2. The lock between the Solar System and wide binaries (the record's own words)

- "the Solar System and the nearby wide binaries … sit in the SAME Milky-Way external field g_e ~ 2 a0. Any screening
  keyed on the external field that suppresses the Cassini quadrupole at g_e ~ 2 a0 ALSO suppresses the wide-binary EFE
  deviation at g_e ~ 2 a0" (`qwen_claude_field_theory/theory_2026/york/cassini_widebinary_lock_2026.py` lines 11-14).
  The same file says its numbers are "order-of-magnitude-honest; the point is a lock" (line 18).
- "The full 6-DOF AeST vector sector does NOT decouple Cassini from the wide-binary EFE"
  (`qwen_claude_field_theory/closure_2026/FC_AEST/STATUS.md` line 211). Lines 213-214 continue: the exponential kernel
  stays eliminated, and "sharp μ_n buys Cassini only by driving γ_v→1.00".
- "Every Cassini-passing screen forces the registered gamma_v=1.2139 down to ~1.03–1.07"
  (`qwen_claude_field_theory/theory_2026/york/ESCREEN_Q2_VERDICT.md` line 57).
- The quantitative requirement, as the record wrote it on 2026-09-04: "keep the RAR boost in galaxies and in lensing
  (Φ = Ψ with the phantom), while suppressing the Solar-System EFE quadrupole by ≥ 6–9× relative to the QUMOND/AQUAL
  value of the same kernel" (`hunt_2026/SUPPORT_BRIEF_FOR_ASTRA_2026-09-04.md` lines 60-62).
- The same brief names the one route not shown closed: "A relativistic theory whose static limit is not 'one μ for
  both'" (line 73).
- No row of either table is such a theory with a wide-binary limit at Arm A's kernel. The literature look-up found none
  either (look-up L3, Q3: no relativistic MOND theory keeps the quadrupole within Cassini while keeping an unscreened
  boost at kAU separations in the same Galactic field).

## 3. What the screen in form B, and Arm B's length, were introduced to satisfy (quoted from the record)

**Form B / v3s: the stiffness length Lstar.**
- First posed as a Solar-System screen: "can astra's stiffness hide the sector from the Sun and keep it in galaxies?"
  (`campaign_fresh_gravity/CFG691_stiffness_window/FROZEN_CRITERIA.md` line 1).
- The covariant push: it "is the only version that passes Cassini and the galactic law together"
  (`covariant_push_2026_10_22/BRIEF.md` line 8); "γ_L is the half that screens the Sun"
  (`covariant_push_2026_10_22/C1_aest_embedding/README.md` line 9).
- Its floor comes from the outer globular clusters: "L★ ≥ 21.7 / 22.9 pc (outer globulars, D10)"
  (`covariant_push_2026_10_22/V3S_FINAL_VERDICT_2026-10-24.md` line 17). At Lstar = 0 the unscreened law is "excluded in
  all 18 cells" there (`covariant_push_2026_10_22/THEORY_V3_DRAFT.md` line 89).
- At adoption: "only v3s's screening length L* passes G1-G4 on both footings; unscreened classes fail Cassini Q2 by
  1.69-5.18x" (`finish_2026_11_04/FN1_action_call/OWNER_DECISION_2026-11-04_ADOPT_V3S_SCOPED.md` line 14).
- The consequence for wide binaries, sealed before DR4: "v3s wide binaries are screened and Newtonian"
  (`cq_lanes_2026_11_04/CQ2_v3s_dr4_seal/SEALED_PREDICTION.md` line 7).
- So the screen was introduced for the Solar System (Cassini Q2 and the planets), and its minimum length was set by
  outer globular clusters. Newtonian wide binaries follow from it; they were not its purpose.

**Arm B: the coherence length xi.**
- Arm B "passes the static Solar-System gates only with a coherence length at or above a floor set by the Cassini
  quadrupole and the Saturn monopole" (`prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` lines 1101-1102).
- "The same kernel carried by a scalar with the coherence length that passes Cassini IS Arm B, and that length is
  exactly what lowers the boost from the band to the ceiling" (lines 1129-1131).
- Corrected later to xi >= 4.00 pc, which gives gamma_v = 1.0000 (Amendment 12, lines 1212 and 1229).

## 4. Other parts of the requirement no row meets together with Arm A's kernel

- **The a0 law.** No row with a wide-binary limit at Arm A's kernel builds a0 = kappa c sqrt(G rho) into its equations.
  - A1 and A6 take it as an input; A6's own v10 calls the link "a TARGET relation, not a derivation" (THE_COMPLETION.md
    line 21).
  - Three rows in table A do tie a0 to a cosmological quantity, and none reduces to Arm A's kernel: York / CMC
    (a0 = c|K|/Z), the derivation chain (tied to Lambda by a unimodular multiplier) and route E (which makes a0 a
    coincidence).
  - In the literature no relativistic MOND theory derives a0 from H0, Lambda or the critical density (look-up L3, Q4).
- **No particle.** Arm A's kernel alone (A1, B10) has none. Every row carrying that kernel or the bare law that has a
  cluster word reads CL FAILS without extra mass (A1, A2; B1, B2), and the literature's cluster repairs add particles
  (B1, B2: massive or sterile neutrinos).

## 5. Found in passing (for the record; not changed here)

Amendment 11(c) states "Arm A's kernel as strict AQUAL-EFE fails the Cassini quadrupole gate by 4–5× (roadmap gate
G01 …)". G01's strict target was the exact exponential, ∇·[(1 − e^{−|∇Φ|/a₀})∇Φ] = 4πGρ, with nu_RAR listed separately
as target T-R (`qwen_claude_field_theory/closure_2026/g00_contract.md` lines 7 and 9). For nu_RAR itself the record's
exact-AQUAL figure is 7.70x / 8.83x the Park ceiling at 2.32e-10 (f24), and the ARA2 lane's new solver gives 6.13x /
6.89x at the prereg's primary field 1.778e-10. The word FAILS is the same; the number in Amendment 11(c) belongs to a
different kernel.

kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here says the data favour the framework.
