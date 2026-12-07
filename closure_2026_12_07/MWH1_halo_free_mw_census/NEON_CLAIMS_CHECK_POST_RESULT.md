# MWH1: Neon's Milky Way census claims checked against the sources (POST RESULT, information only)

Dated 2026-12-07. The claims were relayed by the parent session after MWH1's criteria (origin 90c978ef7c) and result
(origin f12f8d0e33) were pushed. **No frozen rule, census number or word changes.** Each claim is checked against the
primary texts already read for `PROVENANCE.md`.

| # | Neon's claim | what the source says | status |
|---|---|---|---|
| 1 | Lian's bulge 0.67e10 is low because of midplane extinction (A_V 5–30) and bar-footprint incompleteness inside about 3 kpc, biasing the total low by 1.2–1.3e10 | Lian+2025 gives **no** inner-Galaxy completeness statement (NOT STATED). Its only bulge-specific systematic is the Chen+2013 extinction map, worth +0.129e10, which RAISES the mass (§3.2). Lian notes spectroscopy is "subject to a stronger selection effect". The 1.2–1.3e10 figure is equal to the Valenti − Lian gap that MWH1 measured (2.011 − 0.698 = 1.31). Neon's claim asserts that the gap is Lian's error; no source shows it. | **NOT VERIFIED** (plausible, unsupported by Lian's text) |
| 2 | Valenti's 2.0 ± 0.3e10 is strictly halo-free; was it normalised to a dynamical total? | It is not normalised to a dynamical total. The mass is the Zoccali+2000 NICMOS mass function scaled by field area and by red-clump/RGB counts: "570 × 609 × 58624 = 2.0 × 10^10" (§3.2). Dynamics (Portail 2015) appears only as an after-the-fact comparison (§4). | **VERIFIED: HALO-FREE** (as in PROVENANCE) |
| 3 | Portail's M2M bar + bulge 1.85 ± 0.05e10 is only weakly halo-dependent (inner 2 kpc about 85 % baryonic) | The model fits an Einasto dark halo (§3.4) with 10^6 dark-matter particles (§4). The mass-to-clump ratio sits on flat priors of 900–1100 inside that fit (§8.1). **1.85 ± 0.05 is the box's DYNAMICAL total** (stars 1.32 + dark matter 0.32 + central mass 0.2, §9.2), not a stellar mass. The stellar components are 1.34 bulge + 0.54 long bar. The 17 % ± 2 % dark fraction is real, but the number is fitted with a halo. | **HALO-DEPENDENT stands**; "weakly" is a degree, not a label. Neon's 1.85 conflates the dynamical total with the stellar mass. |
| 4 | The 5.0–5.3e10 star-count censuses are high because they extrapolate Σ_sun inward as one exponential and ignore the bar-swept flattening at 5–7.5 kpc; adding a full 2.0e10 bulge double-counts 1.4–4.5 kpc | The flattening is real in Lian's profile, which is flatter between 4 and 7.5 kpc (MWS2). The single-exponential shape is MWH1's corner H3, which is halo-free (Licquia & Newman, photometric only). MWH1's overlap rule already removes the exponential's excess disc in Valenti's own region (D 0.877 against Valenti's own 0.439, giving Mb_eff 1.562e10), so H3 is 4.70e10, not 5.27. Whether the overlap extends to 4.5 kpc is not stated by Valenti, whose region is \|l\| < 10°, about \|y\| < 1.4 kpc. | **PARTLY VERIFIED** (the flattening exists); the double count beyond Valenti's region is not supported by Valenti's geometry |
| 5 | Secondary levers of 0.4–0.7e10: thick-disc scale length, and giant-to-mass conversion across the metallicity gradient | Not audited by MWH1. Lian's systematic budget (0.353e10: isochrones 0.329, extinction 0.129) covers the conversion in part. | **NOT CHECKED** |

**Neon's net band, 3.6–4.1e10**, is MWH1's corner H2 (L + Valenti, 3.999 ± 0.363e10), which is one of three corners the
frozen rule produces. The rule does not prefer it over H1 (Lian's bulge) without a halo-free source that shows Lian's
inner annuli are incomplete. None of the audited texts does. **MWH1's words stand: BRACKETS THE FLIP; direct a0 nearer alt
at every corner.**

If a source turns up that quantifies Lian's inner incompleteness (claim 1), it would collapse the bulge bracket toward
Valenti. G12 would then read alt PASSES and canonical ON THE KNIFE EDGE. That reading would be a new lane, not an edit to
this one.
