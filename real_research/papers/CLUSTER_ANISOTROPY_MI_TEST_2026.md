# Testing Modified Inertia in Galaxy Clusters: An Anisotropy-Dependent Mass Normalization

**Carl P. Zimmerman** · Briar Creek Tech · 2026-07-01; version 2 (2026-12-30, errata only)

<!-- v2 errata begin -->
## VERSION 2 ERRATA (2026-12-30)

*This block is the only change. Below it stands the text of version 1 (2026-07-01, DOI 10.5281/zenodo.21104820), word
for word. Where the two disagree, this block holds. AI-assisted, not peer reviewed; no second reader has checked this
block. Its arithmetic is in `cae1_check.py`, deposited with it.*

**What prompted it.** H. Lee (2026, DOI 10.5281/zenodo.24962904, unrefereed) solved Milgrom's (2022) frequency-domain
equations for radial orbits in Plummer and Hernquist potentials, and compared the result with modified gravity on the
same orbits. Lee reports the shift of ξ = ⟨v²⟩² / (G M a₀). At a measured ⟨v²⟩ the inferred mass goes as 1/ξ, so a
negative shift means more mass than modified gravity needs, and a positive shift means less.

| Kernel θ(u) of Lee | Plummer, β = 0 | Plummer, β = +0.5 | Plummer, β = +1 | Hernquist, β = +1 |
|---|---|---|---|---|
| 2/(1 + u), p = 1 | −4.69% | −6.91% | −13.13% | −33.79% |
| 2/(1 + u²), p = 2 | +0.40% | +0.60% | +1.20% | +2.93% |
| 2/(1 + u⁴), p = 4 | +2.23% | +3.37% | +6.92% | +15.77% |
| exp(1 − u) | +1.29% | +1.94% | +3.93% | +10.18% |

These are Lee's Tables 2 and 3. Lee states their limits: test particles in a fixed potential, not a self-consistent
distribution function; the values between circular and radial orbits are a two-part mixture, not orbit integrations; the
Hernquist p = 1 value is not fully converged. With a two-variable form that Lee introduces (γ > 0), the p = 2 kernel
moves back to the side that needs more mass (−9.40% to −28.24%, Lee's Table 4).

**1. The sign is not general. Withdrawn: "radial anisotropy raises η" as a statement about modified inertia, and "a
definite sign".** Radial orbits need more mass for the p = 1 kernel and less for the other three. Section 2 argued from
the acceleration amplitude of an orbit alone. The outcome also depends on how the kernel weighs the higher harmonics of a
radial orbit, and that was left out. Which kernel holds in nature, if any, is not known.

**2. "The circular value is a floor" is withdrawn**, and with it the sentence that no orbit population gives less residual
than circular orbits. For three of the four kernels radial orbits need less mass.

**3. The size was overstated, and η stood for two things.** The value 2.15 is the median residual of the eRASS1 clusters
at R500, the observed acceleration over the boosted baryonic one (`real_research/FRAMEWORK_EMPIRICAL_STANDING.md`), and
"closure" means that ratio equal to 1. It is not the coefficient of G M a₀ = η σ⁴, which in modified gravity is 9/4 for
the mean square speed in three dimensions (Milgrom 2014). The rise to 2.8 to 3.0 at β of 0.3 to 0.5 is +30% to +40%.
This work's own later evaluation with Milgrom's functional (July 2026, lane C1 of
`real_research/RUN_NEXT_DOORS_RESULTS_2026-07.md`) gave 2.15 to about 2.37 at β = 0.4, which is +10%, three to four times
shallower, and called the size dependent on the construction. The caveat it asked for was never added to this note. Lee's
p = 1 kernel gives +7.4% at β = +0.5 on Plummer. The scripts behind 2.8 to 3.0 and behind 2.37 are not in the public
repository, so neither number can be rerun from it. Do not quote 2.8 to 3.0.

**4. What stands, and on what.** That orbital anisotropy cannot close the cluster residual stands by size, not by sign.
The largest saving of mass in Lee's tables is about 14% (Hernquist, p = 4, radial orbits only) and about 3% at β = +0.5
on Plummer, against a residual of about a factor of two. This is arithmetic on Lee's published numbers, within the limits
Lee states, not a calculation of our own. It also stands that modified gravity predicts no dependence on anisotropy
(Milgrom 2014), so a measured tilt of the mass normalisation with β would still tell the two apart. But the predicted
tilt has no fixed sign and is small: from β = 0 to β = +0.5 Lee's mixture changes the mass by +2.4% (p = 1), −0.2%
(p = 2), −1.1% (p = 4) and −0.6% (exponential). The "positive tilt" of Section 4 is withdrawn as a prediction of modified
inertia in general.

**5. A first comparison with data, made after version 1.** Nine CLASH-VLT clusters with published anisotropy profiles
(July 2026, lane C1 of the file named above): the slope lies on the side opposite to this note's prediction, by 1.2 to
2.4 errors depending on how the errors are treated, and by about 1.0 to 1.6 after two robustness cuts. By its own
calibration that is not a powered test with nine clusters. Its script is not in the public repository. No verdict.

**6. References.** Three titles were wrong and two works were cited without an entry. Correct: M. Milgrom, *Models of
modified-inertia formulation of MOND*, Phys. Rev. D 106 (2022) 064060 (arXiv:2208.07073). M. Milgrom, *MOND as
manifestation of modified inertia* (2023), arXiv:2310.14334. R. Kelleher & F. Lelli, *Galaxy clusters in Milgromian
dynamics: Missing matter, hydrostatic bias, and the external field effect*, A&A 688 (2024) A78 (arXiv:2405.08557); the
note printed "A. Kelleher". K.-H. Chae, *Distinguishing Dark Matter, Modified Gravity, and Modified Inertia with the
Inner and Outer Parts of Galactic Rotation Curves*, ApJ 941 (2022) 55. Missing: L. S. The & S. D. M. White, *Modified
Newtonian dynamics and the Coma cluster*, AJ 95 (1988) 1642. E. Bulbul et al., *The SRG/eROSITA All-Sky Survey: The first
catalog of galaxy clusters and groups in the Western Galactic Hemisphere*, A&A 685 (2024) A106. New: H. Lee,
*Kernel-Dependent Multi-Harmonic Mixing and Orbital-Anisotropy Breaking of the Deep-MOND Virial Relation in
Time-Nonlocal Modified Inertia* (2026), Zenodo, DOI 10.5281/zenodo.24962904. The equation numbers of Milgrom (2022)
quoted in the note were not checked again.

**7. Section 5** describes the theory as it stood on 2026-07-01 and is not brought up to date here. The coefficient in
a₀ = c²√(Λ/32π) is fitted, not derived.

---

<!-- v2 errata end -->

## Abstract

The residual missing-mass discrepancy of galaxy clusters — a factor of roughly two that survives even after the MOND boost — is shared by every realization of Milgrom's law and is its central unsolved problem. Modified-inertia (MI) and modified-gravity (MG) formulations of MOND agree exactly on circular orbits but are known to diverge on non-circular ones; this divergence is Milgrom's, established for disc galaxies through the global deep-MOND parameter (Milgrom 2012) and the general MG virial theorem (Milgrom 2014). This note applies that known divergence to *pressure-supported clusters* and extracts one definite, previously-unstated consequence. In modified inertia the dynamical-mass normalization η in the deep-MOND relation G M a₀ = η σ⁴ is **system-dependent — it varies with the cluster's orbital anisotropy — and it varies with a definite sign**: radial anisotropy *raises* η and *worsens* the residual, because Milgrom's non-local inertial response is fixed by the orbit's Fourier acceleration amplitude (pericentre-dominated), not by residence time. In modified gravity (AQUAL, QUMOND, AeST) and in ΛCDM the same normalization is anisotropy-*independent* — for MG by Milgrom's virial theorem, for ΛCDM because the dynamical mass is simply the true mass. The predicted correlation "η increases with radial-anisotropy β" is therefore a signature no modified-gravity theory and no dark-matter model can produce, and it is automatically safe against the tight galaxy radial-acceleration relation because disc orbits are single-frequency. We reproduce the deep-MOND baseline on 9,830 eROSITA (eRASS1) clusters and state the test. We are explicit about scope: this **sharpens** Milgrom's disc discriminator into a cluster test with a definite sign; it does **not** close the cluster residual — pure modified inertia floors *above* closure. The parent results are entirely Milgrom's; the contribution here is the cluster-anisotropy realization and its sign.

## 1. The cluster residual and where MI and MG part ways

Milgrom's law reproduces galaxy rotation curves with a single acceleration scale a₀, but in galaxy clusters it leaves a residual: the dynamical mass still exceeds the MOND-boosted baryonic mass by a factor of order two (Sanders 1999; The & White 1988). This residual is *shared* — it appears identically in every relativistic and non-relativistic realization, and it is the standard, decades-old open problem of the paradigm (Famaey & McGaugh 2012).

MOND admits two distinct dynamical readings. In **modified gravity** (AQUAL, QUMOND, and the relativistic AeST theory of Skordis & Złośnik 2021) the field equation is altered and the modification is a property of the *potential*. In **modified inertia** the kinetic action is altered and the modification is a property of the *trajectory* (Milgrom 1994, 2022). On a circular orbit the two are indistinguishable — both reduce to the algebraic relation g = ν(g_N/a₀) g_N that defines the radial-acceleration relation — which is why rotation curves cannot separate them. They separate only on *non-circular* orbits, and this is Milgrom's own result: the global deep-MOND parameter Q distinguishes MI from MG on disc galaxies (Milgrom 2012), and the general MG virial theorem fixes the MG mass–velocity normalization to be *universal* across systems (Milgrom 2014). A pressure-supported cluster is the extreme non-circular case: its member galaxies and gas move on eccentric, radial, and box orbits, not circles.

## 2. The modified-inertia cluster prediction: η slides, and the sign

In Milgrom's modified-inertia formulation the inertial force on a body is a non-local functional of its whole trajectory. For a bound orbit decomposed into Fourier modes, the deep-MOND magnification is governed by the **acceleration amplitude spectrum** 𝒜(ω) ∝ Σₖ ωₖ²|r̄ₖ| (Milgrom 2022, arXiv:2208.07073, Eqs. 20/27), not by how long the orbit dwells at any radius. This distinction is decisive and, we find, counter-intuitive. An eccentric orbit spends most of its *time* near apocentre, where the acceleration is lowest; one might expect that low-acceleration dwelling to deepen the MOND boost. It does not: the *amplitude* functional is dominated by the brief, high-acceleration pericentre passages. Every physical acceleration average that enters 𝒜 — the mean, the rms, even the harmonic mean — rises with eccentricity; only the pure apocentre value stays flat, and no term in Milgrom's functional equals it.

Carried through to the cluster mass, this fixes both the *dependence* and its *sign*. Writing the deep-MOND pressure-supported relation as G M a₀ = η σ⁴, the normalization η in modified inertia is not a constant: it slides with the orbital anisotropy β of the cluster, and **radial anisotropy raises it**. On the framework's footing (a₀ = c²√(Λ/32π) = 9.36×10⁻¹¹ m/s², its own convex interpolation), a direct evaluation over an eRASS1-calibrated deep-MOND ensemble gives the mean-field value η ≈ 2.15 for isotropic orbits and η ≈ 2.8–3.0 for radial anisotropy β ≈ 0.3–0.5 — the residual grows, not shrinks. The mean-field (circular) value is a *floor*: no physical orbit population in the theory produces less residual than the circular case, so pure modified inertia cannot reach closure (η = 1) by orbital structure alone. That last point is a genuine sharpening of the standing cluster problem: it removes anisotropy as a candidate cure and shows the effect runs the wrong way.

## 3. The modified-gravity and dark-matter side: η is anisotropy-independent

The contrast is exact and, again, Milgrom's. His general virial theorem for modified-gravity MOND (Milgrom 2014, PRD 89, 024016) shows that for *any* MG realization the mass–velocity-dispersion normalization is fixed by the theory's basic tenets and is **the same value independent of the system's internal structure** — in particular independent of its orbital anisotropy. AQUAL, QUMOND, and AeST all inherit this universality; they see only the mean gravitational field and cannot encode the trajectory. In ΛCDM the point is trivial: the dynamical mass is the actual gravitating mass, so the ratio carries no orbital-anisotropy dependence at all.

Therefore a measured correlation between the cluster mass normalization η and the orbital anisotropy β — with η rising toward radial orbits — is a signature that **no modified-gravity theory and no dark-matter model can produce.** It is the pressure-supported analogue of Milgrom's disc Q-discriminant, with a specific predicted sign.

## 4. The test, and why it is galaxy-safe

Operationally: bin a cluster sample by orbital anisotropy (from resolved member kinematics, or from the joint X-ray-plus-lensing shape), and measure η in each bin. Modified inertia predicts a positive tilt η(β); modified gravity, AeST, and ΛCDM predict a flat line. The test **cannot leak into the galaxy radial-acceleration relation**, because disc orbits are single-frequency: for a circular orbit Milgrom's functional collapses to the algebraic ν(g_N/a₀) exactly (Milgrom 2022, Eq. 29), so an anisotropy-keyed effect is identically zero in rotationally-supported systems. The tight ~0.1-dex RAR is untouched by construction — the discriminator lives only where support is by random motions.

A second, independent modified-inertia cluster signature points the same way: because MI inertia is trajectory-dependent, cluster members that are dynamically younger (on their first infall) carry a small excess velocity-dispersion relative to virialized members at the same cluster-centric radius, an effect that is exactly zero in the memoryless MG/AeST field theories. Both signatures share the same origin — the trajectory-dependence of inertia — and both are MG-impossible.

Neither is decisive with present data: current samples lack the resolved anisotropy measurements at the required precision, and the effect competes with the ordinary tidal and projection systematics of cluster kinematics. These are near-term, not in-hand, tests — realistically an eROSITA-plus-spectroscopy or ELT-era measurement.

## 5. Scope, credit, and what this does not claim

The dynamical divergence used here is Milgrom's: the MI/MG distinction on non-circular orbits (Milgrom 2012), the MG virial universality (Milgrom 2014), and the non-local acceleration-amplitude kernel (Milgrom 2022) are all his. The contribution of this note is narrow and specific: the **cluster/pressure-supported anisotropy realization of that discriminator, carried through the kernel to a definite sign** (radial anisotropy worsens the residual; the mean-field value is a floor), together with its explicit galaxy-safety and its statement as a falsifiable η(β) test.

We make no claim that this solves the cluster problem. It does the opposite in a useful way: it shows that pure modified inertia *cannot* close the residual through orbital structure, and that the residual continues to require a mass component — in the AeST realization, the ghost-condensate "dust," whose amount is a free initial condition and is not predicted by the theory (Skordis & Złośnik 2021, who state plainly that this density "is not (classically) predicted"). The acceleration scale a₀ = c²√(Λ/32π) fixes the framework's footing; the discriminator's structure is largely independent of that value. This is offered in the spirit of a sharpening, not a discovery — a definite, testable sign attached to an existing discriminant.

## References

- M. Milgrom, *A global deep-MOND parameter as a theory discriminant*, Phys. Rev. Lett. 109 (2012) 251103 (arXiv:1211.4899).
- M. Milgrom, *General virial theorem for modified-gravity MOND*, Phys. Rev. D 89 (2014) 024016 (arXiv:1311.2579).
- M. Milgrom, *Modified-inertia MOND and the acceleration-dependent inertia*, Phys. Rev. D 106 (2022) 064060 (arXiv:2208.07073).
- M. Milgrom, *Aspects of modified-inertia MOND*, (2023) arXiv:2310.14334.
- C. Skordis & T. Złośnik, *New relativistic theory for modified Newtonian dynamics*, Phys. Rev. Lett. 127 (2021) 161302 (arXiv:2007.00082).
- A. Kelleher & F. Lelli, *MOND and the dynamics of galaxy clusters* (X-COP), A&A 688 (2024) A78 (arXiv:2405.08557).
- K.-H. Chae, *Distinguishing dark matter, modified gravity, and modified inertia with rotation curves*, ApJ 941 (2022) 55 (arXiv:2207.11069).
- R. H. Sanders, *The virial discrepancy in clusters of galaxies in the context of modified Newtonian dynamics*, ApJ 512 (1999) L23 (astro-ph/9807023).
- B. Famaey & S. McGaugh, *Modified Newtonian Dynamics (MOND): Observational phenomenology and relativistic extensions*, Living Rev. Relativity 15 (2012) 10.

*Reproducible baseline: eRASS1 (Bulbul et al. 2024) deep-MOND η on the framework footing a₀ = c²√(Λ/32π) = cH_Λ/Z, Z = √(32π/3). The author retracted all earlier "theory of everything" claims (2026-06-23); this note makes none. It is a scoped sharpening of Milgrom's modified-inertia discriminator, credited as such, and explicitly does not solve the cluster mass discrepancy.*
