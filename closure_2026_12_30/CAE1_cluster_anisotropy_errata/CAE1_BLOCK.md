## VERSION 2 ERRATA ({WHEN})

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

