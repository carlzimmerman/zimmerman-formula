> ARA1 look-up record, copied unedited below this banner from the Opus subagent's report of 2026-12-02. The Gaia DR4 wide-binary fit carried NO registered label when this was written. Every entry is PROVISIONAL (read through a fetch tool, not in full by a person); quote fields may be paraphrases of the source.

# L3 literature inventory: theory-independent constraints on the kernel

Kernel: one-field AQUAL or QUMOND, nu(y) = 1/(1 - exp(-sqrt y)) (called "RAR", "MLS", "McGaugh-Lelli-Schombert" or "exponential" in the papers below), a0 about 0.9-1.1e-10 m/s^2, Galactic EFE near the Sun about 1.8e-10 m/s^2, no screening.

Compiled 2026-12-02. All look-ups were made with WebSearch and WebFetch and are PROVISIONAL. The summariser was asked for verbatim text, but its quotes were not re-checked character by character against the PDFs.

Grades: F = located in full text (location named). A = abstract only. S = secondary (both sources named).

"My arithmetic" marks ratios I computed from the quoted numbers. Those are not the paper's statements.

Notation trap: three different functions are all called "exponential".
- mu_exp(x) = 1 - e^{-x}. Used by Blanchet & Novak 2011 and Hees et al. 2014. This is **not** the kernel's function.
- nu-hat_1. In Hees et al. 2016, Eq. 5d with alpha = 1, nu-hat_alpha = (1 - e^{-y^{alpha/2}})^{-1/alpha}. This **is** the kernel's function.
- nu-bar_alpha, Milgrom 2009 Eq. 30 = Vokrouhlicky et al. 2024 Eq. 8, nu-bar_alpha = (1 - e^{-y^alpha})^{-1/(2 alpha)} + (1 - 1/(2 alpha)) e^{-y^alpha}. At alpha = 1/2 this **equals** the kernel's function (my algebra). Neither paper tabulates alpha = 1/2.

The task's reference list needed three corrections:
- "Desmond, Hees & Famaey 2024, On the functional form of the RAR" is two papers mixed together.
  - Desmond, Hees & Famaey 2024 is titled "On the tension between the Radial Acceleration Relation and Solar System quadrupole in modified gravity MOND" (arXiv:2401.04796, MNRAS 530, 1781).
  - "On the functional form of the radial acceleration relation" is Desmond, Bartlett & Ferreira 2023 (arXiv:2301.04368, MNRAS 521, 1817). It is a symbolic-regression paper with no Solar-System content (S: search result only).
- Hees et al. 2014 (Cassini) is arXiv:1402.6950. arXiv:1401.7622 is a different Hees paper, on light-time observables.
- Blanchet & Novak 2011 is arXiv:1010.1349. arXiv:1010.1090 is an unrelated paper.

A newer primary source was found: Park, Hees, Famaey, Desmond & Durakovic 2026 (arXiv:2602.17884, PRD, DOI 10.1103/r7n8-kw38), with the improved Cassini bound Q2 = (1.6 ± 1.8)e-27 s^-2.

---

## Q1. Solar System (EFE quadrupole Q2 and perihelion precession)

**Bounds used**
- Cassini 2014: Q2 = (3 ± 3)e-27 s^-2, 1 sigma.
- Cassini 2026: Q2 = (1.6 ± 1.8)e-27 s^-2, 1 sigma.

| Statement | Ref | Location | Grade | Quote (<=15 words) |
|---|---|---|---|---|
| Formulation is the Bekenstein-Milgrom nonlinear Poisson equation; QUMOND is not used. Three families: mu_alpha (Eq. 27), nu-tilde_alpha (Eq. 29), nu-bar_alpha (Eq. 30). The RAR function is nu-bar_{1/2} by formula, but Table 1 has no alpha = 1/2 row (rows: mu-bar_2, mu-bar_1.5, mu-tilde_.5, mu-tilde_1, mu_2, mu_3, mu_inf). Solar-neighbourhood eta ~ 1.9 (Eq. 31). Range 0.01 <~ -q <~ 0.3 for 1 <~ eta <~ 2. Perihelion precession: Table 2. **RAR function: NOT EVALUATED.** | Milgrom 2009, arXiv:0906.4817, MNRAS 399, 474 | Sec. 1, 5, 6, 7; Eqs. 27-31; Tables 1-2 | F | "These do not conflict with published SS bounds on anomalous perihelion precession" (Sec. 7) |
| Same paper: the Earth/Mars fit intervals. | same | Sec. 6 | F | "could already be only a factor 2-3 below these intervals" |
| Nonlinear Poisson (Eq. 1); "results apply only to the nonlinear Poisson equation". Functions: mu_1 (simple), mu_2 (standard), mu_exp = 1 - e^{-y}, mu_TeVeS, mu_n. Inputs: a0 = 1.2e-10, g_e = 1.9e-10 m/s^2. Table 1 Q2 (s^-2): mu_1 3.8e-26, mu_2 2.2e-26, mu_5 7.4e-27, mu_20 2.1e-27, mu_exp 3.0e-26, mu_TeVeS 4.1e-26. Earth perihelion from the INPOP Jupiter-VLBI constraint (0 ± 0.016 mas/cy) needs n > 8. **The RAR function is not included: NOT EVALUATED.** | Blanchet & Novak 2011, arXiv:1010.1349, MNRAS 412, 2530 | Sec. 1.1, 3.3, 4.2; Eqs. 34-35; Tables 1, 3 | F | "This constraint seems already to exclude most of our obtained values" (Sec. 4.2) |
| Q2 = (3 ± 3)e-27 s^-2 (Eq. 12). Theory range 2.1e-27 to 4.1e-26 s^-2 (Eq. 7, from Blanchet & Novak). mu_{1,2,3}, mu_exp (= 1 - e^{-x}) and mu_TeVeS are excluded. mu_inf and mu-bar_2 remain acceptable. Theory values come from the nonlinear (Bekenstein) equation. The metric is taken from TeVeS or Einstein-aether. **The RAR function is not included: NOT EVALUATED.** | Hees, Folkner, Jacobson & Park 2014, arXiv:1402.6950, PRD 89, 102002 | Sec. II, IV, V; Eqs. 5, 7, 12-14 | F | "excludes a large part of the relativistic MOND theories" (Abstract) |
| **The RAR function is evaluated here as nu-hat_1 (Eq. 5d, alpha = 1).** Table 2 row: a0 = 1.48e-10 (fitted to rotation curves), chi2_red = 2.15. At g_e = 1.9e-10: eta = 1.30, -q = 0.131, Q2 = 31e-27 s^-2. At g_e = 2.4e-10: eta = 1.60, -q = 0.175, Q2 = 41e-27 s^-2. Not bold, so outside the 1-sigma Cassini range 0 <= Q2 <= 6e-27. That is about 5-7 times the 1-sigma upper limit (my arithmetic). Standard nu_2: Q2 = 26-30e-27, excluded. Simple nu_1 has no Table 2 row. Survivors: nu-bar_alpha with alpha >= 2, nu_alpha with alpha > 6, and nu-hat_6, nu-hat_7. **AQUAL vs QUMOND:** Eq. 12 is exact for QUMOND. QUMOND "slightly underestimate[s]" Q2 relative to the Bekenstein approach, so the table is "optimistic" for AQUAL (Sec. 4.1). The constraints do not apply to modified inertia. **FAILS.** | Hees, Famaey, Angus & Gentile 2016, arXiv:1510.01369, MNRAS 455, 449 | Sec. 3.1, 4.1, 4.2, 5; Eqs. 5a-5d, 12, 13; Table 2 | F | "The only class of functions that is compatible with both types of observations" (Sec. 5) |
| The RAR function is Eq. 6 (the delta = 1 member of Eq. 7b and the gamma = 1 member of Eq. 7c). Table 1, "RAR IF, No EFE" row: a0 = 1.03 ± 0.03e-10, posterior-predictive Q2 = 29.2 (+0.3/-0.4)e-27 s^-2, 8.7 sigma against (3 ± 3)e-27, alpha_grav = 0.74 ± 0.03. g_ext prior 2.32 ± 0.16e-10, truncated at 2.48e-10 (Sec. 3.3). Q2 is computed with the QUMOND integral (Eq. 12), which the paper calls conservative because AQUAL gives a larger value. **AQUAL vs QUMOND changes little:** delta-family AQUAL global and QUMOND global are both 8.7 sigma; local fits are 8.9 / 8.8 sigma. The tension falls to 1.9 sigma when bulged galaxies are removed. **FAILS.** | Desmond, Hees & Famaey 2024, arXiv:2401.04796, MNRAS 530, 1781 | Abstract; Sec. 3.1, 3.3, 4.1.1; Eq. 6, 7, 12; Table 1 | F | "an 8.7σ tension under fiducial model assumptions" (Abstract) |
| New Cassini value Q2 = (1.6 ± 1.8)e-27 s^-2 (Sec. III.2, Table 1). The RAR IF is the delta = gamma = 1 case (Sec. II.1). With a0 = 1.02e-10 and a_e = 2.32e-10: Q2 = 3.387e-26 s^-2, or 3.411e-26 with the surface-density term (Sec. IV.2.1). That is about 21 times the central value (my arithmetic). Table 2 RAR models: 15.0 sigma (fiducial, no EFE) and 15.2 sigma (AQUAL local). The range over M/L models is 2.8-15.9 sigma. The effect is "slightly larger in AQUAL", so QUMOND is conservative (Sec. II.1). The simple IF "can readily be excluded in the Solar System" (Sec. II.1). Relativistic scope: PN corrections are negligible if the theory asymptotes to QUMOND/AQUAL (Sec. II.4). **FAILS.** | Park, Hees, Famaey, Desmond & Durakovic 2026, arXiv:2602.17884, PRD (DOI 10.1103/r7n8-kw38) | Abstract; Sec. II.1, II.4, III.2, IV.2.1; Tables 1-2 | F | "as long as the theory asymptotes to QUMOND or AQUAL" (Sec. II.4) |
| QUMOND ("essentially equivalent results" with the nonlinear form, App. A). Uses nu = 1/[1 - exp(-sqrt x)] (Eq. A4), with a0 = 1.2e-10. External field gamma_g = 1.5 a0 = 1.8e-10 m/s^2 (App. B). App. C: q2 = 1.00 corresponds to Q2 = 27e-27 s^-2, which is "in tension with the Cassini bound". The paper also calls the function consistent with ephemeris constraints (Sec. I/App. A), so it is internally inconsistent; it gives no sigma. This is the only evaluation found that uses an EFE close to 1.8e-10 m/s^2. **Tension stated; no exclusion claimed.** | Brown & Mathur 2023 (arXiv author name Jones-Smith), arXiv:2304.00576, AJ 166, 168 | App. A, B, C (Eq. C15) | F | "is in tension with the Cassini bound" (App. C) |
| Secondary reading of the above: Banik et al. say Brown & Mathur's Eq. C15 "formally rules out even the exponentially truncated MLS interpolating function at 8σ". | Banik et al. 2024 (citing Brown & Mathur 2023) | Banik et al. Sec. 5.4 | S (Banik 2024 on Brown & Mathur 2023) | "formally rules out even the exponentially truncated MLS interpolating function" |
| AQUAL only. a0 = 1.2e-10, g_e = 2.32e-10. Functions mu_n (Eq. 4): mu_2 (gradual) and mu_10 (sharp), with a small mu_20 run. They state "we do not consider the nu_alpha(y) class" (Eq. 8 = Milgrom's nu-bar_alpha, which contains the RAR function at alpha = 1/2) because it gives delta-g "similar or larger" in the Oort zone. Cassini alone requires n >= 6 (Sec. II.2.2); Fienga et al. 2018 is cited for n >= 20. Results: mu_2 fails on TNOs (KS p = 0.7%) and on LPC binding energies. mu_10 passes TNOs but fails LPCs. **RAR function: NOT EVALUATED directly; only the class containing it was excluded, by argument.** | Vokrouhlicky, Nesvorny & Tremaine 2024, arXiv:2403.09555, ApJ 968, 47 (journal reference from search result, S) | Abstract; Sec. II.1 (Eq. 8), II.2.1, II.2.2 (Eq. 30), IV.1, IV.2, V | F | "we do not consider the ν_α(y) class of transition functions in our work" (Sec. II.1) |
| Anomalous perihelion precession: no paper read gives a perihelion number for the RAR function. Blanchet & Novak and Milgrom tabulate other functions only. **NOT EVALUATED** for perihelion. | Milgrom 2009; Blanchet & Novak 2011 | Table 2; Table 3 | F | (none) |

**Kernel Solar-System status (one word): FAILS.**
- Sources: Desmond, Hees & Famaey 2024, Table 1 (RAR IF, a0 = 1.03e-10: Q2 = 29.2e-27 s^-2, 8.7 sigma). Park et al. 2026, Sec. IV.2.1 and Table 2 (a0 = 1.02e-10: Q2 = 3.41e-26 against (1.6 ± 1.8)e-27, 15.0 sigma fiducial). Hees et al. 2016, Table 2 (nu-hat_1 outside 1-sigma Cassini at g_e = 1.9 and 2.4e-10).
- Both AQUAL and QUMOND fail, and the papers say AQUAL is slightly worse.
- Caveat: the published evaluations use a_e = 1.9-2.48e-10 m/s^2, not 1.8e-10. Only Brown & Mathur 2023 uses 1.8e-10 (with a0 = 1.2e-10), and it reports "tension" without a sigma.

---

## Q2. Wide binaries: predicted boost for RAR-type nu at the solar-neighbourhood EFE

Every prediction found is in the non-relativistic AQUAL or QUMOND limit, or uses an algebraic law. The only exceptions are AeST (Mistele) and MOG (Moffat), listed under Q3.

| Statement | Ref | Location | Grade | Quote (<=15 words) |
|---|---|---|---|---|
| QUMOND (Sec. 2.1), simple nu (Eq. 5), a0 = 1.2e-10. EFE set by v_c = 232.8 km/s at R = 8.2 kpc (Sec. 3.6). eta = nu_ext(1 + K0/3) (Eq. 16). The excess is about 20% in velocity. No relativistic theory is used. The RAR function is not used. | Banik & Zhao 2018, arXiv:1805.12273, MNRAS 480, 2660 | Abstract; Sec. 2.1, 2.2 (Eqs. 16-17), 3.6 | F | "For a given projected separation, WB relative velocities reach larger values in MOND" |
| **MLS / RAR function prediction (Table 4)** at g_e = 1.8 a0, with a0 = 1.2e-10 and g_e = 1.785 a0 from the rotation curve (Sec. 3.1). AQUAL: eta = 1.3508, alpha_grav = 0.84. QUMOND: eta = 1.3692, alpha_grav = 0.88. Simple: 1.4056 / 1.4228. Standard: 1.0661 / 1.0726. Sharp: 1 / 1. AQUAL and QUMOND are computed via eta = nu_e(1 + K_e/3) (Eq. 37) and its AQUAL version (Eq. 38). The approach is non-relativistic. The paper states: alpha_grav = -0.021 (+0.065/-0.045); MOND excluded at 16 sigma; Newton preferred at 19 sigma. AeST is mentioned only for cluster and cosmological scales. | Banik, Pittordis, Sutherland, Famaey, Ibata, Mieske & Zhao 2024, arXiv:2311.03436, MNRAS 527, 4573 | Abstract; Sec. 3.1, 3.1.1 (Eqs. 12-13), 5.3 (Eqs. 37-41, Table 4), 5.4, 6 | F | "Results differ little between AQUAL and QUMOND and between the MLS and simple functions" (Table 4 caption) |
| RAR IF fit to SPARC predicts alpha_grav = 0.74 ± 0.03 (fiducial, no EFE). EFE models give about 0.7-0.9. Removing bulges gives 0.05. Wide-binary g_e is fixed at 2.142e-10 (Sec. 3.4). AQUAL and QUMOND formulas (Eqs. 14-15) include the EFE. The Cassini-only posterior predicts alpha_grav consistent with 0 (Fig. 10). | Desmond, Hees & Famaey 2024, arXiv:2401.04796, MNRAS 530, 1781 | Sec. 3.4, 4.2; Eqs. 13-15; Table 1-2; Fig. 10 | F | "predict, from the SS alone, that the WBT will be null to high precision" (Sec. 4.2) |
| alpha_grav = (sqrt eta - 1)/0.193 (Eq. 15). With the new Cassini value, a wide-binary deviation "cannot be considered to be an effect of QUMOND or AQUAL" (Sec. IV.2.2). The paper says it agrees with Banik et al. 2024 and disagrees with Hernandez et al. (Sec. V). | Park et al. 2026, arXiv:2602.17884, PRD | Sec. IV.2.2, V; Eq. 15; Fig. 5 | F | "such a deviation cannot be considered to be an effect of QUMOND or AQUAL" |
| Algebraic laws with the EFE applied (Eq. 45). g_Ne = 0.5, 1.0 and 1.5 a0; the headline uses 1.0 a0. Functions: simple, standard, MLS (Eq. 42), TeVeS weak-field mu (Eq. 43) and Verlinde emergent gravity (Eq. 44). Percentile shifts with EFE: simple about +7%, MLS about +4%, standard about 0. Without EFE the shifts are of order unity. "TeVeS" here means only its weak-field mu applied algebraically, not a relativistic calculation. | Pittordis & Sutherland 2018, arXiv:1711.10867, MNRAS 480, 1778 (journal ref from search result, S) | Abstract; Sec. 4.1; Eqs. 40-45 | F | "For the TeVeS case we adopt" (Eq. 43 lead-in) |
| MLS nu (Eq. 8) with the Banik-Zhao approximation; g_N,gal = 1.2 a0 (Eq. 10), a0 = 1.2e-10. The force boost saturates at about 1.35, about 16% in velocity. Non-relativistic. The paper states that standard gravity is "somewhat preferred" (Abstract), but the conclusions call this "only tentative". | Pittordis & Sutherland 2023, arXiv:2205.02846, OJAp 6 | Abstract; Sec. 3.1 (Eqs. 7-13); Sec. 4; Conclusions | F | "This is not quite an exact solution of the MOND-like equations" (Sec. 3.1) |
| The paper states that Newtonian models fit significantly better than MOND, but that triple modelling must improve to be "fully decisive". The MOND model is not specified in the abstract. | Pittordis, Sutherland & Shepherd 2025, arXiv:2504.07569, OJAp (DOI 10.33232/001c.142887) | Abstract | A | "Newtonian models provide a significantly better fit than MOND" |
| AQUAL prediction G' ≈ 1.37 G, from the Chae & Milgrom 2022 numerical AQUAL results for circular orbits. g_ext ≈ 2.26e-10 ≈ 1.9 a0 (g0/3 vertical added), a0 = 1.2e-10. Implemented pseudo-Newtonian (G -> G'). No relativistic theory is used. The paper states g_obs/g_pred = 1.43 ± 0.06 at g_N = 10^-10.15. The interpolating function is not named in the text read. | Chae 2023, arXiv:2305.04613, ApJ 952, 128 | Abstract; Sec. 3.1, 3.5, 4.2, 4.4; Figs. 19, 21 | F | "we estimate G′≈1.37G using the [14] numerical solutions of AQUAL" (Sec. 3.5) |
| The source of Chae 2023's AQUAL numbers ([14] = Chae & Milgrom 2022, ApJ 928, 24). Main function is the simple IF (nu = 1/2 + sqrt(1/4 + 1/y)); standard is also mentioned. Not the RAR function. "The EFE is stronger in AQUAL than in QUMOND" (Sec. III.1). Calls AQUAL and QUMOND "two non-relativistic Lagrangian theories". No wide-binary statement. | Chae & Milgrom 2022, arXiv:2201.02109 (ApJ 928, 24 per Chae 2023's bibliography) | Abstract; Sec. II, II.2, III.1; Table 1 note | F | "The EFE is stronger in AQUAL than in QUMOND" (Sec. III.1) |
| The paper states gamma_g = 1.49 (+0.21/-0.19) for pure binaries and gamma_vp = 1.20 ± 0.06 ± 0.05. It cites the AQUAL numerical prediction (Fig. 1) but states no predicted value, interpolating function or a0 in the text read. No relativistic theory. | Chae 2024, arXiv:2309.10404, ApJ (accepted per arXiv; volume not confirmed) | Sec. I; Eqs. 19-20; Fig. 1, 20 | F | "matched well the prediction of MOND-type modified gravity such as AQUAL" (Sec. I) |
| The paper states: MOND regime Gamma = 0.085 ± 0.040 (gamma_g = 1.48 +0.33/-0.23, N = 35), which "agrees with the prediction" of about 0.07. The theory, function and EFE are not named in the abstract. | Chae 2025, arXiv:2502.09373, ApJ (to be published per arXiv) | Abstract | A | "a gravitational anomaly is evident" |
| The paper states gamma = 1.60 from 36 binaries with accurate 3D velocities. Two systems dominate. No MOND model is named. | Chae, Lee, Hernandez, Orlov, Lim, Turnshek & Lee 2026, arXiv:2601.21728 (v4, 5 Nov 2026; "ApJ, revised"). **This paper exists.** | Abstract | A | (abstract says the result "rules out Newton") |
| The paper states that quality control and multiple-star modelling "cannot remove" the anomaly. It refers to "realistic MOND solutions" without naming one. | Chae & Yoon 2026, arXiv:2607.14450 (submitted to AAS journals) | Abstract | A | "confirms the MOND-type gravitational anomaly" |
| The paper states velocities are Newtonian at high acceleration and inconsistent at low acceleration. No quantitative MOND prediction is given in the abstract. | Hernandez 2023, arXiv:2304.07322, MNRAS (DOI 10.1093/mnras/stad2306) | Abstract | A | "markedly inconsistent with these expectations in the low acceleration one" |
| The paper states the scaled-velocity distribution lacks the 20% MOND enhancement, with Newton "up to 1500x more likely". The MOND model is not specified in the abstract. | Cookson, Banik, El-Badry, Sutherland, Penoyre, Pittordis & Clarke 2026, arXiv:2602.24035, MNRAS 547, stag342 | Abstract | A | "does not exhibit the 20% enhancement expected from MOND" |
| Simple (b = 1) and standard (b = 2) functions only. The paper states canonical a0 is excluded at 2.5 sigma (b = 1) and 1.5 sigma (b = 2). | Saad & Ting 2025, arXiv:2512.19652, OJAp 9 (2026) | Abstract | A | "predicts deviation from Newtonian gravity" |
| Review statement on the state of the wide-binary test. | Desmond 2025, arXiv:2505.21638 (Moriond proceedings) | Abstract | A | "wide binary test -- has produced mainly confusion" |

**Q2 summary**
- For the RAR/MLS nu at a Galactic field of about 1.8 a0 (= 2.14e-10 m/s^2 with a0 = 1.2e-10), the published radial-force boost is:
  - eta = 1.351 in AQUAL and 1.369 in QUMOND (Banik et al. 2024, Table 4);
  - about 1.35, roughly 16% in velocity (Pittordis & Sutherland 2023, approximate law, g_N,gal = 1.2 a0);
  - alpha_grav = 0.74 for the SPARC-fitted RAR IF (Desmond et al. 2024, where alpha_grav = 1 means the simple-IF QUMOND boost).
- All of these are computed in the non-relativistic AQUAL or QUMOND limit, or with algebraic laws. No paper evaluates the RAR nu at a_e = 1.8e-10 m/s^2 together with a0 = 0.9-1.1e-10.

---

## Q3. Relativistic theories with their own wide-binary or EFE-aware Solar-System analysis

| Statement | Ref | Location | Grade | Quote (<=15 words) |
|---|---|---|---|---|
| **The only relativistic MOND theory found with its own wide-binary analysis.** It works in the AeST quasi-static limit, comparing the two-field limit (m_x -> 0) with the single-field limit (m_x -> infinity). The analysis is analytic (Eqs. 47, 53). The EFE is taken from the MW circular speed (Eqs. 49-52), the function is mu = x/(1+x), and a0 = 1.2e-10. Result: f ≈ 0.963 (Eq. 56), a 1.5-point difference between the limits. It gives no absolute boost versus Newton beyond the MOND limits. It has no Solar-System or Cassini analysis. | Mistele 2023, arXiv:2305.07742 (v3 2024; no journal ref seen) | Sec. II, V, VII, App. B; Eqs. 47-56; Fig. 3; Conclusions | F | "the two-field limit is relevant for wide binaries" (Sec. V) |
| AeST: Solar-System 1/r^2 corrections must stay below about 1e-4 at Mercury, handled by screening (lambda_s -> infinity) or tracking. The EFE is not discussed and there is no wide-binary analysis. | Skordis & Zlosnik 2021, arXiv:2007.00082, PRL 127, 161302 | Eq. 2, 6 and Solar-System paragraph | F | (no short verbatim quote recovered) |
| AeST quasistatic spherical solutions add a third, oscillating regime. The abstract covers isolated sources only, with no Solar System, EFE or wide binaries. | Verwayen, Skordis & Boehm 2023, arXiv:2304.05134 | Abstract | A | "oscillations in the gravitational potential" |
| Khronon: PPN parameters are the same as GR, and the theory is "viable in the Solar System and for binary pulsar tests". The static limit has Bekenstein-Milgrom form plus a mu^2 phi term (Eq. 35). No EFE, quadrupole or wide-binary analysis in the text read (truncated after Sec. 4.2). | Blanchet & Skordis 2024, arXiv:2404.06584 (v2; journal ref not seen) | Sec. 3.1, 3.2.7; Eqs. 35, 37 | F (partial) | "has the same parametrized post-Newtonian (PPN) parameters as GR" |
| Khronometric MOND: the PPN preferred-frame bounds |alpha1| <~ 1e-4 and |alpha2| <~ 1e-7 are imposed. Neither the EFE quadrupole nor wide binaries are analysed. | Bonetti & Barausse 2015, arXiv:1502.05554, PRD 91, 084053 | Sec. III (Eqs. 15-16) | F | "Solar-system tests constrain |α₁|≲10⁻⁴ and |α₂|≲10⁻⁷" |
| Khronometric MOND: the non-stationary low-acceleration limit gets order-unity khronon corrections. No Solar-System analysis in the abstract. | Flanagan 2023, arXiv:2302.14846 | Abstract | A | "consistent non-relativistic or slow motion limit" |
| BIMOND: the nonrelativistic limit is QUMOND (Sec. III). Solar-System agreement is argued only from accelerations >> a0. The EFE is not discussed. | Milgrom 2009, arXiv:0912.0790, PRD 80, 123536 | Sec. II, III | F | "the QUMOND formulation described by" |
| BIMOND with several scalars; the nonrelativistic limit has one interpolating function. The abstract has no Solar-System or binary content. | Milgrom 2022, arXiv:2208.10882, PRD 106, 084010 | Abstract | A | "the scope of BIMOND is much richer" |
| TeVeS: beta and gamma PPN agree with Solar-System measurements. The EFE is not discussed in the text read. | Bekenstein 2004, arXiv:astro-ph/0403694, PRD 70, 083509 | Abstract; Sec. I | F (partial) | "passes the usual solar system tests of GR" (Sec. I) |
| Multi-field theories, TeVeS included: tuning them to pass inner-Solar-System and preferred-frame tests leads to an outer-Solar-System anomalous force. | Sanders 2006, arXiv:astro-ph/0602161, MNRAS 370, 1519 | Abstract | A | "anomalous non inverse-square force in the outer solar system" |
| Cassini analysis performed with the low-field metric "derived from the TeVeS theory" or Einstein-aether. | Hees et al. 2014, arXiv:1402.6950 | Sec. II; Abstract | F | "excludes a large part of the relativistic MOND theories" |
| Nonlocal MOND: the EFE is left as future work. No Solar System or wide binaries. | Deffayet & Woodard 2025, arXiv:2512.10513 | Sec. 5 | F | (the paper proposes to "explore the 'External Field Effect'") |
| Inheritance statement: PN corrections are negligible if a relativistic theory asymptotes to QUMOND or AQUAL at MW and Solar-System scales, so the quasi-static constraints carry over. | Park et al. 2026, arXiv:2602.17884 | Sec. II.4 | F | "as long as the theory asymptotes to QUMOND or AQUAL" |
| Non-MOND relativistic theory (STVG/MOG) with its own wide-binary prediction: Newtonian, because the deviation scales with length (mu r ~ 1e-5), not with acceleration. The Solar System is also Newtonian. MOG's limit is not the kernel. | Moffat 2023/2024, arXiv:2311.17130 (v3; no journal ref seen) | Sec. 3 (Eq. 20), Sec. 4 (Eqs. 25-26) | F | "MOG predicts that the wide binaries satisfy Newtonian gravity" (Sec. 4) |

**Q3 answer**
- **No published relativistic MOND theory was found that keeps the EFE quadrupole within the Cassini bound and also keeps an unscreened MOND boost at kAU separations in the same Galactic field.**
- The closest item is Mistele 2023 (AeST). It gives a wide-binary relation between AeST's two limits, but no Solar-System analysis.
- **Where I looked:**
  - full text of the papers above;
  - the arXiv abstracts of Verwayen, Skordis & Boehm 2023, Flanagan 2023, Milgrom 2022 and Sanders 2006;
  - web searches combining "wide binaries" with AeST, TeVeS, relativistic MOND and Cassini, which included an extended search;
  - the relativistic-theory references cited in Park et al. 2026 (refs 5, 12, 38, 49).

---

## Q4. a0 from cosmology in relativistic MOND theories

| Theory / statement | Ref | Location | Grade | Status in authors' words; quote (<=15 words) |
|---|---|---|---|---|
| TeVeS: a0 = (3k)^{1/2}/(4 pi Xi l) (Eq. 62). The a0 ~ H0 link is invoked only as "the empirical connection" (Sec. VII F). | Bekenstein 2004, arXiv:astro-ph/0403694, PRD 70, 083509 | Sec. IV B (Eq. 62), VII F | F | **Empirical input, not derived.** "the empirical connection 𝔞₀∼H₀" |
| BIMOND: the cosmological-constant term is a0^2 times the free function's value, M(0) (after Eqs. 87-89). Lambda ~ a0^2 follows only if that constant is of order unity. | Milgrom 2009, arXiv:0912.0790, PRD 80, 123536 | Sec. VI, after Eq. 89; footnote 21 | F | **Plausibility, not derived.** "only a plausibility not a corollary" |
| Review. In relativistic effective theories (bimetric, Einstein-aether), naturalness of the free function F gives Lambda ~ l^-2 (Sec. III.A, Eqs. 16-17). Unruh/de Sitter is a proposed mechanism (III.B). In the brane picture the link is "put in by fiat" (III.C). Numerically, 2 pi a0 ≈ cH0 ≈ c^2 (Lambda/3)^{1/2} (Eq. 3). | Milgrom 2020, arXiv:2001.09729 (BonnGravity2019 talk) | Sec. III.A-C; Eqs. 3, 5, 16-17 | F | **Not derived; open.** "is still moot" (on a0 tied to H0 or Lambda) |
| Vacuum effect: a0 = (Lambda/3)^{1/2} appears in an Unruh-temperature formula in de Sitter. Presented as a possibility, not a field theory. | Milgrom 1999, arXiv:astro-ph/9805346, Phys. Lett. A 253, 273 | Abstract | A | **Heuristic.** "An actual inertia-from-vacuum mechanism is still a far cry off" |
| AeST: a0 is a free parameter of J. "a0 does not appear in the linear cosmological regime". A numerical relation a0 ~ H0/6 is used only to estimate an energy scale. | Skordis & Zlosnik 2021, arXiv:2007.00082, PRL 127, 161302 | Eq. 2 and cosmology paragraph | F | **Free parameter.** "a0 does not appear in the linear cosmological regime" |
| Khronon: a0 is "empirically measured". Lambda ~ a0^2/c^4 is used only as power counting for the PN expansion (Sec. 3.1). | Blanchet & Skordis 2024, arXiv:2404.06584 | Introduction; Sec. 3.1 | F | **Empirical.** "the cosmological constant scales with the MOND acceleration constant" |
| Khronometric MOND: a0 is an empirical input, noted as comparable to cH0. | Bonetti & Barausse 2015, arXiv:1502.05554, PRD 91, 084053 | Sec. I, II | F | **Empirical; not derived.** (no short verbatim quote recovered) |
| Nonlocal MOND: rho0 = 45 a0^2/(16 pi G) is set by choice of initial condition. The cH0 match is called a coincidence. | Deffayet & Woodard 2025, arXiv:2512.10513 | Sec. 2.2 (Eqs. 9-10) | F | **Coincidence.** "exploits the numerical coincidence between c H0" |
| Dipolar dark-medium model (relativistic; a medium, not modified gravity): Lambda ~ a0^2 is called "a natural consequence", resting on an assumption of one scale with O(1) coefficients (Eq. 3.1). | Blanchet & Le Tiec 2009, arXiv:0901.3114, PRD 80, 023524 | Sec. III (Eq. 3.1); Sec. II, IV | F | **Natural under an assumption of O(1) coefficients.** "a natural consequence of our model" |
| Emergent gravity: a0 = cH0 (Eq. 1.2), a_M = a0/6 in d = 4. Called estimates ("not new laws"). Explicitly not a relativistic formulation (Sec. 6.1). | Verlinde 2017, arXiv:1611.02269, SciPost Phys. 2, 016 | Sec. 1.2, 1.4, 4.4, 6.1 | F | **Heuristic estimate within a non-relativistic argument.** "these scaling relations are not new laws of gravity or inertia" |
| Covariant emergent gravity: a0^2 = Lambda is an observation carried over from Verlinde. The FRW match holds "only up to a prefactor" fixed by the chosen lambda and N. | Hossenfelder 2017, arXiv:1703.01415, PRD 95, 124018 | Sec. 2, 3, 5.2 (Eq. 32) | F | **Imposed via parameter choice.** "only up to a prefactor which depends on λ" |
| Entropic route: A0 = 2c H_deS (Eq. 9), given an assumed T_min equal to the de Sitter temperature. Not a field theory. | Klinkhamer & Kopp 2011, arXiv:1104.2022, Mod. Phys. Lett. A 26, 2783 | Eqs. 4, 8b, 9 | F | **Assumption-based.** "The logical connection between a0 and c H0 is indirect." |
| a0 ≈ a_Lambda/8.3 (Eq. 3); the factor is not derived. Effective theory with no field equations. | Smolin 2017, arXiv:1704.00780, PRD 96, 083523 | Sec. 1, 3, 5; Eq. 3 | F | **Postulated or motivated.** "Where does the observed acceleration scale a₀ come from" |
| Scale-invariant vacuum (not a MOND-kernel theory). The 2017 paper defines no a0; its outward term involves (rho_c/rho)^{1/2} (Eqs. 26-30). A search snippet attributes an a0 tied to density and age to later SIV reviews; not read at source. | Maeder 2017, arXiv:1710.11425, ApJ 849, 158 (F); SIV review arXiv:2311.14569 (S, search snippet only) | Sec. 2.3 | F / S | (no a0 defined in the 2017 paper) |

**Q4 answer**
- **No published relativistic MOND field theory was found that derives a0 from H0, Lambda or the critical density as a consequence of its field equations.**
- In TeVeS, AeST, Khronon, khronometric and nonlocal MOND, a0 is a free or empirical constant. Deffayet & Woodard explicitly call the match a "numerical coincidence".
- BIMOND (Milgrom 2009) and the dipolar medium (Blanchet & Le Tiec 2009) obtain Lambda ~ a0^2 only if a free-function constant is of order unity. Milgrom calls this "only a plausibility not a corollary"; Blanchet & Le Tiec call it "natural".
- The cosmology-derived values (Verlinde a0 = cH0 with a0/6; Klinkhamer & Kopp A0 = 2cH; Milgrom 1999 a0 = (Lambda/3)^{1/2}) come from non-relativistic or heuristic arguments, which the authors describe as estimates or assumptions.
- No paper read derives a0 proportional to c sqrt(G rho).

---

## References fetched

| arXiv id | Title (short) | Read |
|---|---|---|
| 0906.4817 | Milgrom 2009, MOND effects in the inner solar system | full HTML (ar5iv) |
| 1010.1349 | Blanchet & Novak 2011, External field effect of MOND in the Solar system | full HTML + abs |
| 1402.6950 | Hees, Folkner, Jacobson & Park 2014, Constraints on MOND from Cassini | full HTML |
| 1510.01369 | Hees, Famaey, Angus & Gentile 2016, Combined SS and rotation-curve constraints on MOND | full HTML + abs |
| 2401.04796 | Desmond, Hees & Famaey 2024, Tension between RAR and SS quadrupole | full HTML + abs |
| 2602.17884 | Park, Hees, Famaey, Desmond & Durakovic 2026, Improved Cassini constraints | full HTML + abs |
| 2403.09555 | Vokrouhlicky, Nesvorny & Tremaine 2024, Testing MOND on small bodies | full HTML + abs |
| 2304.00576 | Brown (Jones-Smith) & Mathur 2023, MOND as an alternative to Planet Nine | full HTML |
| 1805.12273 | Banik & Zhao 2018, Testing gravity with wide binaries like alpha Cen | full HTML (first 100k characters) |
| 2311.03436 | Banik et al. 2024, Strong constraints from Gaia DR3 wide binaries | full HTML (v3) |
| 1711.10867 | Pittordis & Sutherland 2018, Testing modified gravity via wide binaries and Gaia | full HTML |
| 2205.02846 | Pittordis & Sutherland 2023, Wide binaries from Gaia EDR3 | full HTML |
| 2504.07569 | Pittordis, Sutherland & Shepherd 2025, realistic triple modelling | abstract |
| 2305.04613 | Chae 2023, Breakdown of Newton-Einstein gravity in wide binaries | full HTML + abs |
| 2201.02109 | Chae & Milgrom 2022, Numerical solutions of the EFE in disk galaxies | full HTML |
| 2309.10404 | Chae 2024, Robust evidence from statistically pure binaries | full HTML (first 100k characters) + abs |
| 2502.09373 | Chae 2025, Bayesian 3D modeling of wide-binary orbits | abstract |
| 2601.21728 | Chae et al. 2026, 36 wide binaries with accurate 3D velocities | abstract |
| 2607.14450 | Chae & Yoon 2026, Revisiting data quality control | abstract |
| 2304.07322 | Hernandez 2023, Internal kinematics of Gaia DR3 wide binaries | abstract |
| 2602.24035 | Cookson et al. 2026, Quality framework: no evidence for MOND | abstract |
| 2512.19652 | Saad & Ting 2025, C3PO wide binaries | abstract |
| 2505.21638 | Desmond 2025, MOND successes and failures | abstract |
| 2305.07742 | Mistele 2023, New scale in the quasi-static limit of AeST | full HTML |
| 2007.00082 | Skordis & Zlosnik 2021, AeST | full HTML (ar5iv) + abs |
| 2304.05134 | Verwayen, Skordis & Boehm 2023, AeST quasistatic spherical solutions | abstract |
| 2404.06584 | Blanchet & Skordis 2024, Relativistic Khronon theory | full HTML (first 100k characters) |
| 1502.05554 | Bonetti & Barausse 2015, PN constraints on Lorentz-violating MOND | full HTML (first 100k characters) |
| 2302.14846 | Flanagan 2023, Khronometric theories of MOND | abstract |
| 0912.0790 | Milgrom 2009, Bimetric MOND gravity | full HTML + abs |
| 2208.10882 | Milgrom 2022, Broader view of bimetric MOND | abstract |
| astro-ph/0403694 | Bekenstein 2004, TeVeS | full HTML (first 200k characters) + abs |
| astro-ph/0602161 | Sanders 2006, SS constraints on multi-field MOND | abstract |
| 2512.10513 | Deffayet & Woodard 2025, Nonlocal realization of MOND | full HTML |
| 2311.17130 | Moffat, Wide binaries and MOG | full HTML |
| astro-ph/9805346 | Milgrom 1999, Modified dynamics as a vacuum effect | abstract |
| 2001.09729 | Milgrom 2020, The a0-cosmology connection in MOND | full HTML + abs |
| 0901.3114 | Blanchet & Le Tiec 2009, Dipolar dark matter and dark energy | full HTML + abs |
| 1611.02269 | Verlinde 2017, Emergent gravity and the dark universe | full HTML (first 100k characters) + abs |
| 1703.01415 | Hossenfelder 2017, Covariant version of Verlinde's emergent gravity | full HTML |
| 1104.2022 | Klinkhamer & Kopp 2011, Entropic gravity, minimum temperature, MOND | full HTML + abs |
| 1704.00780 | Smolin 2017, MOND as a regime of quantum gravity | full HTML + abs |
| 1710.11425 | Maeder 2017, Scale invariance of empty space | full HTML (first 100k characters) |
| 1804.04484 | Maeder 2018, Acceleration relation and scale-invariant dynamics | abstract |

Search results only (S), not fetched at source:
- 2301.04368 (Desmond, Bartlett & Ferreira 2023)
- 2311.14569 (SIV review)
- journal references for 2403.09555 (ApJ 968, 47) and 1711.10867 (MNRAS 480, 1778)
