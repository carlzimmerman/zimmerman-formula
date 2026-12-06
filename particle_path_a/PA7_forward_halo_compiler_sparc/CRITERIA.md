PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA7 criteria: a forward halo compiler for the dark medium, graded by the record's SPARC grader

Frozen before any halo prediction is graded. Lane id PA7 checked free (`ls particle_path_a/`, `git log -5 --
particle_path_a`: last PA6 93bacc10ce). The only number computed before this file: half A holds 89 of 175 SPARC galaxies
(24 with Vflat = 0 in the table), a sample count, no grade. kappa = 1/2 FITTED. Form B, rule 6 and P9 stay ADOPTED.
Nothing here is adopted; a pass is not an adoption. Inside this folder the extra cold component is the dark medium.

## 0. Owner's words and purpose

Owner, coordinating chat, 2026-12-06: "can you swing this now Halo forward-prediction lane (path A): real SPARC galaxies
through the record's grader with no per-galaxy fitting. It is the test PA6 named as missing". PA6 (RESULT.md:16-25,
:90-97) held 7 cold dark-medium genomes (D, DS, DB, F at xi 0.345 and 0.2, S at c_L 1e-6 and 1e-5 c) at NOT DECIDED
because no forward halo compiler existed. This lane builds one and reads PA6's T2.SPARC gate with it.

## 1. Grader (read-only import, not re-implemented)

PA5's `pa5.py` imported read-only (as PA6 does): `P5.fit_mean`, `P5.pool` (PA3 P5 grader), SPARC rotmod via QX8
`load_sparc` (`P5.Q.GALS`), the grader's own mass-to-light convention: per galaxy the disc Upsilon is taken from the
grid 0.30..1.20 (step 0.01), bulge 1.4 Upsilon, gas 1.33 MHI already in Vgas; the grader picks the grid value with the
least weighted squared log residual. Gate T2.SPARC (PA6 CRITERIA.md:84): pooled weighted rms <= 0.0660 and
0.50 <= U_median <= 0.80. A halo row's prediction is log10(g_B(R, Upsilon) + g_halo(R, Upsilon)) with no T term (T
belongs to form B's law only). Footings: a0 enters no halo row; it enters form B's row (with T, as PA6 KA2a) and the
information subset (section 6). Footings never pooled.

## 2. Classes (PA6 held classes at PA6's parameter values)

| class | forward model here | "unlike baryonic matter" (no SM baryons, no EM / strong interaction, no mirror copy) |
|---|---|---|
| D | collisionless cold dark medium, NFW halo | yes: gravity only |
| DS | D with self-scattering: isothermal Jeans core (with the galaxy's baryon potential) joined to NFW at r1 where rate x age = 1 | yes if the scattering mediator is not a standard-model field (stated property of the class; no mirror sector) |
| DB | D with velocity-dependent scattering on baryons | NOT EVALUABLE: PA6's strength is a placeholder and no baryon-heating compiler exists; also it couples to baryons, so the owner's condition needs a stated non-EM, non-strong portal that PA6 never specified |
| F (xi 0.345, 0.2) | NOT EVALUABLE: m_f >= 274 eV is warm-ish; the free-streaming suppression of c(M) at dwarf masses is not compiled. As information only, the Pauli ceiling at the innermost data radius is checked against the D halo (if never binding, F = D except for c(M) suppression, which would lower inner densities, so a D FAIL does not carry to F) | yes (fermion, gravity only) |
| S (c_L 1e-6, 1e-5 c) | NOT EVALUABLE: no compiler for the collapse of an elastic solid medium (shear rigidity changes halo formation) | yes as stated in PA6 (three-scalar solid) |

DS parameter sets (both registered, both reported): DS1 = PA6's genome, sigma/m = 1 cm^2/g constant; DS2 = the paste's
sigma(v)/m = 3 / (1 + v^2 / w^2)^2 cm^2/g, w = 200 km/s. Rate per particle Gamma = rho (4/sqrt(pi)) sigma_v sigma(v_eff)/m,
v_eff = (4/sqrt(pi)) sigma_v, t_age = 10 Gyr, 1 cm^2/g = 0.1 m^2/kg. Jeans core: rho = rho0 exp(-(Phi_dm + Phi_b)/sigma0^2),
Phi(0) = 0, Poisson for the medium with the baryon potential from the spherical baryon mass M_b(<r) = r V_B^2 / G
(rotmod components at that Upsilon; constant beyond the last radius; M_b -> 0 linearly in r^3 inside the first radius).
Matching at r1: rho_iso(r1) = rho_NFW(r1) and M_iso(<r1) = M_NFW(<r1), solved for (rho0, sigma0) by damped Newton from
the no-core start, with r1 updated from sigma0 (fixed point, at most 8 outer steps). Cases that do not converge (relative
residual > 1e-4) fall back to NFW and are counted; if more than 2 % of a row's cases fail, that row is NOT EVALUABLE.

## 3. Frozen population inputs (all PROVISIONAL: coefficients from the papers as remembered; the arXiv abstract pages
of 1205.5807 and 1402.7073 were read and do not print them, so none is checked)

Cosmology for densities: h = 0.674, rho_crit = 277.5 h^2 Msun/kpc^3. Halo mass is M200c (200 x critical).

- SHMR-M: Moster, Naab & White 2013 (arXiv:1205.5807) z = 0: M*/M = 2N [(M/M1)^-beta + (M/M1)^gamma]^-1, log M1 = 11.590,
  N = 0.0351, beta = 1.376, gamma = 0.608; M taken as M200c (PROVISIONAL mass definition).
- SHMR-B: Behroozi, Wechsler & Conroy 2013 (arXiv:1207.6105) z = 0: log M* = log(eps M1) + f(log(M/M1)) - f(0),
  f(x) = -log10(10^(alpha x) + 1) + delta (log10(1 + e^x))^gamma / (1 + exp(10^-x)); log eps = -1.777, log M1 = 11.514,
  alpha = -1.412, delta = 3.508, gamma = 0.316. M is Mvir (Bryan-Norman, Delta_c = 97.0 x critical for Omega_m 0.27);
  converted to M200c through the NFW profile with the c relation in use (iterated to 1e-8).
- Both SHMRs are inverted as median relations (M* -> M200 at the median), as the paste's spec did; M* = Upsilon x L36
  (disc Upsilon applied to the total 3.6 micron luminosity; the bulge's 1.4 factor is not split, stated).
- c-DM: Dutton & Maccio 2014 (arXiv:1402.7073) NFW, 200c, z = 0: log10 c = 0.905 - 0.101 log10(M200 / (1e12 h^-1 Msun)).
- c-Du: Duffy et al. 2008 (arXiv:0804.2486) full sample, 200c, z = 0: c = 5.71 (M200 / (2e12 h^-1 Msun))^-0.084.
- Scatters: sigma_log M200 = 0.20 dex at fixed M*, sigma_log c = 0.11 dex at fixed M200, uncorrelated (the paste's values;
  used for both relations).
- Four relation combos (M-DM, M-Du, B-DM, B-Du), all reported. Choosing among them after results is SELECTION and is
  labelled so.

## 4. Baryon response (both reported)

- none: NFW as above (dark mass only).
- AC: Blumenthal adiabatic contraction, baryons initially distributed like the medium: r_i M_dm(r_i)(1 + M_b,tot / M200)
  = r_f [M_b(r_f) + M_dm(r_i)], M_b,tot = M_b(<R_last). For DS + AC the contracted profile is the outer profile matched
  to the Jeans core.
- Upsilon dependence for AC and DS: computed at QX8's nodes Upsilon = 0.30, 0.42, 0.60, 0.85, 1.20 and interpolated in
  log g vs ln Upsilon onto the grader's grid. Check: at Upsilon 0.50 and 0.72 (QX8 HELD) the interpolated log g differs
  from direct computation by <= 0.01 dex at every point, else the row is NOT TRUSTED.

## 5. Passes

- Z (zero scatter): exact median relations.
- MC (cosmic variance): per galaxy one draw of (d log M200, d log c) per realisation, shared by all Upsilon; seeds
  7000 + k; 50 draws for D, 20 for DS. Word from the median over draws of rms and of U_median; printed beside it the
  16 / 50 / 84 percentiles of rms and the fraction of draws passing.

## 6. Grading, sample discipline

- Half A (PA5 host hash, sha256(name) % 2 == 0; 89 galaxies) first, every class / combo / response / pass.
- Half B is read once, only for rows that PASS T2.SPARC on half A, with that list committed (DEPARTURES-free, as a file
  `HALF_B_LIST.md`) before the read. If no row passes on A, half B stays unread.
- Full sample for halo rows: not reported unless half B is read; then A + B is reported as well (nothing is fitted, so it
  spends no further freedom, but its word is information only; the gate word is A then B).
- Information subset: points with g_B(Upsilon 0.5) < 0.1 a0, per footing, same grader on the masked points; never a gate
  word.

## 7. Information-only rows (POST HOC, never a gate word)

(a) oracle: M200 such that the NFW V_max (c from the relation) equals Vflat (table; last Vobs where Vflat = 0); uses
kinematics. (b) per-galaxy fitted D: grid log M200 9.0..13.5 step 0.05, d log c -0.5..0.5 step 0.05, Upsilon by the
grader. (c) form B law-only (with T) on the same galaxies, each footing, beside every halo row.

## 8. Known answers and twins (before any gate word; a miss makes the lane NOT TRUSTED)

- KA1: form B law-only through the imported grader on the full sample: 0.056047 / 0.055826 within 1e-6 (PA6 KA2a).
- KA2: NFW M(<r200) = M200 and V_max / V200 = sqrt(0.2162166 c / (ln(1 + c) - c/(1 + c))) at r = 2.16258 r_s, to 1e-6.
- KA3: DS at sigma/m = 1e-8 cm^2/g returns D's rms to 1e-6 (both responses).
- KA4 mock recovery: synthetic curves = the compiler's own D halo (M-DM, none) at true Upsilon 0.50 with one MC draw of
  the scatters plus Gaussian velocity noise eV, on the real baryon profiles of half A. (i) noise 0, scatter 0: the Z
  pass returns rms < 1e-6 and U_median 0.50. (ii) a per-galaxy 1-D fit of d log M200 (c and Upsilon at their true values)
  recovers the injected 0.20 dex as a standard deviation in [0.15, 0.25] over galaxies not at the grid edge.
- Twins on D, M-DM, none, Z, half A: halos shuffled between galaxies (seed 11), M200 doubled, a units error (G off by
  1e3). A twin bites if its rms moves by >= 10 % relative or its word flips. A twin that does not bite is reported.

## 9. Words

Per class, combo, response, pass and footing: PASSES T2.SPARC / FAILS T2.SPARC / NOT EVALUABLE. Lane word per class:
- A ROW PASSES ON A AND B: at least one registered row passes on half A and on half B (with the number of rows tried);
- NO REGISTERED ROW PASSES ON HALF A: every graded row fails on half A (both passes);
- PASSES ON A ONLY: passes on A, fails on B;
- NOT EVALUABLE for DB, F, S as in section 2.
A pass would unblock PA6's Tier 2 SPARC cell for that class only (PA6's T2.EL, X-COP, groups, LSB, KiDS and WB cells
stay NOT EVALUABLE); it does not clear PA6's cascade and adopts nothing. A FAIL here is for these relations, scatters
and responses; it is not a statement about cold dark media in general.

## 10. House rules

One script `pa7.py`, stages resumable (cache in `cache/`, < 1 GB), at most 6 processes under 2 GB, `python3 -I -B`, disk
>= 158 GB free before each stage. DEPARTURES.md append-only, each committed alone before use. Lean `PA7.lean` (exit 0)
and `PA7_MUTATE.lean` (must fail). Never confirms, supports, rules out, proves, favours, closes, derived. kappa = 1/2
FITTED. Adopts nothing.
