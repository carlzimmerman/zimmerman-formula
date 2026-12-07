PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA13 frozen criteria: a cold-born two-state dark medium with exothermic down-scattering, graded on the record's data

Committed alone, before any PA13 number on a real galaxy, cluster or elliptical is computed. The record check
(`RECORD_CHECK.md`) found no earlier Path A lane on this class. Not blind: the PA7 / PA8 / PA10 numbers are known.
- PA7: collisionless D (NFW from the abundance relations) fails on half A, rms 0.0956 to 0.1268.
- PA8 and PA10: the elastic self-scattering grader is NOT TRUSTED.
- Form B on half A reads 0.0507 / 0.0517.
- The outside model's claims (94-98 % core evacuation, 0.005-0.048 dex residual scatter) are unverified inputs.
Never edited after commit. Departures go in `DEPARTURES.md`, each labelled PRE-RESULT or POST-RESULT and committed alone
before use. kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay ADOPTED. Footings never pooled. Adopts nothing.

## 1. The candidate (as passed in; benchmark numbers unverified)

- **States and symmetry.** A dark medium of two fermion states, chi2 (heavier) and chi1, split by Delta m, protected by
  a dark Z2, with self-scattering through a dark mediator. It has no standard-model charge, no baryon number and no
  photon channel. That is how it meets the owner's 12-06 condition; see RECORD_CHECK.md section 3.
- **Cold-born.** Halos form as chi2, with the collisionless (NFW) profile of the abundance relations below.
- **Process.** chi2 chi2 -> chi1 chi1. Each product gets a centre-of-mass speed v_kick from the energy release
  (v_kick = c sqrt(2 Delta m / m)).
- **Benchmark B0.** sigma0/m = 150 cm^2/g, w = 180 km/s, v_kick = 450 km/s, v_th = 10 km/s, t_age = 10 Gyr, and
  sigma(v)/m = (sigma0/m) / (1 + (v/w)^4) for v > v_th, 0 for v <= v_th. Here v is the relative speed of the pair.

## 2. The depletion law: the outside model's formula is replaced

The outside formula rho_f = rho_0 / (1 + f_esc sigma v rho_0 t) is not adopted.
- **Derivation.** Identical-particle events happen at (1/2) n2^2 sigma v_rel per volume, and each removes two chi2. So
  d rho2/dt = -(sigma/m) v_rel rho2^2, which gives rho2(t) = rho0 / (1 + k), with k = (sigma(v_rel)/m) v_rel rho0 t.
- **Escape.** A fraction f_esc of the chi1 products leave. The rest stay as chi1, so
  rho_f = rho2 + (1 - f_esc)(rho0 - rho2) = rho0 [1 - f_esc k / (1 + k)].
- **Where the outside formula fails.** It agrees only when f_esc = 1. For f_esc < 1 it lowers the conversion rate instead
  of keeping the retained products. For example, at f_esc = 1/2 and k -> infinity it gives 0 where the rate equation
  gives rho0 / 2.

**Escape fraction (derived, isotropic kick in the pair frame).**
- Pair-frame speed of each product: u = sqrt(v_kick^2 + (v_rel/2)^2).
- Pair centre-of-mass speed: V = sqrt(3/2) sigma_1D.
- The product's lab speed^2 is V^2 + u^2 + 2 V u mu, with mu uniform on [-1, 1]. So
  f_esc = clip((1 - mu*) / 2, 0, 1), with mu* = (v_esc^2 - V^2 - u^2) / (2 V u). For V = 0, f_esc = [u > v_esc].

**Local speeds.**
- sigma_1D(r) comes from the isotropic Jeans equation of the initial NFW medium in the total initial potential (medium
  plus baryons): sigma^2 = (1/rho) integral_r^Rmax rho G M_tot / r'^2 dr', with Rmax = 300 kpc.
- v_rel = (4/sqrt(pi)) sigma_1D, PA7's convention.
- v_esc(r) = sqrt(-2 Phi(r)). Phi is the initial potential: the untruncated NFW analytic potential plus the baryons
  (rotmod mass, held at its last-radius value as a point mass beyond that radius), with Phi(infinity) = 0.

**Stated approximations.** Each is chosen in advance. None is a tuned number. Their direction is stated:
1. The potential, sigma_1D and v_rel are held at their initial values. The real loss of mass would lower v_esc and raise
   the depletion.
2. Retained kicked products stay at their birth radius. In reality they would move to larger orbits, lowering the inner
   density.
3. No re-equilibration or adiabatic expansion of the remaining medium.
4. One speed per radius, not a thermal average.

Approximations 1 to 3 all leave more inner medium than the full dynamics would. This lane's depletion is therefore a
lower bound on evacuation, conditional on 4. A FAIL because cores are too dense is weakened by this. A FAIL because
cores are too empty is strengthened. RESULT.md must say which way any FAIL goes.

**Halo mass at the data radii.** M_f(r) = M_NFW(r) - integral_0^r 4 pi r'^2 (rho0 - rho_f) dr'. Here M_NFW is PA7's
analytic mass, and the deficit is integrated on the radial grid RG = geomspace(1e-3, 300 kpc, 400) by the trapezoid rule
in ln r, with the inner 1e-3 kpc ball's deficit taken at its full density times its volume. At sigma x 0 the deficit is
zero and the halo is D exactly (difference 0.0).

## 3. Initial halos and grader: PA7's, imported read-only

- **Relations.** `pa7.py` is imported read-only: the SHMRs Moster 2013 (M) and Behroozi 2013 (B), the c(M) relations
  Dutton-Maccio 2014 (DM) and Duffy 2008 (Du), all PROVISIONAL as in PA7. All four combos are graded and all four are
  reported.
- **Halo mass.** M200c comes from the median inverted SHMR at M* = Upsilon L36, separately at every one of the 91
  Upsilon values (no interpolation).
- **No baryon response.** PA7's AC path is NOT TRUSTED, so it is not used.
- **Scatter.** sigma_log M200 = 0.20 dex and sigma_log c = 0.11 dex, uncorrelated.
  - Z pass: exact medians.
  - MC pass: 20 draws, seeds 7000 + k (PA7 `draws`), one draw per galaxy shared by all Upsilon. This is the outside
    model's "full scatter".
- **Grader.** PA7 `grade` (PA5 `fit_mean` / `pool`), half A (89 galaxies, PA5 hash), the grader's own disc Upsilon grid
  0.30..1.20, bulge 1.4 Upsilon. Prediction log10(g_B + g_halo).
- **Gate T2.SPARC.** Pooled weighted rms <= 0.0660 and 0.50 <= U_median <= 0.80.
- **Footings.** a0 enters no halo row, so halo rows read the same on both footings. Form B law-only (with T) is printed
  beside them per footing, together with the information subset g_B(Upsilon 0.5) < 0.1 a0 per footing. Footings are
  never pooled.

## 4. Trust checks (run before any real-galaxy number is printed; all must pass for a PASS word)

| id | check | tolerance |
|---|---|---|
| K1 | sigma x 0 on real half A reproduces PA7's D zero-scatter rms for the 4 combos (pa7_A.json: 0.1115 M-DM, 0.0956 M-Du, 0.1180 B-DM, 0.1012 B-Du, read to full precision from the json) | 1e-6 |
| K2 | closed-form rho_f against an RK4 integration of d rho2/dt = -(sigma/m) v rho2^2 with a fraction f_esc of products removed, over a grid of k in [1e-3, 1e3] and f_esc in {0, 0.3, 0.7, 1} | 1e-6 relative |
| K3 | f_esc formula against 1e6 isotropic Monte Carlo kicks at 12 (V, u, v_esc) triples | 2e-3 absolute |
| K4 | the baryon-potential integrator against analytic Hernquist -GM/(r+a) on RG (M 1e10, a 2 kpc); Jeans integrator against the singular isothermal sphere (sigma^2 = V^2/2) between 0.1 and 30 kpc | 1e-3 relative |
| K5 | grid convergence: the B0 halo g at the data radii (M-DM, Z, all Upsilon) on 400 vs 800 radial points | max 0.002 dex |
| K6 | planted pass: synthetic curves from the B0 model itself (M-DM, Z, true Upsilon 0.50, Gaussian eV noise, seed 9400) graded by the same compiler | must PASS T2.SPARC |
| K7 | planted fail: the same generation with every halo mass +0.5 dex, graded by the unshifted compiler | must FAIL T2.SPARC |

What happens when a check misses:
- **A FAIL word** needs K1 to K6. K6 shows the grader can return a pass when the model is true.
- **A PASS word** needs K1 to K7. K7 shows a wrong halo assignment is caught. PA10's planted fail was absorbed by the
  per-galaxy Upsilon.
- **Any other miss** of K1 to K5 makes the lane's SPARC word NOT EVALUABLE (grader not trusted).

## 5. Twins (real half A, B0, M-DM, Z), each written to `pa13_twins.json`

- W: w -> infinity (sigma = sigma0 at every v > v_th).
- V: v_kick = 50 km/s.
- S: sigma x 0 (this is D, as in K1).

A twin bites if the pooled rms moves by >= 5 % relative or the word flips. A twin that does not bite is reported with
its reading. In particular, S not biting means the mechanism is inert on SPARC at B0. Twins do not change a word.

## 6. Words

- **Per row** (combo x pass), SPARC half A: PASSES / FAILS T2.SPARC / NOT EVALUABLE. The MC word comes from the median
  rms and median U over the 20 draws. The 16 / 84 % range and the fraction of draws passing are printed beside it.
- **Class word on SPARC:**
  - A ROW PASSES ON HALF A (then half B is read once, only for passing rows, with `HALF_B_LIST.md` committed first, and
    the words become A ROW PASSES ON A AND B / PASSES ON A ONLY);
  - NO REGISTERED ROW PASSES ON HALF A;
  - NOT EVALUABLE (grader not trusted).
- **Both footings.** Halo rows carry the same word on both, stated twice. Form B is printed beside them.
- **Ellipticals (QX5 `EL`, 7 systems, 2 / 4 / 8 Re), X-COP clusters (QX5 `XC`, 7 systems) and groups (QX5 `GR`).**
  These are the record's tables, read through PA9's import of `qx5.py`; nothing is downloaded.
  - Word: NOT EVALUABLE. The record has no forward halo compiler for these classes (PA6: D has no word there), so the
    medium cannot be predicted without using each system's own mass.
  - Information: at each data radius, with sigma_1D = V_c/sqrt(2) from M_obs, v_esc from M_obs (point mass beyond the
    last radius), and rho_dark from d(M_obs - M_b)/dr, the depletion fraction f_esc k/(1+k) is printed. Where it is
    < 0.05 at every radius, the class is printed as "reduces to D here".
- **Bullet Cluster.** NOT EVALUABLE: the record holds no Bullet table. Information: sigma(v)/m at v = 3000 and 4700 km/s.
- **Faint gas-rich UDGs.** NOT EVALUABLE (owner's standing rule).
- **Not graded.** Solar System, wide binaries, KiDS, CMB, BBN, relic abundance, survival of a cold-born chi2 population.
  These are listed as open.

## 7. Outside claims, checked as information (never a gate word)

- Core evacuation: 1 - M_f(<r) / M_NFW(<r) at r = 1 kpc and at r = r_s, at Upsilon 0.50 (M-DM, Z), as a median and a
  range over half A. The claim is 94-98 %.
- Residual scatter: the pooled rms of each row. The claim is 0.005-0.048 dex.

## 8. House rules

- **Files.** One script `pa13.py`, run as `python3 -I -B` with `nice -n 15`, one process. Outputs `pa13.out` /
  `pa13.json`.
- **Lean.** `PA13.lean` (`decide` on integer facts read from pa13.json) must exit 0. `PA13_MUTATE.lean` (one fact
  flipped) must exit 1.
- **Banner and wording.** The banner line goes on every file. The component is called the dark medium. Words never used:
  confirms, supports, rules out, proves, favours, closes, derived (as a claim about the record's theory).

kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay ADOPTED. Footings never pooled. A pass is not an adoption.
Adopts nothing.
