# BHR1 frozen criteria: form B's black-hole relations, derived and tested on disk

Lane BHR1, 2026-12-10. Carl's decision (2026-12-10). Committed ALONE, before any script, fit or number from data.
Information only: adopts nothing, changes no gate word. kappa = 1/2 (P6), X = 5.41 (P11) and L* (P14) are FITTED.
Footings never pooled: canonical rho = Omega_L rho_crit, alt rho = rho_crit (P7), with H0 = 67.40 km/s/Mpc and
Omega_L = 0.6847 (DRV1 data row). Cold dark energy is a gravitating field component, never "cold dark matter".
The static black-hole metric itself belongs to the sibling lane BHS1; BHR1 does not derive it or touch its files.

Fixed constants (frozen): G = 6.674e-11, c = 2.99792458e8, Msun = 1.989e30 kg, hbar = 1.0546e-34, k_B = 1.3807e-23,
electron-scattering opacity kappa_es = 0.0346 m^2/kg (X_H = 0.73), radiative efficiency eps = 0.1,
t_Edd = sigma_T c / (4 pi G m_p) (computed), Salpeter time t_Sal = eps/(1 - eps) t_Edd. Background for ages:
flat, Omega_m = (1 + X) Omega_b with Omega_b = 0.04924 (record), radiation ignored (error < 1 % on ages at z < 20).

## Data on disk (no network; nothing fetched)

- `horizon_cluster_2026_11_05/data/vandenbosch_source.html` (van den Bosch 2016 Table 2 HTML: M_BH, sigma, L_K, R_e).
  The 16 entries that `bh_upper_limit_audit.json` traced to upper limits are EXCLUDED (primary); kept as a variant.
- `horizon_cluster_2026_11_05/data/gaspari.json` (85 optical rows: M_BH, sigma, M_bulge, R_e): second, independent
  M-sigma read. Not pooled with vdB (overlap).
- `horizon_cluster_2026_11_05/data/davis.json` (Davis 2019, 48 spirals, sigma and v_max): M_BH-V_f.
- `horizon_cluster_2026_11_05/data/galaxies.json` (104 rows, M_BH, M_sph, M_gal, R_e,sph): M_BH-M_b.
- `opus_49_doorB/kp1_z7p04_lensed_lrd_results.json`: A2744-QSO1, z = 7.0451, M = 10^(7.7 +- 0.3).
- GN-z11 (z 10.6, M ~ 1e6, record text in `neon_push/04_OTHER_OPEN_PROBLEMS.md`): read as stated, no error bar.
- UHZ1: no numbers on disk -> DERIVED ONLY (the fetch list goes in RESULT; no fetch without Carl's GO).

## Relations, equations (written before any number) and frozen words

Each relation gets: PREDICTED + one of CONSISTENT / TENSION / INCONSISTENT, or DERIVED ONLY; plus "a0 appears: yes/no".
Slope rule (frozen): bootstrap (2000 resamples, seed 20261210) 68 % and 95 % intervals of the fitted slope.
CONSISTENT if the predicted value is inside the 95 % interval; TENSION if outside 95 % but the offset is < 3 times the
68 % half-width; INCONSISTENT otherwise. Fits: ordinary least squares of log M_BH on log x (primary), and the
symmetric bisector (variant, reported, not graded). Normalisation rule: predicted log M at the pivot against the fitted
intercept with the same 95 % / 3x rule, but the intrinsic scatter is added in quadrature to the interval
(normalisation is graded against the population, not the mean's error).

### R1 M_BH-sigma (King momentum balance) in form B

Equation (derived in RESULT, certified in Lean): a shell of gas fraction f_g in an isothermal tracer with dispersion
sigma feels g(R) = 2 sigma^2 / R (hydrostatics, theory-free). Form B's law g_N = g^2/(a0 + g) gives the baryonic
mass M_b(R) = R^2 g_N / G, so the shell weight is

  W_B(R) = f_g M_b(R) g(R) = (4 f_g sigma^4 / G) * g/(a0 + g) = W_King / (1 + a0 R / (2 sigma^2)).

Eddington momentum L_Edd/c = 4 pi G M_BH / kappa_es balancing the maximum weight gives

  M_sigma = f_g kappa_es sigma^4 / (pi G^2)              (Newtonian side, R << 2 sigma^2/a0)
  M_sigma(R_h) = M_sigma / (1 + a0 R_h / (2 sigma^2))   (halt radius R_h; named assumption R_h = R_e)

Two readings of f_g (frozen, never pooled with each other):
- R1-rule5: the cold field is counted once at share X (P15) -> f_g = 1/(1 + X) = 0.156.
- R1-law: the bulge's dynamical mass is baryons only (the law's halo is phantom, nu -> 1 there) and all baryons were gas
  at the halt -> f_g = 1.
Predicted slope 4 (both). Predicted normalisation at sigma = 200 km/s from the formula, per reading.
R1-low-sigma (the form-B-only signature): fit log M = a + b log(sigma/200) + c log10(1 + x), x = a0 R_e/(2 sigma^2),
per footing. Predicted c = -1 (form B, R_h = R_e); LCDM King predicts c = 0. Graded by the slope rule on c; also report
whether c = 0 is excluded at 95 %. a0 appears: no in the slope and normalisation; yes in c.

### R2 M_BH from a fixed baryon fraction (deep regime)

Named assumption: M_BH = eps_b M_b. Deep-regime AQUAL virial relation (exact for isolated deep systems, inherited by
form B's deep limit nu(y) sqrt(y) -> 1): sigma_1D^4 = (4/81) G M_b a0, and BTFR V_f^4 = G M_b a0. Hence

  M_BH = eps_b (81/4) sigma^4 / (G a0),   M_BH = eps_b V_f^4 / (G a0),   M_BH proportional to M_b.

Predicted slopes: 4 (sigma), 4 (V_f, Davis spirals), 1 (M_sph, and M_gal as a variant; gas not on disk: named bias).
a0 cross-check (frozen): a0_est = (81/4) sigma^4 / (G M_sph) per object; median a0_est/a0 per footing. The deep
reading predicts 1. If the median is above 3 or below 1/3, the deep reading does not apply to bulges.
a0 appears: yes.

### R3 Sphere of influence against r_M

  r_infl = G M_BH / sigma^2,   r_M = sqrt(G M_BH / a0),   (r_M / r_infl)^2 = sigma^4 / (G M_BH a0) = g(r_infl)/a0
  (up to the order-unity factor of the tracer). On R1's M_sigma: (r_infl/r_M)^2 = f_g kappa_es a0/(pi G), a constant.
The BH "governs an a0 zone" only if r_M < r_infl, i.e. sigma^4 < G M_BH a0. Test: per object, per footing, the value
Q = sigma^4/(G M_BH a0); report min, median, the count with Q < 1, and the count with r_infl > L* (25 pc, unscreened).
PREDICTED: Q > 1 for every object. CONSISTENT if 0 objects have Q < 1; TENSION if 1-2; INCONSISTENT if >= 3.
a0 appears: yes (definitionally).

### R4 Early SMBHs

Form B's background: Omega_m = (1 + X) Omega_b, a0 constant (P8), cold field diluting as dust (P9). Linear growth and
halo abundance follow the reference (P16: fast systems, v > v*(z), take the reference layout). Eddington growth:

  M(t) = M_seed exp((t - t_seed)/t_Sal),  required seed  M_seed,min = M_obs exp(-(t(z_obs) - t(z_seed))/t_Sal).

Neither a0 nor X enters t_Sal; ages enter through Omega_m = (1 + X) Omega_b only. Bound on the law's boost: a halo with
g_vir < a0 collapses with free-fall time shortened by at most nu(y_vir)^(-1/2); the gain in e-folds is computed.
Seeds at z_seed = 20 and 25. Objects: QSO1 (disk), GN-z11 (record text), UHZ1 (DERIVED ONLY).
PREDICTED: M_seed,min per object; word CONSISTENT if M_seed,min <= 1e5 Msun (heavy-seed ceiling, frozen) at z_seed 25,
TENSION if 1e5-1e6, INCONSISTENT above. The comparison with LCDM is reported (expected identical, both footings).
a0 appears: no (expected).

### R5 GW speed, dipole radiation, PTA-band dynamics

Equations: c_T^2 = 1/(1 - c13) (P13), clock map c13 = c1 + c3 = 0 -> c_T = 1. Khronometric (alpha, beta, lambda) =
(c14, c13, c2); with alpha = beta = 0 the BH sensitivities vanish in the literature (Ramos-Barausse 2019) and dipole
flux is zero; the screened action is GR (PNX1). Effective c14 from the clock mass, c14_eff = 2 mu_K^2/k^2 (PNX1
departure), with mu_K from FPC1 A5 ((mu_K R)^2 / 2 = 7e-12 at 10 kpc), at LIGO and PTA wavelengths.
GW170817 bound: -3e-15 < c_T - 1 < 7e-16 (literature constant, frozen here).
PTA final parsec: g/a0 at separations 0.01, 0.1, 1, 10 pc for M = 1e8, 1e9, 1e10 Msun, and nu - 1 there.
PREDICTED: c_T = 1 (CONSISTENT with GW170817 if |c_T - 1| < 3e-15); dipole 0; nu - 1 < 1e-3 in the PTA band.
DERIVED ONLY for dipole and PTA (no binary data on disk). a0 appears: no.

### R6 Charge budget (P9-P11, P15)

Equations: the cold charge current n obeys d_mu J^mu = 0 (P9); baryon accretion moves no charge. Charge captured by a
hole: collisionless capture dN/dt = n sigma_cap v, sigma_cap = 16 pi (G M/c^2)^2 (c/v)^2 (lower bracket);
Bondi-Hoyle-Lyttleton 4 pi G^2 M^2 rho / v^3 (upper bracket, as if the field could dissipate). Share carried by a hole:
X_BH = Mdot_cold / Mdot_b. Shift of the local charge/baryon ratio in a cluster core from the BCG hole: M_BH/M_b,core.
DERIVED ONLY (no inputs on disk for rho_cold in cores). Numbers only as brackets with stated inputs.
PREDICTED: X_BH << X; shifts << the G13a and G11a residuals. a0 appears: no.

### R7 Hawking temperature and the horizon-a0 link

Schwarzschild surface gravity (as acceleration) kappa_s = c^4/(4 G M). Setting kappa_s = a0: M_a0 = c^4/(4 G a0);
T_H = hbar kappa_s/(2 pi c k_B) = T_Unruh(a0) identically. de Sitter T_dS = hbar H/(2 pi k_B). From P5-P7,
a0 = kappa sqrt(3/(8 pi)) c H_ref with H_ref = H0 sqrt(Omega_L) (canonical) or H0 (alt), so
T_dS(H_ref)/T_U(a0) = 1/(kappa sqrt(3/(8 pi))) = 5.79 on both footings (a rewriting of P5-P6, not a new link).
Look-elsewhere (frozen): the set S of "simple" constants p/q * pi^m * sqrt(n) with p, q in 1..9, m in {-1, 0, 1},
n in {1, 2, 3, 5, 6}; the fraction of log-space in [1, 20] within +-5 % of some member of S is the chance that a
random target "matches"; any claimed match (2 pi, 6, ...) with that chance above 0.05 is NUMEROLOGY.
PREDICTED: identity (restatement). a0 appears: yes (by construction).

## Controls

- K0 (Newtonian / LCDM limit): a0 -> 0 in W_B returns King's W = 4 f_g sigma^4/G exactly; f_g = Omega_b/Omega_m
  returns King's textbook M_sigma; the energy-driven Silk-Rees balance (L_Edd against the binding power of the shell,
  sigma^5 scaling) is reported for its slope 5 only, normalisation not graded (K0b). Ages: Omega_m = 0.3153 reproduces t(z = 0) = 13.8 Gyr within 1 %.
- K1 (data): the fit pipeline recovers a planted slope 4.0 and 5.0 from mock catalogues with the real sigma sample and
  0.4 dex scatter, within the 95 % interval.
- MUTATE (separate outputs, `*_MUTATE.*`): M1 sign flip of the law (g_N = g^2/(a0 - g)) must change c's prediction;
  M2 f_g x 10 must move the normalisation by +1 dex; M3 planted c = -1 mock must be recovered; M4 a0 -> 100 a0 must
  make R3 have Q < 1 for some objects. Each mutation must bite (exit 1 if it does not).
- Look-elsewhere null for R7 as above; for any other numerical coincidence found, the same set S.

## By-hand guesses (before any number)

- R1 slope: observed ~ 4.4-5.5 -> TENSION with 4 (OLS). Normalisation: R1-rule5 ~ 3e8 at 200 km/s -> CONSISTENT;
  R1-law ~ 2e9 -> TENSION or INCONSISTENT. R1-low-sigma: c poorly measured (lever arm < 0.2 dex) -> CONSISTENT with
  both -1 and 0 (no power).
- R2: M_BH-V_f slope far above 4 (Davis report ~10) -> INCONSISTENT; M_BH-M_sph slope ~1.1-1.3 -> TENSION;
  a0_est/a0 ~ 10-30 -> deep reading does not apply to bulges.
- R3: Q min ~ 10, median ~ 300 -> CONSISTENT (no hole governs an a0 zone).
- R4: QSO1 seed ~ 1e3 at z 25, GN-z11 ~ 1e2 -> CONSISTENT, identical to LCDM.
- R5: c_T = 1 -> CONSISTENT; dipole 0; PTA nu - 1 ~ 1e-5.
- R6: X_BH ~ 1e-3 or less.
- R7: identity; 5.79 near 2 pi (8 % off) and 6 (4 % off): look-elsewhere chance high -> NUMEROLOGY.

## Lean certificate (frozen scope)

`BHR1.lean`, standalone, real-field algebra: (a) W_B = W_King * g/(a0 + g) from the law; (b) M_sigma from the momentum
balance; (c) (r_infl/r_M)^2 = f_g kappa_es a0/(pi G) on M_sigma; (d) deep fixed-fraction M_BH = eps (81/4) sigma^4/(G a0)
from the virial relation; (e) T_H(M_a0) = hbar a0/(2 pi c k_B) = T_U(a0); (f) T_dS/T_U = 1/(kappa sqrt(3/(8 pi))) from
the tie. Axioms allowed: propext, Classical.choice, Quot.sound; no sorry. `BHR1_MUTATE.lean` twins with a wrong factor
must fail to compile (exit 1).

Peak RSS < 4 GB; disk watchdog (pause < 15 GB, resume > 20 GB); no network; no git gc.
