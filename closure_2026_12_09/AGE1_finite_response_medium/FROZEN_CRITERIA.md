# AGE1 FROZEN CRITERIA: a finite response time of the medium (one forced tau for the HUDs AND the wide binaries?)

> Committed ALONE, before any script of this lane, any run and any number of this lane. Changes after this commit go
> in an append-only `DEPARTURES.md`, each entry committed alone before it is used, saying which numbers had been seen.
>
> **Every output of this lane carries these lines:** information only; adopts nothing; changes no gate word (that is
> Carl's decision). kappa = 1/2 and 5.41 FITTED. a0 = c H0 / 5.79 on both footings (canonical 9.3603e-11, alt
> 1.1312e-10 m s^-2), never pooled. Form B, rule 6 and P9 stay ADOPTED. Cold dark energy is a gravitating field
> component, never a particle. No network fetch of any kind.

Lane folder F = `closure_2026_12_09/AGE1_finite_response_medium/`. Lane id checked free 2026-12-09
(`git log --oneline --all | grep AGE1`: none; `ls closure_2026_12_09`: none; the only repo hits are the substring
"STAGE1" in VKZ1 / VKZ2).

## 0. Question, and what is on the record (not blind)

Carl asked (2026-12-09) for a way for his theory to pass G10c, and approved a physics route beside the data route
(RHC1). The idea tested: the medium that carries the law's phantom has ONE finite response time tau. (i) A source that
crosses its own size faster than tau cannot build its phantom (KMS1's motion screen, running beside this lane);
(ii) a galaxy whose baryons assembled recently (the gas-rich, low stellar surface density HUDs) has not finished
building its phantom, while old settled discs (SPARC) have. One forced tau would then explain G2 and G10c.

Read before writing (numbers known, so NOT blind):
- **KMS1** (`closure_2026_12_09/KMS1_motion_screen_two_dr4_outcomes/`, criteria 28ef0259ae): the relaxation equation
  tau u.dQ + Q = Q_law along the clock, its forced tau list (TH, TC, TL, TD, TK0, TK9), frame FG (galaxies v = 0 for
  their own phantom; the Sun and DR4 pairs at 229.8 km/s), the two DR4 outcome rows (B, N), and its graders. AGE1
  REUSES that equation and KMS1's graders read-only; it does not re-grade KMS1's members. For a tau in both lists G2
  is KMS1's committed grade.
- **RAW10**: raw HUD rows, -0.507 / -0.545 (91 HUDs); DR10 g and r fluxes measured by one chain for 99 HUDs, 36 SPARC
  galaxies and AGC 114905 (`raw10_meas.json`).
- **LAW2**: rule 0 closes every static action variable; stellar surface density at fixed baryonic mass separates
  (AUC 0.97) but is stars-only (D2: with gas it fails). LAW2's `build()` gives the measured-radius rows (raw HUDs,
  FRIDA 9, AGC 114905, SPARC R5 153) used here unchanged.
- **HISTKEY** (DeepSeek wave 4): no history proxy on its register has both samples on one axis except 2M++
  environment (AUC 0.677, ceiling 0.048 dex); it needed AUC >= ~0.83 for 0.5 dex. **What differs here:** (a) a
  same-band colour axis exists on disk for both samples (RAW10's DR10 chain: 36 SPARC + 99 HUDs + AGC 114905), which
  HISTKEY did not have; (b) the key here is not a static logistic key fitted to the residual but a forced dynamical
  response with no free threshold; (c) Sigma_star at fixed M_b is used as an assembly proxy, read as history, which
  HISTKEY did not test. What is NOT different: the samples and the W2 / W3-type collateral on SPARC.
- **SRF2 / VFR1 audit**: the faithful PD1 G10a grade (175 SPARC, per-galaxy Upsilon refit, captured phantom per
  point) and SRF2's G10b proxy (QX11 t + PD1 tilt shift; committed t +0.170 / +0.090; line |t| <= 0.15).
- **Gate values on record**: G10c target median Delta >= -0.10; form B G10a PASSES (PD1 rms 0.05627 / 0.05583);
  G10b canonical FAILS (t +0.170), alt PASSES (+0.090).

## 1. The dynamical equation (frozen)

KMS1's equation in the galaxy's own standing clock (FG, v = 0 for its own phantom), so u.d = d/dt:

    tau dQ/dt + Q = Q_law[rho_b(t)],   Q(t) = integral_{-inf}^{t} Q_law(t') e^{-(t - t')/tau} dt' / tau.

Q_law is the law's phantom of the TOTAL baryon distribution (gas + stars: the carrier sees both). The built fraction
f = Q / Q_law(now) multiplies the phantom at the measured radius: g_pred = g_N (1 + f (nu - 1)). The residual becomes

    Delta' = Delta + log10( nu / (1 + f (nu - 1)) )    (f <= 1, so Delta' >= Delta).

Assembly histories (frozen; t_a = the galaxy's assembly time, x = t_a / tau):
- **step** (all of Q_law switched on t_a ago): f = 1 - e^{-x};
- **ramp** (Q_law grew linearly over the last t_a): f = 1 - (1 - e^{-x}) / x;
- **bath** (steady exponential baryon growth with e-folding time t_g, deep regime Q_law ~ M_b^(1/2)): f = 1 / (1 + tau / (2 t_g)).

The term is dissipative (KMS1 section 1): G0a NOT GRADED, health as KMS1's G8 (H3: the free charge mode decays as
e^{-t/tau}); re-stated, not re-derived.

## 2. Forced tau alphabet (frozen; 10 ids; no fitted value)

| id | tau | per body? | note |
|---|---|---|---|
| TH | 1 / H0 = c / (5.79 a0) | no | KMS1 |
| TC | c / a0 | no | KMS1 |
| TA | a0 / (c H0^2) = TH / 5.79 | no | the a0 / (c H0) combination times 1/H0 (new) |
| TG | 1 / sqrt(G rho_crit) = sqrt(8 pi / 3) / H0 | no | new |
| TD | (G M_b / a0^3)^(1/4) | yes | KMS1; MOND dynamical time at r_M |
| TO | 2 pi TD | yes | orbital time at the MOND radius (new) |
| TL | r_M / c | yes | KMS1 |
| TK0 | R / c_K, c_K = 0.834 / 0.895 km/s | yes (R = measured radius) | KMS1; INHERITS fitted L* (counted "inherited") |
| TK9 | R / c_K, c_K = 4.9e-5 / 5.3e-5 km/s | yes | KMS1; P9 |
| T0 | tau -> 0 | - | control K0 only, not a member |

H0 per footing from a0 = c H0 / 5.79. M_b = the galaxy's baryonic mass; R = the row's measured radius.

## 3. Assembly-time proxies and maps (frozen; like for like)

Every proxy is built the SAME way for HUDs, FRIDA, AGC 114905 and SPARC from files on disk:
- **fs** = M_star / M_b (stellar build fraction; LAW2 rows' Ms, Mgas);
- **ss** = Sigma_star / Sigma_ridge(M_b), Sigma_star = M_star / (2 pi r_h^2), ridge = OLS of log Sigma_star on
  log M_b over SPARC's rows (fitted on SPARC only, frozen by that rule); for the 175-galaxy G10a grade, SPARC's
  Reff and 0.5 L36 as in SRF2's `feats_of`;
- **gr** = DR10 g - r, dereddened (RAW10's fluxes and E(B-V); coefficients 3.214 / 2.165 as RAW10), for rows with
  `img.ok` only (HUDs, 36 SPARC, AGC 114905; FRIDA has none);
- **sSFR**: absent on disk (HISTKEY's inventory); re-checked by a file search for an SFR column, reported.

t_max = the footing's cosmic age, t_U = (2 / (3 H0 sqrt(OL))) asinh(sqrt(OL / Om)), Om = 0.315 (typed), OL = 1 - Om.

| map | t_a (or t_g) | shapes | reading |
|---|---|---|---|
| M1 | t_U * min(1, fs / median_SPARC(fs)) | step, ramp | stars = assembled (stars-only; EP-violating if read as a state key) |
| M2a / M2b / M2c | t_U * min(1, (ss / median_SPARC(ss))^p), p = 0.5 / 1 / 2 | step, ramp | LAW2's separator read as history |
| M3 | t_a = 10^(log10(0.3 Gyr) + (gr - 0.0) * (log10(10/0.3) / 0.6)), capped at t_U | step, ramp | colour -> luminosity-weighted age: g-r 0.0 -> 0.3 Gyr, 0.6 -> 10 Gyr, log-linear (TYPED FROM MEMORY, labelled) |
| M4 | t_g = t_U * M_b / M_star (bathtub: accretion ~ SFR, sSFR ~ 1 / t_U) | bath | the physical baryonic-growth reading |

Brackets (information, not members): t_max x 0.75; M3's endpoints x 0.5 and x 2.

Members graded per footing: (M1, M2a, M2b, M2c) x 2 shapes x 9 taus + M4 x 9 taus = 81. M3 (18) has no colour for
FRIDA or 139 of SPARC's 175: graded on the G10c raw-HUD and AGC 114905 rows and on the 36 colour SPARC galaxies'
shift only; it can MOVE but cannot CLOSE (G10a not gradable): printed as such.

## 4. Pre-checks (frozen; computed first, printed, they decide nothing alone)

- **P1** within the raw HUDs: Spearman rho of Delta with fs, ss, gr at fixed M_b (partial on log M_b), with p.
- **P2** requirement inversion: per galaxy f_req = (10^Delta nu - 1) / (nu - 1) (clipped to [0, 1]); the needed
  x_req = -ln(1 - f_req) (step). Median x_req for HUDs and the 5th-percentile x for SPARC at which the SPARC R5 median
  shifts by <= 0.02 dex. The needed contrast in log t_a between the two samples, against each proxy's contrast.
- **P3** cosmic-age bound: for each global tau, max SPARC x = t_U / tau and the resulting minimum SPARC shift.
- **P4** AUC (HUDs vs SPARC R5, and vs SPARC's 36 colour rows for gr) for each proxy; HISTKEY's 0.83 printed beside.
- **P5** physical consistency: the M2 / M1 implied t_a of the HUDs against their own gr-implied ages (M3), median
  ratio printed.

## 5. Grades (per member, per footing)

- **G10c** (raw rows): REACHES iff median Delta' over RAW10's 91 HUDs >= -0.10. **Hold-out, frozen in advance:**
  FRIDA (9, median Delta') and AGC 114905 (LAW2's row: RAW_CUBE C+D central kinematics, Leisman-recipe baryons;
  RAW_CUBE's own-baryon reading beside). No member choice is made on them. G10c CLOSES iff the HUD row, FRIDA and
  AGC 114905 all reach -0.10.
- **G10a**: the faithful PD1 grade with each SPARC galaxy's phantom times its f (per-galaxy Upsilon refit, SRF2's
  `Data.P` capture, unchanged arithmetic): PASSES iff rms <= 0.066 and median Upsilon in [0.5, 0.8]. **A6 fixed:** a
  member whose f changes from 0.1 to 0.9 over less than 0.20 dex of its proxy fails A6 (computed from the map).
- **G10b**: SRF2's proxy t = QX11 t + (PD1 tilt with f - PD1 tilt without); |t| <= 0.15; graded relative to form B:
  a member FAILS G10b if its word is worse than form B's on that footing.
- **G2, G1, G3, G6, G9 (alpha1, alpha2)**: KMS1's motion screen with the same tau (frame FG), via KMS1's code
  executed read-only with the new ids TA, TG, TO added to its `tau_of`; for TH, TC, TL, TD KMS1's committed card is
  cited when it exists, else computed here the same way. G2 per outcome (B, N), never pooled. Graded only for taus
  whose member CLOSES or MOVES G10c (otherwise not needed for the word; printed "not run").
  The time screen on the pairs and the Sun (their ages 1-10 Gyr and 4.57 Gyr, typed) is printed beside: it can only
  lower their phantom further.
- **G11 / G13 / G14** (statements with numbers, no new word): f for a typical KiDS lens (M_star 10^10.8, f_gas 0.1,
  t_a = t_U) and for a cluster outskirt shell with assembly time 2-5 Gyr (infall, typed); G14: the phantom-sourced
  part of linear growth reduced by about 1 / (1 + tau H0) at z = 0 (bound; CJ1's CMB pass carried by the share).

## 6. Words (frozen; per footing)

- **ONE TAU CLOSES G10c AND KEEPS G2:** some member CLOSES G10c, passes G10a (faithful, A6 fixed) and G10b relative to
  form B, and with the same tau KMS1's machinery gives G2 PASSES under outcome B or N (which one printed) with G1, G3
  and G6 passing.
- **CLOSES G10c ONLY:** some member CLOSES with G10a / G10b held, but no such member keeps G2 under either outcome
  (or G1 / G3 / G6 break).
- **MOVES:** no member closes; some G10a-passing member lifts the raw HUD median by >= 0.10 dex over form B.
- **NO:** otherwise.
A word stands only if it survives the look-elsewhere null, red team and controls (section 7); else it drops one step
(CLOSES -> MOVES -> NO) and the reason is printed.

## 7. Null, red team, controls (frozen; a failed control makes every word NOT EVALUABLE)

- **Look-elsewhere (tau):** per map / shape, the tau window (log grid 1e5-1e13 yr, 0.02 dex) in which the member
  would CLOSE (or MOVE); the chance a log-uniform tau over 1e5-1e13 yr lands in it, and the chance at least one of
  the 9 forced ids does (1 - (1 - w)^9). A pass whose chance >= 0.05 is labelled "look-elsewhere-level".
- **Look-elsewhere (proxy):** 200 permutations of each proxy across HUD + SPARC rows (seed 20261209); the fraction in
  which any member reaches the same word; a real word with permutation rate >= 0.05 drops one step.
- **Red team (frozen in advance):** (r1) 0.05 dex Gaussian jitter on M_star, M_gas, r_h, 20 draws (seed 20261209): a
  CLOSES / MOVES member must hold in >= 16 of 20; (r2) unit shifts: masses in kg vs Msun, lengths in m vs kpc, times in
  s vs yr: every f identical to 1e-9 relative.
- **K0:** tau -> 0 (f = 1 everywhere) reproduces form B: HUD -0.507 / -0.545, PD1 rms 0.05627 / 0.05583 (to 3e-5),
  G10b dt = 0 exactly.
- **K1:** planted delayed-phantom mock: HUD and SPARC Delta replaced by the prediction of member (TA, M2b, step) plus
  0.05 dex noise (seed 20261209) relative to Newton+full law; the pipeline must find that member among those that
  bring the planted HUD median back within 0.05 of form B's planted zero, and recover the planted tau id as best.
- **MUTATE (must bite):** (m1) a0 x 10 in the law and in every tau: at least one HUD median Delta' must move by >= 0.01;
  (m2) f forced to 1 at every SPARC row and 0 at every HUD: the G10c HUD median must reach (shows the grader sees a lift).
- **Lean:** member rows -> words certified (`AGE1.lean`, exit 0) and a false twin (`AGE1_MUTATE.lean`) that must fail.

## 8. Compute and housekeeping

Light compute (one process, nice 15, OMP 1). Preemptible: SIGTERM writes a checkpoint json and exits; a disk watchdog
(`watch_disk.sh`) SIGSTOPs the run below 5 GB free and SIGCONTs it above 8 GB. No network. No home paths, usernames or
emails in committed files. Explicit-path commits; never rewrite history; replay push onto origin/main.

## 9. By-hand guess (written before any code)

- **MOVES / MOVES.** The global taus fail SPARC by the cosmic-age bound (TH, TC, TG: x = t_U / tau < 1, so SPARC keeps
  at most ~60 % of its phantom) or, for TA (~3.0 / 2.5 Gyr), only the stars-only map M2c can make HUDs look young
  enough (t_a ~ 0.1-0.3 Gyr) and it drags SPARC's low-Sigma_star galaxies with it, so G10a or FRIDA blocks a CLOSE.
  The per-body taus (TD ~ 20-60 Myr, TO ~ 0.1-0.4 Gyr, TL ~ days-years) are far shorter than any HUD assembly time
  under any map: f = 1, no effect. TK0 (R / 0.83 km/s ~ 10-40 Gyr) breaks SPARC like TH.
- **M4 (the physical baryonic reading) has the WRONG SIGN:** gas-rich HUDs grow their baryons more slowly relative to
  their mass (t_g = t_U M_b / M_star larger), so their phantom is MORE complete than SPARC's.
- **P1:** weak (|rho| < 0.2) within HUDs for every proxy (Carl's session found g-r rho +0.11).
- **P5:** the HUDs' colour ages (g-r ~0.3 -> ~2 Gyr) are an order of magnitude older than the t_a any closing member
  needs, so even a MOVES is physically inconsistent with the same galaxies' stellar populations.
- **G2:** for every tau that matters (TA, TH), KMS1's motion screen screens every DR4 pair (L_v of order Mpc): G2 (N)
  PASSES, G2 (B) FAILS, as KMS1 guessed.
- **Disclosed:** H0 per footing (55.8 / 67.4 km/s/Mpc), TD(1e9 Msun) ~ 20 Myr and the cosmic ages were computed by hand
  before this file. No grader, harness or proxy table was run.
