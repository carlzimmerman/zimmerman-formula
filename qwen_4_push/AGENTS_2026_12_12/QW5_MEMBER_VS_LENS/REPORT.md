# QW5_MEMBER_VS_LENS · REPORT

Lane `qwen_4_push/AGENTS_2026_12_12/QW5_MEMBER_VS_LENS/`. Frozen criteria: `FROZEN_CRITERIA.md`, commit
`19349cbf6b`, committed alone before any script, number or `.out` existed in the folder. Runs of record:
`scripts/qw5mvl_member.py` → `QW5MVL_MEMBER.out`; `scripts/qw5mvl_slacs.py` → `QW5MVL_SLACS.out`;
`scripts/qw5mvl_xcop.py` → `QW5MVL_XCOP.out`; `scripts/qw5mvl_twins.py` → `QW5MVL_TWINS.out`;
`scripts/qw5mvl_merge.py` → `QW5MVL_MERGE.out` and `QW5_MEMBER_VS_LENS_results.json`. Record inputs pinned in
`SOURCES.md`; departures D1-D7 in `DEPARTURES.md`. Branch main; pathspec commits only.

Information only: this lane adopts nothing, changes no gate word, edits no record file. kappa = 1/2, the share
5.41 and L* stay FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2, every
table per footing. No network; no fabricated number; every value below is printed by the committed scripts.

## 1 · The word

**PREDICTION COMPUTED + COMPARISON.** The member's own lensing prediction is computed from the committed
profile of `QW5_INNER_MATCH` (`0ee9ada7cc`) with no fitted parameter, on the record's estimator, with the
same-Lambda background: `DeltaSigma(R)`, `kappa(R)`, `f_DM(<R)` per footing and per cell, A0b/A1/A2/A3 and
P3/P4 PASS, 5/5 twins caught, 4/4 controls pass. The comparisons, stated as frozen:

- **SLACS: FAIL in all four cells** (2 footings x 2 IMFs). The member's `f_DM(<R_E)` = **1.10%** canonical /
  **1.14%** alt with Chabrier stellar masses (16-84: 0.72-1.69% / 0.75-1.76%) against the frozen data's
  **60.5%** (50.0-67.0); **0.62%** / **0.65%** with Salpeter against **31.0%** (10.0-41.0). `f/obs` = 0.018-0.021;
  the frozen rule (FAIL iff `f_pred < f_obs/10`) fires by a factor 4.8-5.5 below its own threshold.
- **X-COP R500: GAP on both footings.** The frozen rule (absolute-u port) gives `R_member` = **3.8276**
  (canonical) / **3.7502** (alt) against the record's frozen `R` = 1.6448 / 1.5153 (rel 1.327 / 1.475); the
  member is short of the data by 2.33x / 2.47x `M_obs`. Even the most favourable member this construction
  admits gives `R_member >= 1.48` (canonical) / `1.36` (alt) — it cannot close the record's 64%/52% shortfall.
- **PROVED (scope): what the member does NOT change.** Above `u_m = 0.20 x_ta` the member's charge IS the
  record's charge and every derived observable agrees to `|DeltaSigma_member/DeltaSigma_record - 1| <= 5.7e-10`,
  `|kappa ratio - 1| = 0.0e+00`, `|f_DM,member - f_DM,record| <= 6.6e-12` (six cells). The member is not a new
  lensing prediction there: it is the record's.
- **What it DOES change:** below `u_m` the central charge is a hole (`q2 = 0` exactly). At the SLACS Einstein
  radius the member's dark mass is **9.4-11.9x** below the record's own law-halo value in the same estimator
  (f_DM 0.62-1.14% vs 6.7-11.8%), and the `[0.12, 0.20] x_ta` band where the inner polynomial bridges the two
  record values bulges 5.7-6.7% above the record's charge (D7).
- **OPEN (steps):** the cluster-mass member (the record's machinery has no cell above `log10 M_b = 13.0`;
  the 12.9 attempt misses the frozen solver gate), the `q2 < 0` central families outside the frozen
  degree-7 construction, and the central charge profile below `0.12 x_ta` as a *record input* — the record
  supplies none.

The one-line reading: **the first full carrier member, taken to the real lensing data, predicts essentially no
dark mass inside the SLACS Einstein radius — f_DM(<R_E) = 0.62-1.14%, a factor 49-55 below the data and 9-12
below the record's own law in the same estimator — because the only central charge profile that admits a
positive carrier is a `q2 = 0` hole, and the Einstein radius sits 35-164x inside `0.12 x_ta`, deep in that hole.
Above `u_m = 0.20 x_ta` the member changes nothing because it IS the record's charge. So the SLACS central mass
is a dilemma, not a fit: keep the record's `q2 = 1` cusp (no `C^2` carrier exists at any eta) or take the
carrier member (essentially no central dark mass).**

## 2 · The frozen question and what was computed

`WAVE5_STATUS.md` leaves the carrier question at "a complete candidate member" and `QW5_INNER_MATCH` prints the
member but touches no lens, no surface density and no dark fraction. The lane's question: take that member —
the first full carrier member of the programme, one member `0 -> 3.5 x_ta` per cell, fully determined by the
frozen matching construction — to the record's own lensing estimator and to the frozen SLACS/X-COP facts, with
no fitted parameter, and state the member's own `DeltaSigma(R)`, `kappa(R)`, `f_DM(<R_E)`, the data, and the
honest gap.

The member's gravitating density is fixed by `THEORY.md` (`fbb4b0d5be`): `T = 1 + Q` is the enclosed mass in
units of the point baryon `M_b` and `g = G M T/r^2`, so

    rho_member(r) = M_b Q_u(u) / (4 pi u^2 r_M^3),      u = r/r_M,  r_M = sqrt(G M_b/a0),

and the lensing mass is `T = 1 + Q` — never `1 + C` (T5). The record's estimator is SRH1R's exact projection
and ESD (`d74922437a`), verified against the record's own module in A3:

    Sigma_dark(R) = 2 Int_R^inf rho r dr/sqrt(r^2-R^2);   Sigma_bar = [M_b + M_2D,dark]/(pi R^2)
    DeltaSigma = Sigma_bar - Sigma_dark ;   kappa = 4 pi G D_eff Sigma_dark/c^2 ;   f_DM = 1 - 1/B.

Geometry and constants are the record's (z_l = 0.3, z_s = 1.0, `D_eff = 0.787842 Gpc`, `L = 3.405702 Gpc`,
G = 6.674e-11, c = 299792458, MSUN = 1.989e30). The profile used is the committed member's own stored
coefficients (A0b reproduces the stored `Q_profile` to 4.1e-14), not a re-solve; the re-solve is the A0a control.

## 3 · The member's lensing prediction (P2, the numbers)

Per cell and footing the full table (20 radii) is in `QW5MVL_MEMBER.out` and in `QW5_MEMBER_VS_LENS_results.json`
(`P2`). The canonical `c` cell, whose `r_M = 9.1519 kpc` and `x_ta = 112.12` (= 1.0262 Mpc), reads:

| R [kpc] | u = R/r_M | Sigma_dark [Msun/kpc^2] | Sigma_bar | DeltaSigma | 4G DeltaSigma [m/s^2] | kappa_member | f_DM |
|---|---|---|---|---|---|---|---|
| 1.03 | 0.112 | 5.6751e+07 | 1.7056e+10 | 1.6999e+10 | 9.4798e-09 | +2.6893e-02 | 0.00333 |
| 5.00 | 0.546 | 5.6567e+07 | 7.7266e+08 | 7.1609e+08 | 3.9934e-10 | +2.6806e-02 | 0.07333 |
| 20.52 | 2.242 | 5.3790e+07 | 9.7737e+07 | 4.3947e+07 | 2.4508e-11 | +2.5491e-02 | 0.56519 |
| 30.00 | 3.278 | 5.0789e+07 | 7.3545e+07 | 2.2755e+07 | 1.2690e-11 | +2.4068e-02 | 0.72957 |
| 100.00 | 10.93 | 2.3480e+07 | 3.7391e+07 | 1.3911e+07 | 7.7578e-12 | +1.1127e-02 | 0.95213 |
| 205.23 | 22.42 | 9.0775e+06 | 2.1234e+07 | 1.2157e+07 | 6.7793e-12 | +4.3017e-03 | 0.97999 |
| 1026.16 | 112.12 | -1.2149e+05 | 1.9394e+06 | 2.0609e+06 | 1.1493e-12 | -5.7574e-05 | 0.99123 |
| 3591.55 | 392.44 | 0.0000e+00 | 8.3935e+04 | 8.3935e+04 | 4.6808e-14 | +0.0000e+00 | 0.98347 |

At 1 kpc the ESD is baryon-dominated (`M_b/(pi R^2)` = 1.99e+07 of `Sigma_bar`'s 7.35e+07 at 30 kpc, where the
projected dark mass contributes 5.37e+07),
and the convergence crosses zero at `x_ta` (the compensated shells make `Sigma` negative there). The other five
cells differ in the second-third digit (`Sigma_dark(30 kpc)` = 4.94-5.38e+07 over the six cells, `f_DM(30 kpc)` =
0.7241-0.7410); both footings are printed separately everywhere. The member's total dark mass is the record's capped halo,
`Q(3.5 x_ta) = 59.486 M_b` (`f_DM(3.5 x_ta) = 0.98347`), so the profile is a genuine 60-`M_b` halo — the hole is
a central deficit inside a halo, not a small halo.

## 4 · The same-Lambda background (A2) and what the estimator's kappa is

The Λ-only background of the SRA1/TPS1 chart (`QW4_LENSING_HALF`, `8868a98052`) is a solution with
`Phi_bg = -Lambda r^2/6`, `Psi_bg = +Lambda r^2/12`. Its convergence, on the potential route
(`lap_perp` of `psi_bg = -Lambda r^2/24`), is

    kappa_bg = -Lambda_nd D_eff L/6 = -2.321500073385e-02 canonical  (frozen -2.321500073400e-02, rel 6.67e-12)
                                     = -3.390532863393e-02 alt        (frozen -3.390532863400e-02, rel 2.21e-12)

and the mass route `4 pi G D_eff rho_Lambda L/c^2` = +1.392900044031e-01 / +2.034319718036e-01, exactly
`-6.000000000` times the potential route — the diagnostic that fixes which route a kappa uses (the mass route is
invalid for a non-localized source; A2's third leg). The uniform column is `rho_Lambda L = 0.6140056 kg/m^2`
(alt 0.8967504), and adding it to `Sigma` and `Sigma_bar` leaves `DeltaSigma` unchanged to 2.7e-16 relative
(C3). So, as in QW4, the ESD is protected by construction and the absolute kappa is not a lens quantity.

The member's own column is the excess column (the scalar's stress-energy; the Λ background is the separate
same-Λ solution), so `kappa_member` already IS the contrast:
`kappa_exc = kappa_lens,tot - kappa_bg = kappa_member`, with `kappa_lens,tot = kappa_member + kappa_bg` printed
per cell (D1). The size of what is removed is worth stating against the member: at 100 kpc the member's own
`kappa` is 1.11e-02, at 1 Mpc it is -5.76e-05, while `|kappa_bg|` = 2.32e-02 — beyond ~100 kpc the Λ-only offset
exceeds the member's own convergence, and a kappa-based reading that did not remove it would report the
background as the lens (the twin T1 shifts kappa by 2.3215e-02, 5.40x the member's own value at 205 kpc).

## 5 · SLACS (A4, A5, P1): the member's f_DM(<R_E), the data, the words

A4 (control, PASS): the committed table `real_research/data/slacs_auger2009_lenses.tsv` has the frozen sha256,
70 lenses, `M_E` geometry median +0.0007 dex / scatter 0.0032 dex against the table's Mass column, and the
frozen data medians `f_DM,obs` = 0.6050 Chabrier / 0.3100 Salpeter. Per lens the member is evaluated at its own
`u_E = R_E/r_M(M_b, IMF)` (u_E range 0.082-0.383) with that lens's own stellar mass, the same IMF on both sides
(T3).

A5 (port, PASS for the 11.3 leg): the construction re-runs cleanly at `log10 M_b = 11.3`, z = 0.3 (solver residual
1.0e-10, `Q(u_m) = Q_rec(u_m)`, `max|p| = 7.9e-4` / 6.5e-4), with `q3 = 0.039233` canonical (the 10.75 cell's
0.018604) and `0.030723` alt (0.014784) — the hole is ~2.1x shallower in `q3` at the SLACS median mass. The
11.3 leg of A5 is the port correction quoted below. The 13.9 leg is NOT EVALUABLE: the committed RGK1 node grid
ends at `LMG = 13.0` and the compensated table at 11.3, so the record supplies no cluster charge; the nearest
in-grid node (12.9, z = 0.1) misses the frozen solver gate (3.01e-06 / 5.49e-06 against 1e-6) and is reported,
not used (D3).

P1, the comparison. The member's `f_DM(<R_E)` is the median over the 70 lenses; "record (same est.)" is the same
estimator applied to the record's own inner charge `Mph` (point baryon); "SLX1" is the record's registered
de Vaucouleurs prediction (`5ae71b2c0d`); the data are the frozen medians:

| cell | member | 16-84 | record (same est.) | SLX1 | data | gap [pts] | f/obs | word |
|---|---|---|---|---|---|---|---|---|
| canonical, Chabrier | **0.010964** | 0.007243-0.016931 | 0.102733 | 0.2523 | 0.605 | -59.40 | 0.0181 | **FAIL** |
| canonical, Salpeter | **0.006249** | 0.004090-0.009713 | 0.067058 | 0.1773 | 0.310 | -30.38 | 0.0202 | **FAIL** |
| alt, Chabrier | **0.011424** | 0.007548-0.017637 | 0.117700 | 0.2798 | 0.605 | -59.36 | 0.0189 | **FAIL** |
| alt, Salpeter | **0.006512** | 0.004263-0.010121 | 0.077553 | 0.1999 | 0.310 | -30.35 | 0.0210 | **FAIL** |

Port-corrected to `log10 M_b = 11.3` (A5): 0.016946 / 0.017511 Chabrier and 0.009684 / 0.010010 Salpeter — a
factor 1.53-1.55 higher, still FAIL (f/obs 0.028 / 0.032 against the 0.10 threshold). So the port does not
change any word, and the direction is stated: the member's inner hole is shallower at higher mass (`q3` x2.1),
which is generous to the member.

The estimator systematic is real and is printed rather than hidden: the record's own law halo reads 25.2%/28.0%
under SLX1's de Vaucouleurs-star estimator and 10.3%/11.8% under the point-baryon estimator used here for the
member (2.4x; the extended stars lower `g_N` at `R_E` and raise the phantom). The member fails against BOTH
readings: it is 9.4-11.9x below the record's own value in the same estimator, and 23-31x below the record's
registered de Vaucouleurs value (D4).

The number the task asks for, in one line: **the member's `f_DM(<R_E)` = 1.10% canonical / 1.14% alt with
Chabrier stellar masses (0.62% / 0.65% Salpeter), against the field's 60.5% / 31.0% — a gap of 59.4 / 30.4
points, a FAIL by the frozen rule, and 2-3 orders of magnitude in the underlying dark mass.**

## 6 · X-COP R500 (P5): the numbers, the port, the bound

Per cluster and per cell the member's total mass inside `R500` is `M_member = M_b (1 + Q_member(u_500))` with
`u_500 = R500/r_M(M_b)`, and the data's mass is `M_obs = R_obs M_b (1 + Mph(u_500))` (MMR1's `R = M_obs/M_B`,
`M_B` the law's mass, `ee2666f778`). The 12 clusters have `u_500` = 2.876-4.435 and `M_b` = 4.58e13-1.47e14
(alt 3.16-4.44). The frozen rule's result:

| footing | median R_member | frozen R | rel | R_member/R_data | word |
|---|---|---|---|---|---|
| canonical | **3.8276** | 1.6448 | 1.3271 | 2.3271 | **GAP** |
| alt | **3.7502** | 1.5153 | 1.4749 | 2.4749 | **GAP** |

So the member is short of the observed mass by 2.33x / 2.47x at R500, i.e. it widens the record's own 64%/52%
shortfall rather than closing it. A1's convention `M_req = (R-1) M_b` gives a median 5.35e13 Msun canonical /
4.27e13 alt for these clusters (the A1 printed line is 5.07e13).

This is a PORT and is labelled as one: the member is solved at `log10 M_b = 10.75`, and no cluster-mass member
exists in the record's committed machinery (D3). Two facts make the GAP port-independent:

1. `u_500` lies inside the record's law branch (`xset` = 8.33 at 10.75, 6.75 at 11.3; `u_500/xset` = 0.35-0.49),
   where the record's charge the member must match is `Mph`; the member's inner polynomial exceeds `Mph` by at
   most **1.1435x** anywhere on `(0, 0.12 x_ta]` in the six cells, so `M_member <= (1 + 1.1435 Mph) M_b`, and
   `R_member >= R_obs (1+Mph)/(1+1.1435 Mph)` = **1.4845** canonical / **1.3641** alt. Even the most favourable
   member this construction admits is 36-48% short of the data.
2. `u_500/u_h` = 0.793-0.965, i.e. the X-COP radius sits at 79-97% of the member's hole radius
   (`u_h = 0.12 x_ta(M)`, with the record's exact `M_b^(-1/6)` turnaround scaling): the clusters are inside the
   hole too. The member's `Q` at `u_500` is 0.408-1.112 against `Mph` = 2.42-3.97.

## 7 · What the member does NOT change (P3) and what it does (P4)

P3 (PASS 6/6). Above `u_m = 0.20 x_ta` the member's charge is the record's charge by construction (A1: worst
`|Q_member - Q_rec| = 1.24e-13` at the 12 shell edges and `u_m`), so every derived observable agrees:
`|DeltaSigma_member/DeltaSigma_record - 1| <= 5.7e-10`, `|kappa ratio - 1| = 0.0e+00`, `|f_DM difference| <=
6.6e-12`, worst at `u_m = 0.20 x_ta`. The member is therefore NOT a new lensing prediction above `0.20 x_ta` —
the carrier split it solves does not enter the lensing mass (T5: using `C` instead of `Q` shifts `T` by up to
1.13e-01). The word for this half is **PROVED (scope)**.

P4 (PASS 6/6, the ratios all < 1). Below `u_m` the member's central charge is a hole: exact `c2 = c4 = 0`
(`q2 = 0`), `q3 = 0.014442-0.019245`, and `Q_member/Mph` at `0.001 / 0.02 / 0.05 / 0.08 / 0.10 / 0.12 x_ta` =
2.11e-03 / 1.11e-01 / 4.90e-01 / 8.43e-01 / 9.41e-01 / 1.000 (canonical c). The projected dark fraction ratio
`f_member/f_record` at the same radii = 8.13e-02 / 7.42e-01 / 9.73e-01 / 9.97e-01 / 9.99e-01 / 9.99e-01: the
column integral dilutes a central hole (at 0.001 `x_ta` the member's dark mass is 12x smaller, not 474x, once
projected), but at the SLACS radius the deficit is still an order of magnitude.

The band `[0.12, 0.20] x_ta` is the one exception and is printed as such (D7): the inner polynomial bridges
`Q_rec(0.12 x_ta)` to `Q_rec(0.20 x_ta)` and bulges up to **5.7-6.7%** above the record's charge at
0.153-0.154 `x_ta` (u = 17.1-19.0, R = 156-158 kpc for the two footings). The frozen P3 radius range `R >= 0.12 x_ta` therefore holds exactly above
`u_m` and at the single edge `0.12 x_ta`, not across the band; the band carries no lensing radius this lane uses.

## 8 · Controls and twins

| control | measured | threshold | verdict |
|---|---|---|---|
| A0a re-solve reproducibility | C anchors 6.8e-08 / 2.0e-09 ; Q_profile 2.9e-06-3.3e-06 | 1e-6 | anchors PASS ; Q_profile **FAIL** (D2) |
| A0b profile used = committed member | Q_profile 1.2e-14-4.1e-14 ; Q(u_m) = Q_rec(u_m) 0.0-1.2e-13 | 1e-12 / 1e-9 | PASS 6/6 |
| A1 charge identity | worst 1.24e-13 ; q2 = c2 = 0 ; c4 = 0 | 1e-9 | PASS 6/6 |
| A2 same-Lambda background | kappa_bg rel 6.67e-12 / 2.21e-12 ; mass/potential -6.000000000 ; uniform column 2.7e-16 | 1e-9 / 1e-12 | PASS |
| A3 projection vs SRH1R | rel -1.88e-10 .. -2.40e-10 at 30/100/300 kpc, both footings | 1e-9 | PASS 2/2 |
| A4 data read | sha256 MATCH ; N = 70 ; +0.0007 dex / 0.0032 dex ; f_obs 0.6050 / 0.3100 | as frozen | PASS |
| A5 port | 11.3 leg residual 1.0e-10 both footings | 1e-6 | PASS 2/2 ; 13.9 leg NOT EVALUABLE (D3) |
| P3 / P4 | see section 7 | 1e-9 / ratio < 1 | PASS 6/6 / 6/6 |
| twins | 5/5 caught (T1 drop-Lambda 2.3215e-02 shift ; T2 flip 2x ; T3 mixed IMF 0.47 f_DM points ; T4 local-3D factor 64.74 ; T5 carrier 1.13e-01) | each must fail | **5/5 FAILED AS REQUIRED** |
| controls (standalone) | C1 construction 6/6 ; C2 projection 2/2 ; C3 Lambda 3/3 ; C4 data 1/1 | each must pass | **4/4 PASS** |

Every twin attacks a frozen gate and the gate fires on content: the Lambda-subtraction twins by 2.3e-2 in kappa,
the IMF twin by 0.47 f_DM points, the projection twin by a factor 64.74 in f_DM, the carrier twin by 0.113 in
the lensing mass. The two `DeltaSigma` routes agree with the record's own SRH1R implementation to 2.4e-10, so the
projection is not the lane's own invention.

## 9 · Hypotheses, limits, what is not claimed

Hypotheses actually used: the committed member's own coefficients (`QW5_INNER_MATCH_results.json`,
`0ee9ada7cc`); `T = 1 + Q` and the point-baryon split (`THEORY.md`, `fbb4b0d5be`); the record's charge
`Q_rec = M3 + compensated shells - matched debit` from the committed RGK1 node parameters (`2b49fa87e9`),
`compensated.json` and `compensated_results.json` (`74fbabafbb`); MKV1's `mu = 198/Mpc` benchmark; SRH1R's
estimator and constants (`d74922437a`); the SLACS Auger+2009 table and Auger's cosmology; MMR1's 12 X-COP
points (`ee2666f778`); SLX1's frozen data medians and registered predictions (`5ae71b2c0d`); QW4_LENSING_HALF's
same-Lambda background and geometry (`8868a98052`). Both footings reported separately everywhere; nothing pooled.

Not claimed: any formation history or time evolution (the member is a fixed-time snapshot); any statement about
the global minimisation of `F[C,Q]` on the full interval; any cluster-mass member (D3); any `q2 < 0` central
family beyond the frozen degree-7 construction; any finite-aperture, ellipticity or non-spherical correction;
any statement below the MKV1 benchmark stiffness; any change to the record's gate words. Nothing here is
adopted.

## 10 · Open steps, named for the next wave

1. **A record-supplied central charge profile.** The whole SLACS failure is decided below `0.12 x_ta`, where the
   record supplies no charge: the `q2 = 0` hole is a construction choice. A central profile with an independent
   `Q_in` (or the `q2 < 0` family of `QW5_INNER_MATCH` §10, which `q2 = -1e-3` nearly admits) would move
   `f_DM(<R_E)` by the factor the hole sets — this is the single number that decides whether any carrier member
   can meet SLACS.
2. **The cluster-mass member.** The record's machinery has no cell above `log10 M_b = 13.0`; the X-COP
   comparison is a port. A cluster-mass construction (with its own `xset`, `Cin` and `x_ta`) is needed before
   the X-COP number is a member number rather than a bound.
3. **The `[0.12, 0.20] x_ta` band.** The inner polynomial bulges 5.7-6.7% above the record's charge there; if a
   future member is required to reproduce `Q_rec` on the whole band (not only at its edges), the central family
   changes.
4. **The estimator systematic (point baryon vs de Vaucouleurs).** The member and the record were compared here
   in ONE estimator; SLX1's registered numbers use another. A member-side de Vaucouleurs reading would raise the
   member's `f_DM` by the same ~2.4x and still leave the FAIL.
5. **The moving solution and the formation history.** `a_c != 0` at one instant; velocity, stress, charge
   current and the boundary conditions are `CLOSURE.md` step 2 and remain open.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
