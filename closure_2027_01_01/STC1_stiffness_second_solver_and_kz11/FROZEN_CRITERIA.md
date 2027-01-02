# STC1 frozen criteria: a second, independent program for STF1B's stiffness length, and the vertical pull at 1.1 kpc

2027-01-02. Committed alone, before any program of this lane is written and before any number of it is computed.
Folder: closure_2027_01_01/ (the date folder of the candidate, STF1B). Lane id STC1 checked free (`ls`, `git log`).
**INFORMATION ONLY:** every measurement used is public and was seen by the project (MPD4, NPL1). STF1B's RESULT, frozen
page, addenda A1 to A3, departures and outputs were read before this page (their numbers below are quoted from
`stf1b_a3_{canonical,alt}.out`). Not blind. This lane adopts nothing and moves no gate word. kappa = 1/2, cold share 5.41
and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) and alt (a0 = 1.1312e-10 m/s^2), every number printed on
each, never pooled. Cold dark energy, never a particle.

## 0. What is checked

STF1B's candidate M (POSTULATED term, FITTED length): at rest

    lap Phi = 4 pi G (rho_b + rho_c),   rho_c - div(l^2 grad rho_c) = rho_ph[Phi] = div[(1 - mu(|grad Phi|/a0)) grad Phi]/(4 pi G),
    mu(x) = x/(1 + x) - 0.003 min(1, (x/0.08)^2),   l = 1.0 kpc x sqrt(M_b / 6.646e10 Msun)  (constant in space for a body).

Its addendum A3 found, with STF1B's one program, four of RSV1's 27 star-and-gas layouts per footing inside every window
(v_c(R0) 222 to 240 km/s, Sigma1.1 40.3 to 53.9, Phi400 289.8 to 313.8, KZ0.35 38.4 to 48.8):

| footing | layout (Rd1, disc factor s, bulge factor b) | l (kpc) | AQUAL Phi400 / KZ0.35 / v_c(R0) | STF1B Phi400 / KZ0.35 / v_c(R0, 12, 16) |
|---|---|---|---|---|
| canonical | 2.50, 1.00, 2.0 | 1.065 | 381.9 / 55.4 / 229.8 | 306.8 / 45.2 / 227.2, 216.5, 207.7 |
| canonical | 2.15, 1.15, 1.0 | 1.050 | 369.7 / 53.7 / 230.9 | 298.8 / 44.1 / 228.1, 215.2, 205.6 |
| canonical | 2.15, 1.15, 1.5 | 1.082 | 368.8 / 53.7 / 236.6 | 300.5 / 44.4 / 233.8, 219.7, 209.5 |
| canonical | 2.15, 1.15, 2.0 | 1.112 | 368.3 / 53.7 / 242.1 | 302.4 / 44.7 / 239.3, 224.0, 213.3 |
| alt | 2.50, 1.00, 1.5 | 1.033 | 401.9 / 58.2 / 229.2 | 311.0 / 45.9 / 226.1, 218.0, 210.5 |
| alt | 2.50, 1.00, 2.0 | 1.065 | 399.8 / 58.0 / 235.1 | 312.5 / 46.1 / 232.0, 222.6, 214.5 |
| alt | 2.15, 1.15, 1.0 | 1.050 | 387.0 / 56.2 / 236.2 | 304.5 / 45.0 / 233.0, 221.3, 212.4 |
| alt | 2.15, 1.15, 1.5 | 1.082 | 385.6 / 56.1 / 241.9 | 306.2 / 45.3 / 238.7, 225.8, 216.3 |

(all with RSV1's thick layers B2 and thick-disc scale length Rd2 = 2.0 kpc; R0 = 8.122 kpc.) STF1B's open item: "a second,
independent program for the 2D self-consistent solve" and "K_z at 1.1 kpc". This lane does both.

## 1. The second program (`stc1.py`), written from the equations, not from STF1B's code

- **Grid:** cylindrical (R, z), cell-centred finite volumes, z >= 0 with mirror symmetry (zero flux through the plane),
  geometric stretching in R and z (fine near the plane and near R0, coarse outside), a rectangular box to R_max = z_max =
  400 kpc. (STF1B/ODF1: spherical (ln r, latitude) grid to 4000 kpc.)
- **Outer boundary:** Phi on the box's outer faces set to the spherical rest solution of the layout's total mass under
  the same mu (Dirichlet; the gauge constant is irrelevant); rho_c with zero flux through every boundary (charge kept
  exactly). (STF1B: Phi = 0 and rho_c = 0 on the 4000-kpc sphere.)
- **Solver:** Newton-Krylov on Phi alone: rho_c eliminated by the constant-l Helmholtz solve (sparse LU, factored once
  per l), residual F(Phi) = lap Phi - 4 pi G (rho_b + H_l^-1 rho_ph[Phi]); Jacobian-vector products by finite
  differences, GMRES preconditioned by the LU of div(mu grad .) with mu frozen at the current iterate; start from the
  Newtonian field. (STF1B: damped fixed-point loop from the AQUAL field.) Converged when the Newton step changes Phi by
  less than 1e-9 of its range and Phi400, KZ0.35 and v_c(R0) by less than 1e-6 (relative) between Newton steps.
- **Read-outs, from the potential:** Phi400 = Phi(R0, 0.4) - Phi(R0, 0) (cubic interpolation along z, linear in R
  between cell centres); K_z(Z)/(2 pi G) = dPhi/dz at (R0, Z) in Msun/pc^2 for Z = 0.35, 0.5, 0.8, 1.0, 1.1;
  v_c(R) = sqrt(R dPhi/dR) at z = 0, R = R0, 12, 16; ST(Z) by MPD4's formula (Gauss with the radial term), and, as a
  check, the direct column of rho_b + rho_c within |z| < Z; Phi(0.5) = Phi(R0, 0.5) - Phi(R0, 0).
- **Inputs used read-only:** RSV1's `rsv1_addendum2.layout(Rd1, 2.0, True, s, b)` for rho_b(R, z) (data, not solver);
  ODF1's `kz_expdisc_hankel` as an analytic reference for known answer C2 only. mu, G = 4.30091e-6, a0, R0 and the
  units are written anew. l per layout from the layout's own stars and gas inside the box (STF1B's l printed beside).
- **Program 1** (STF1B's own, `stf1b.sc_2d`, imported unchanged) is also run on the same eight layout-footings, only to
  read K_z at 0.5, 0.8, 1.0, 1.1 kpc, ST, Phi(0.5) from its converged field (it never printed them).

## 2. Agreement line (program 2 against STF1B A3's printed numbers, per layout, per footing)

**AGREE** on a layout when |Phi400_2/Phi400_1 - 1| <= 2 %, |KZ0.35_2/KZ0.35_1 - 1| <= 2 %, and v_c(R0), v_c(12), v_c(16)
each within 1 %, **with the stiffness AND at l = 0 (the AQUAL columns)**. Also K_z(1.1) of the two programs within 2 %.
Printed beside (information, no word): the tight line, |Delta Phi400| <= 2.0 km^2/s^2 and |Delta KZ0.35| <= 0.9 Msun/pc^2
(1/3 of Widmark's 6.0 and of Bienayme's lower 2.9 sigma... rounded).
**PROGRAMS AGREE on a footing** when every one of its four layouts AGREES **and** program 2 itself puts at least one of
them inside all four A3 windows.

## 3. The line at 1.1 kpc (program 2 is graded; program 1's numbers printed beside and must AGREE by section 2)

Measurements (MPD4's table, quoted there with places), at 1.0 and 1.1 kpc only:
T1 Kuijken & Gilmore 1991 KZ(1.1) 71 +- 6; T2 Holmberg & Flynn 2004 SR(1.1) 74 +- 6; T3 Zhang 2013 KZ(1.0) 67 +- 6,
Bovy & Rix 2013 SR(1.1) 68 +- 4; T4 Bienayme 2014 KZ(1.0) 68.5 +- 1.0; T5 Xia 2016 KZ(1.0) 78.7 +3.9/-4.7, Guo 2020
KZ(1.0) 74.7 +- 1.4; T6 Horta 2024 SR(1.1) 72 +6/-9. n = (model - value)/sigma on the side facing the model; SR
("Sigma rule", MPD4): the model scored with KZ and with ST, the smaller |n| used.

- A team **agrees** on a layout when at least one of its measurements has |n| <= 2.
- A team is **in tension** on a layout when every one of its measurements has |n| > 3 (MPD4's rule).
- **1.1-kpc LINE HOLDS** on a layout when at least 4 of the 6 teams agree.

## 4. Words, per footing (candidate M, l_MW = 1.0 kpc, STF1B A3's layouts)

- **NOT EVALUABLE** if any known answer of section 5 fails or any sabotage of section 6 passes (the failing one named).
- **PROGRAMS DISAGREE** if the footing's PROGRAMS AGREE (section 2) fails; the layouts and quantities that miss are named,
  and the 1.1-kpc numbers are printed as information only.
- **BROKEN AT 1.1 kpc** if the programs agree and on every layout of the footing that program 2 puts inside all four
  A3 windows, at least 2 of the 6 teams are in tension.
- **CONFIRMED** if the programs agree and the 1.1-kpc line holds on at least one layout that program 2 puts inside all
  four A3 windows (the layouts on which it holds are named; the count of the four is printed).
- **CONFIRMED NEAR 0.4 ONLY** if the programs agree, the 1.1-kpc line holds on no such layout, and it is not BROKEN.

Information, not graded: K_z(0.5), K_z(0.8) and Phi(0.5) against Li & Widrow 2021 Phi(0.5) = 376.1 +- 4.6 km^2/s^2
(NPL1 entry LWI), Li & Widrow 2022 KZ(0.5) 48.8 +- 0.4 (I-LW22), Bienayme 2024 KZ(0.5) 45.4 (5 % nominal),
Holmberg & Flynn 2004 SR(0.8) 65 +- 6; Bienayme 2014 KZ(0.35) 44.2 +2.3/-2.9 (already in A3's K-line).

## 5. Known answers (program 2; both footings where a footing applies; all must hold)

- **C1 (l = 0, the action on record):** on RSV1's (Rd1 2.15, s 1.0, b 2.0) layout, Phi400 343.5 / 359.4 and v_c(R0)
  232.8 / 238.1 (RSV1 addendum 2, STF1B A3-K1) within 1 % (Phi400) and 0.5 % (v_c). The AQUAL columns of the eight
  layouts enter the agreement line of section 2.
- **C2 (Newton, grid and box):** a single exponential disc (Sigma0 = 8.9e8 Msun/kpc^2, Rd = 2.5 kpc, h = 0.3 kpc) with
  Newtonian gravity: K_z at (R0, 0.35) and (R0, 1.1) against ODF1's Hankel formula within 0.5 %.
- **C3 (Helmholtz smoother):** a point-like Plummer (1e10 Msun, b = 0.02 kpc) smoothed at constant l = 1 kpc on the 2D
  grid: mass inside spheres r = 1, 2, 5 kpc against M[1 - (1 + r/l) e^(-r/l)] within 2 %; total kept to 1e-6.
- **C4 (far field and boundary):** a Plummer of 6e10 Msun, b = 3 kpc, at l = 0: v_c at 30, 60 and 100 kpc against the
  spherical law's value (mu as above) within 0.5 %.
- **C5 (grid and box):** on (Rd1 2.15, s 1.15, b 1.0), each footing, with the stiffness: a grid 1.5 times finer in each
  direction, and a box of 800 kpc, each change Phi400, KZ0.35, K_z(1.1) and v_c(R0) by less than 0.5 %.
- **C6 (units):** 2 pi G x 1 Msun/pc^2 = 27.02 (km/s)^2/kpc within 0.1 % (MPD4 K3).
- **C7 (converged):** on every graded layout one more Newton step changes Phi400, KZ0.35, K_z(1.1) and v_c(R0) by less
  than 1e-5 (relative); ST(1.1) by Gauss against the direct column within 1 %.

## 6. Sabotages that must be seen to bite (each on program 2, both footings)

- **SB1 l = 0** on the eight working layouts: Phi400 must leave the P-line (289.8 to 313.8) on every one.
- **SB2 l x 3:** the agreement line of section 2 must fail on every one of the eight.
- **SB3 wrong sign of the gradient term** (rho_c + div(l^2 grad rho_c) = rho_ph): either the solver fails to converge
  or the agreement line fails, on every one of the eight.
- **SB4 a0 doubled:** C1 must fail.
- **SB5 2 G in place of 2 pi G in K_z:** C6 must fail and the 1.1-kpc line must fail on every layout.

## 7. Limits

At rest, axisymmetric, the Milky Way only; STF1B's SPARC, small-galaxy and satellite estimates are not rechecked. One
or two cores, minutes per layout. A line changed after any number is seen goes to DEPARTURES.md as POST_HOC and cannot
turn a word. No Lean file (no theorem claimed). RESULT.md prints this file's sha256.
