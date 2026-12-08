# GQS1 result: UNSTABLE IN M1 (sheet), on both footings. Every other medium is stabilised.

Written 2026-12-08 at about 05:45 UTC (clock read first: 05:44). Criteria `GQS1_CRITERIA.md` were committed alone first
(local bad217c412). One script, `gqs1.py`, was run three times in a row: main, `--mutate`, `--grade`. Then the Lean
certificate and its mutant were checked. `gqs1_info.py` is information only and was run after the grade.
kappa = 1/2 and 5.41 FITTED. Canonical and alt are never pooled. **Information only. Changes no gate word. Adopts
nothing.**

## First line

| footing | word |
|---|---|
| canonical (T* 3.65e-26, 4.22e-26) | **UNSTABLE IN M1 (sheet)** |
| alt (T* 2.98e-26, 3.16e-26) | **UNSTABLE IN M1 (sheet)** |

The setup is TSS1's soft screen written as generalised QUMOND, E = |g|^2 + S(T) W_Q(g) with S = 1/(1 + T/T*).
- **Where pressure does not stop the growth:** cold (10 K) gas in a sheet whose own density is about T*/(4 pi G). Real
  pressure does not remove KT40's high-k growth there. The growth time at kL = 10 is 3.5-5.3e4 yr, against a free-fall
  time of 3.0-3.5e5 yr.
- **Where it is stabilised:**
  - spherical and filamentary cores (the screen stiffens them);
  - the 15 kAU wide-binary shell;
  - the Solar System at the screen's half point;
  - globular-cluster Plummer cores.

  In the dilute media this is by four to eight orders of magnitude.

**Erratum to the criteria (a parenthetical only; no row changes).** Section 3 (b) says that M1's frozen density,
rho0 = T*/(4 pi G), is "n_H2 about 1e7 cm^-3". That was a unit slip. rho0 = 3.6-5.0e-17 kg/m^3, which is **n_H2 about
7,600-10,700 cm^-3**, an ordinary molecular-cloud core or filament density. The frozen row is rho0 = T*/(4 pi G), as
written. The correction makes the finding more relevant, not less: the unstable regime is common star-forming gas.

## (a) N on a general jet

sympy's second variation of E along delta H = nn (printed in full in `gqs1.out`) reduces exactly to:

    N(n) = (W_Q/2)(2/3) [ 2q / (T*^2 (1+tau)^3)  -  (1-q) / (T_F T* (1+tau)^2) ],
    q = (n.H.n)^2 / H:H,  T_F = sqrt(2/3 H:H),  tau = (T_F + T_host)/T*.

- The first term comes from S'' (dT)^2 and is positive.
- The second term comes from S' T'', where T'' >= 0 because the key is convex. It is negative.
- N increases with q.
- On a rank-one jet (q = 1), N > 0 at every T. This is where KT40's theorem bites.
- For q <= 1/2 with tau < 1, the convexity term wins and N < 0. Isotropic and cylindrical interiors are therefore
  stiffened.

c*^2_max(g0, T) is the maximum over n and over Poisson-admissible H, with the responding density equal to the total.
It peaks at T/T* of about 0.3-1. In km/s:

| g0 / a0 | canonical 3.65e-26 | canonical 4.22e-26 | alt 2.98e-26 | alt 3.16e-26 |
|---|---|---|---|---|
| 0.1 | 0.033 | 0.031 | 0.045 | 0.043 |
| 1 | 0.166 | 0.155 | 0.223 | 0.216 |
| 3 | 0.338 | 0.314 | 0.452 | 0.439 |
| 10 | 0.692 | 0.643 | 0.925 | 0.898 |

The full grid (T/T* from 0.01 to 100) is in `gqs1.out`. It falls to about 1/35 of the peak by T/T* = 100.

## (b) c* per medium and footing

Graded wavenumber k = 10/L. The time line is min(age, dynamical time). Xi = sum of c*_i^2 / c_i^2.

### M1: dense core, 10 K, c_s = 0.188 km/s, L = 0.1 pc

| row | sphere c* | filament c* | **sheet c*** | sheet Xi | sheet t_g (yr) | t_ff (yr) | t_sc (yr) |
|---|---|---|---|---|---|---|---|
| canonical 3.65e-26 | -0.327 | -0.150 | **+0.284** | 2.27 | 4.6e4 | 3.19e5 | 5.20e5 |
| canonical 4.22e-26 | -0.304 | -0.139 | **+0.264** | 1.96 | 5.3e4 | 2.97e5 | 5.20e5 |
| alt 2.98e-26 | -0.388 | -0.178 | **+0.336** | 3.19 | 3.5e4 | 3.53e5 | 5.20e5 |
| alt 3.16e-26 | -0.377 | -0.173 | **+0.327** | 3.01 | 3.7e4 | 3.43e5 | 5.20e5 |

All c* values are in km/s. A negative c* means c*^2 < 0: the screen adds stiffness.

Information (`gqs1_info.out`): a 10 K sheet at g0 = 2.32e-10 has c* > c_s for:
- canonical: rho/(T*/4 pi G) from 0.09-0.11 up to 2.6-3.0, which is **n_H2 of about 900-1,200 up to 27,000 cm^-3**;
- alt: rho/(T*/4 pi G) from 0.06-0.07 up to 3.7-3.9, which is **n_H2 of about 470-530 up to 30,000 cm^-3**.

Thermal pressure alone would stabilise the frozen sheet above 20-23 K (canonical) or 30-32 K (alt).

### M2: 15 kAU shell around a 1.5 Msun pair (tau 0.84-1.18, Kepler q = 2/3, g0 = 2.72e-10)

| row | stars c* (m/s) | warm ISM | cold neutral ISM | comets | Xi |
|---|---|---|---|---|---|
| canonical 3.65e-26 | 1.25 | 0.52 | 6.39 | 0.24 | 8.2e-5 |
| canonical 4.22e-26 | 1.15 | 0.48 | 5.87 | 0.22 | 6.9e-5 |
| alt 2.98e-26 | 1.48 | 0.61 | 7.52 | 0.28 | 1.14e-4 |
| alt 3.16e-26 | 1.44 | 0.60 | 7.34 | 0.28 | 1.09e-4 |

The stabilising speeds are:
- stars: sigma 20 km/s (kinetic);
- warm ISM: c_s 6.67 km/s;
- cold neutral ISM: c_s 0.71 km/s;
- comets: sigma 0.17 km/s (kinetic).

**Kinetic criterion and why it applies.** Stars and comets are collisionless. At high k the screen acts as a
k-independent contact potential, delta Phi = -(c*^2/rho) delta rho. The Maxwellian Vlasov response then gives growth
iff c*^2 > sigma_1D^2 along k (KK control: threshold exact; cold limit gamma -> k c*).

**Carl's lead's guess** was c* ~ sqrt(W_Q/T*) ~ 0.5 km/s at 15 kAU. That guess assumes a responding density of about
T*/(4 pi G). At that density this jet gives 0.157-0.170 km/s, and the maximum over admissible H at g0 of about 3 a0
gives 0.31-0.45 km/s, so the order of magnitude is right. The real media at 15 kAU, however, are 1e-3 to 1e-8 of that
density, so their c* is 0.2-7.5 m/s.

### M3: Solar System at the half point (r_h 12.95 / 12.34 kAU canonical, 13.86 / 13.59 kAU alt)

| row | Oort comets c* | local warm cloud c* | stars c* | Xi |
|---|---|---|---|---|
| canonical 3.65e-26 | 0.23 m/s | 0.51 m/s | 1.22 m/s | 2.4e-6 |
| canonical 4.22e-26 | 0.20 m/s | 0.44 m/s | 1.07 m/s | 1.8e-6 |
| alt 2.98e-26 | 0.31 m/s | 0.66 m/s | 1.59 m/s | 4.4e-6 |
| alt 3.16e-26 | 0.29 m/s | 0.62 m/s | 1.50 m/s | 3.8e-6 |

The stabilising speeds are sigma 0.15 km/s for the comets, c_s 6.67 km/s for the warm cloud and sigma 20 km/s for the
stars.

### M4: globular-cluster Plummer cores (kinetic)

- **P-dense (1e6 Msun, a = 1 pc).** The worst radius is r/a 4.2-4.8 (tau about 2.5). There c* = 0.189 / 0.194 km/s
  (canonical) and 0.202 / 0.203 km/s (alt), against sigma 12.2-12.9 km/s. Xi is 2.3-2.7e-4.
- **P-loose (1e5 Msun, a = 3 pc).** c*^2 <= 0 at every radius, because the core is isotropic (q = 1/3) and the halo's
  tau is small.

## (c) KT40's MW rows under this screen

| row | max |B_GQS / B_KT40| | scaled B term in dPhi/dz | Newton + A |
|---|---|---|---|
| canonical 3.65e-26 | 1.7e-3 | <= 2.4 (km/s)^2/kpc | 601.3 |
| canonical 4.22e-26 | 1.5e-3 | <= 2.1 (km/s)^2/kpc | 601.3 |
| alt 2.98e-26 | 2.4e-3 | <= 3.7 (km/s)^2/kpc | 640.6 |
| alt 3.16e-26 | 2.2e-3 | <= 3.5 (km/s)^2/kpc | 640.6 |

These are the maxima at representative jets: g from 5e-11 to 1.5e-10 m/s^2 and T_F from 1e-31 to 1e-29 s^-2.

- **The B stress is negligible:** at most 0.6 % of Newton + A. A direct local estimate, B term / A term ~
  W_Q / (T* L (nu-1) g) with L = 0.3 kpc, gives 4-6e-4.
- **The vertical force at R 12 kpc, z 0.3 kpc stays toward the plane.** KT40's sign reversal (B = -1445 / -1577) does
  not occur.
- **tau there is 2.5-3.4e-4, not 1e-5.** T_host (9.08e-30) dominates the key; T_F alone gives about 3e-5.

**Dwarf-virial row.** The central tau of the Draco-like Plummer is 2.3-3.2e-4. The screen's virial term is bounded by
about 3 tau |A| = 0.004-0.005 (km/s)^2, against KT40's A of 5.55 and B of -25.97.

The homology scaling explains why this term is so small:
- Under fixed-mass homology the T_F part of U_scr = (1/8 pi G) integral (1-S) W_Q scales as lambda^0 when the external
  field dominates, so its leading virial is zero.
- The T_host part is a uniform rescaling of A by 1 - O(tau_host).

So the dwarf virial stays positive. KT40's negative-virial mechanism needs a B that grows with compression; this
screen's B does not.

## Controls (all pass)

| control | result |
|---|---|
| KT40 | the generic sympy code reproduces Nrad, Ntan, Krad, Ktan to 2.6e-12 |
| KX | closed form vs sympy agree to 1.1e-14 on 20 random jets; Richardson FD agrees to 6.6e-8 |
| KQ | closed Q vs quadrature agree to 2.5e-13; W_Q > 0 |
| KK | kinetic threshold exact; cold limit 0.999999 |
| KP | planted convex screen S = 1 - T/(100 T*): max c*^2 = 0 on the grid, no medium unstable |
| MUTATE | W_Q -> -W_Q flips the sphere and filament to unstable on both footings (`gqs1_MUTATE.json`) |
| KR | nice 15, one process, 0.43 GB peak, 2.7 min |
| Lean | `GQS1.lean` proves both words over the 14 + 14 integer-rounded rows: exit 0. `GQS1_MUTATE.lean` (canonical sphere claimed unstable): exit 1 |

## By-hand against result

The by-hand guess was **UNSTABLE IN M1 (sheet) on both footings, everything else stabilised**, with a sheet c* of
about 0.3-0.4 km/s, a t_g of a few 1e4 yr and B_GQS about 1e-4 of KT40's B. All of that held. The B ratio came out
at 1.5-2.4e-3, about 10x the guess, and is still negligible. The n_H2 in the parenthetical was wrong (see the
erratum).

## What this means (information)

**What GQS1 settles:**
- In the generalised-QUMOND writing, the soft screen keeps a real matter-sector instability.
- That instability does not sit where G2's data live (wide-binary shells, the Oort region, the Solar System), nor in
  globular clusters or the MW disc.
- It sits in cold, sheet-like molecular gas at n_H2 of roughly 1e3-3e4 cm^-3, where the screen's T ~ T* is reached by
  the gas's own density. Its growth time there is about a tenth of the free-fall time.

**Possible escapes, none tested here:**
- A key built from the traceless (tidal) part of H only, so that local density does not switch the screen.
- Nonthermal support. Turbulence is isotropic only on average, and magnetic pressure gives no support along B.
- A physical short-distance cutoff.

## Limits

- Linear, frozen-coefficient, leading order in k (WKB at kL = 10); the growth is faster at shorter waves.
- Local nonrelativistic field equations. The triangular form's relativistic consistency (TWA1's ghost) is not
  re-examined.
- Media parameters are frozen representative values, not fits. M1's geometries are idealised interiors (sphere,
  infinite cylinder, infinite slab).
- Magnetic fields, turbulence and non-Maxwellian distributions are not included.
- The MW and dwarf rows are by scaling against KT40's stored numbers, not new field solves.
- Not blind: TSS1, SGS1 and KT40 were known.

## Files

| file | role |
|---|---|
| `GQS1_CRITERIA.md` | frozen criteria (committed alone) |
| `gqs1.py` | controls, (a), (b), (c), MUTATE, grade |
| `gqs1.out`, `gqs1.json` | main run |
| `gqs1_MUTATE.out`, `gqs1_MUTATE.json` | MUTATE run |
| `gqs1_grade.out`, `gqs1_grade.json` | words |
| `gqs1_info.py`, `gqs1_info.out` | sheet density window and stabilising temperature (information) |
| `gqs1_make_lean.py`, `GQS1.lean`, `GQS1_MUTATE.lean`, `*_lean.out` | Lean certificate and mutant |
