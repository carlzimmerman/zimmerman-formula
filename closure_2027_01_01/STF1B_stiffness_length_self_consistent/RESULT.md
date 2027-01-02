# STF1B result: a stiffness length of calm charge, l = 1 kpc x sqrt(M_b / M_MW), solved self-consistently, brings the field near the Sun onto Widmark's and Bienayme's numbers with the rotation speed and the local surface density held, and keeps SPARC and the small galaxies. WORKS on both footings (A3). It is POSTULATED with one FITTED number, needs the body's total mass, and leaves the satellites exactly as on record (not carried).

2027-01-02. [Frozen page](FROZEN_CRITERIA.md) acd6bfc77d, committed alone before any program or number; sha256
`68b55b7880704e263dbc306ab3c2dfac382afb71829b9c4d98835a8e802edf2a`. Addenda, each committed alone before its program ran:
[A1](ADDENDUM_A1.md) fe5401f7bd (`4398b675...c171`), [A2](ADDENDUM_A2.md) 47edee9998 (`cf8abab3...9415`),
[A3](ADDENDUM_A3.md) 2f7c8d4d60 (`98179ae9...1f51`). [Departures](DEPARTURES.md) D1 (before any number), D2 (operational).
**Not blind; information only:** every measurement was public and seen by the project. This lane moves no gate word and
adopts nothing. kappa = 1/2, 5.41 and L* FITTED. Footings canonical / alt, never pooled. Cold dark energy, never a
particle. Lane id STF1 was taken (closure_2026_12_03), hence STF1B.

## The words

| page | candidate | canonical | alt |
|---|---|---|---|
| frozen | **M-own** (l = 1.0 kpc sqrt(M_b/M_MW), satellite's own l) | **WORKS** | **NOT EVALUABLE** (known answer K2b: 6.36 % against a 6 % line) |
| frozen | M-host (satellite takes the host's 1 kpc) | WORKS EXCEPT SATELLITES | NOT EVALUABLE (K2b) |
| frozen | L (local l = eps_M g^2/(4 pi G a0 rho_c)) | DOES NOT WORK (7 of 25) | NOT EVALUABLE (K2b); would be DOES NOT WORK (7 of 25) |
| A1 | M-own, l_MW from a grid | WORKS (l_MW = 0.9 FITTED; 12 of 25) | by A1's letter NOT EVALUABLE (frozen K2b); with A2's check: WORKS (l_MW = 1.0; 12 of 25) |
| A1 | near-Sun with v_c(R0) held, on MPD2's counts | NOT MET (0 of 25) | NOT MET (0 of 25) |
| A1 | L on its thick branch | DOES NOT WORK (7 of 25) | DOES NOT WORK (7 of 25) |
| A2 | program check K2c in place of K2b | PASS (residual 5e-6; grid f = 2 0.14 %) | PASS (6e-6; 0.14 %) |
| **A3** | **M-own, l_MW = 1.0 (frozen value), on RSV1's layouts with v_c(R0) and Sigma1.1 held** | **WORKS (4 of 27 layouts inside every window, all 4 keep the outer speeds)** | **WORKS (4 of 27, all 4 keep the outer speeds)** |

Known answers K1, K2a, K3 to K6 pass on both footings; K2b passes on canonical (5.29 %) and fails on alt (6.36 %);
sabotages S1 to S5 all bite. A1-K1, A1-K2, A3-K1 pass; A2's K2c passes on both.

## In plain words

**1. The term.** The calm charge gets a gradient energy (beta/2)|grad n_c|^2 and its rest balance becomes soft, so at rest
`rho_c - div(l^2 grad rho_c) = rho_ph[Phi]`, with rho_ph = div[(1 - mu) grad Phi]/(4 pi G) computed from the TOTAL field of
the smoothed solution, and `lap Phi = 4 pi G (rho_b + rho_c)`. At l = 0 this is the action on record at rest (checked: K1).
It is a NEW term, **POSTULATED**; the action on record has nothing that does it (THK1B step 1). Its length is **FITTED**.

**2. What sets l, and whether sqrt(M_b) is derived.** Under candidate M, l = eps_M r_M with r_M = sqrt(G M_b / a0):
r_M(MW) = 9.95 kpc canonical, 9.05 kpc alt, so **eps_M = 0.1005 (canonical), 0.1105 (alt)** for l_MW = 1.0 kpc. No symmetry
of the action fixes it (the deep-law scale invariance forbids every length). A local form does give the sqrt(M_b) growth:
**l = eps_M |g|^2/(4 pi G a0 rho_c)** equals eps_M r_M (1 + r_M/r + ...) round any isolated body in the deep-law region
(checked: K6, 1.007 at 200 r_M). But that local form **fails near the Sun** (candidate L: 7 of 25 counts, on both
footings, from either start): inside the disc it sets l by the local calm density, which gives 0.4 to 0.5 kpc on the
R_Lian_F_Val rows and 1.1 to 1.6 kpc on McMillan's, so l follows the count instead of the body, and on the R_Lian_F_Lia
and APO-Lia rows it does not settle in 400 steps. **So the sqrt(M_b) scaling of the working candidate is put in by hand,
not derived,** and it needs the body's total mass (not local). That is its main theoretical weakness.

**3. Near the Sun, self-consistently (frozen pass, MPD2's 25 counts).** Solving the smoothing inside the balance (not after
it) lowers Phi400 a further 1 to 6 % below THK1B's after-the-fact numbers (most on the light R_Lian_F_Lia counts, and more
on alt: that is why the guessed 6 % line K2b failed on alt; A2 shows the solution is a true fixed point, residual 6e-6,
and grid-independent, 0.14 %). Candidate M, per-count l = 0.65 to 1.0 kpc: **12 of 25 counts on both lines, from all five
rows, on each footing** (T asked for 11 from 3 rows). McMillan's own count: 355.6 / 50.2 (canonical), 362.0 / 51.2 (alt),
against 301.8 +- 6.0 and 44.2: it stays off, as the page said it would (its stars and gas alone give 308).

**4. The catch the frozen pass hid, and the addendum that fixes it (A1, A3).** MPD2's counts cannot carry the rotation
speed at the Sun under the action: v_c(R0) = 139 to 216 km/s (canonical) on the 25 counts before any stiffness, and the
passing counts are mostly the light R_Lian rows at 140 to 175 km/s. So **no count is inside 221 to 237 km/s (0 of 25)**,
with or without the stiffness (A1, NOT MET). The near-Sun "pass" on MPD2's counts is therefore not a fix of the Milky Way.
A3 asks the fair question on RSV1's published-range layouts, which do carry v_c(R0):

| layout (B2 layers, Rd2 2.0 kpc) | Sigma1.1 | canonical Phi400 / KZ0.35 / v_c at R0, 12, 16 kpc | alt |
|---|---|---|---|
| Rd1 2.15, discs x 1.15, bulge x 1.0 | 48.2 | **298.8 / 44.1 / 228.1, 215.2, 205.6** | **304.5 / 45.0 / 233.0, 221.3, 212.4** |
| Rd1 2.15, discs x 1.15, bulge x 1.5 | 48.2 | 300.5 / 44.4 / 233.8, 219.7, 209.5 | 306.2 / 45.3 / 238.7, 225.8, 216.3 |
| Rd1 2.15, discs x 1.15, bulge x 2.0 | 48.2 | 302.4 / 44.7 / 239.3, 224.0, 213.3 | (v_c 244, out) |
| Rd1 2.5, discs x 1.0, bulge x 2.0 | 50.3 | 306.8 / 45.2 / 227.2, 216.5, 207.7 | 312.5 / 46.1 / 232.0, 222.6, 214.5 |
| Rd1 2.5, discs x 1.0, bulge x 1.5 | 50.3 | (v_c 221.3, out) | 311.0 / 45.9 / 226.1, 218.0, 210.5 |
| the same layouts without the stiffness (RSV1) | | 368 to 382 / 53.7 to 55.4 | 386 to 402 / 56 to 58 |

Targets: Phi400 301.8 +- 6.0 (Widmark), K_z(0.35)/(2 pi G) 44.2 (Bienayme), v_c(R0) 229 (Eilers; window 222 to 240),
Sigma1.1 47.1 +- 3.4 (McKee), v_c(12, 16) 221, 212 (Eilers, RSV1's 10 km/s check). **Four layouts on each footing sit
inside every window at once, with the frozen l_MW = 1.0 kpc and no new number.** The best (Rd1 2.15, discs x 1.15) gives
Phi400 299 / 305, K_z 44.1 / 45.0, v_c 228 / 233 km/s, and local stars and gas 48.2 Msun/pc^2 (McKee 47.1). This is RSV1's
missing piece: at fixed v_c the stiffness lowers the vertical pull near the plane by about 20 % while the in-plane pull
falls by only 1 % (v_c drops about 2.7 km/s).

**5. Galaxies and small galaxies (self-consistent, spherical ESTIMATE, l_MW = 1.0).** SPARC (3166 points): 2.5 %
(canonical) / 2.9 % (alt) of points move more than 0.1 dex from the law; rms against the data 0.1768 -> 0.1741 and
0.1787 -> 0.1737 (slightly better). Line HOLDS. Isolated small galaxies keep 0.993 to 1.000 of the law's pull (Draco,
Sculptor, Fornax, Crater 2, Antlia 2, a DF44-like and a gas-rich UDG). Line HOLDS.

**6. Satellites (FLS1's 31 bodies, rule B, self-consistent, at rest).**

| reading | canonical: 31 / 28 / 26 (G, off) | alt | Crater 2, Antlia 2, Draco (measured/predicted, alt) |
|---|---|---|---|
| record (l = 0) | +0.121 6 / +0.109 6 / +0.117 4 | +0.084 5 / +0.072 5 / +0.078 3 | 0.20, 0.34, 1.77 |
| own l (M-own, A1, A3) | +0.122 6 / +0.109 6 / +0.118 4 | +0.084 5 / +0.073 5 / +0.079 3 | 0.20, 0.34, 1.77 |
| host l = 1 kpc (M-host) | +0.590 23 / +0.561 20 / +0.597 18 | +0.550 23 / +0.525 20 / +0.561 18 | 0.27, 0.38, 3.73 |
| local (L) | as own | as own | as own |

With its own l (2 to 30 pc) a satellite is untouched: **the satellites stay exactly as on record**, which itself does not
carry them (FLS1: NO RULE HERE CARRIES THEM; too slow by 1.2 to 1.3 in the middle; Crater 2 and Antlia 2 far too fast for
their pull, 0.20 and 0.34). If a satellite took the host's 1 kpc it would lose three quarters of its pull (Draco 3.7 times
too slow): that reading BREAKS the satellites. The local form picks the own reading by itself.

## What it means (no vote; Carl decides)

- **A working near-Sun candidate exists**, inside published ranges on both footings: one postulated term (a stiffness of
  calm charge), one number (l_MW = 1.0 kpc, eps_M = 0.10 / 0.11 of the MOND radius), fixed before A3 was run. With it the
  flattened cold layer of ODF1 is thickened to about a kiloparsec, and Phi400, K_z(0.35), v_c(R0), v_c(12, 16) and the local
  surface density all land on the measurements at once on four of RSV1's 27 layouts, while SPARC and the isolated small
  galaxies keep the law.
- **Its costs, said plainly:** (i) the term is POSTULATED, not in the action on record; (ii) l = 1 kpc was read off THK1B's
  after-the-fact scan of the same near-Sun data, so the near-Sun agreement is a fit of one number, not a prediction
  (A3 used the frozen value; A1 shows 0.9 to 1.0 is where the counts prefer it); (iii) the sqrt(M_b) growth is put in by
  hand and needs the body's total mass; the one local form tried that gives it (L) fails in the disc; (iv) the layouts
  that work have discs 15 % heavier than McMillan's with Rd1 2.15 kpc, or Rd1 2.5 with a bulge and bar 1.5 to 2 times
  McMillan's (inside published ranges, at their ends for the bulge); (v) the satellites are untouched: the satellite
  failure on record stands; (vi) at rest, spherical estimates outside the Milky Way, one program (with A2's grid check).
- G16-P and the flattened shape: this lane gives Carl a third option beside "keep" and "drop": the shape is kept as the
  action's at-rest limit, and the postulated stiffness thickens it. Nothing here adopts it.

## Tags

- POSTULATED: the stiffness term and its closure; the sqrt(M_b) growth (candidate M); the local form (candidate L).
- FITTED: l_MW = 1.0 kpc (from THK1B's scan; A1's grid prefers 0.9 canonical, 1.0 alt); kappa = 1/2, 5.41, L*.
- COMPUTED (`stf1b.py`, `stf1b_a1.py`, `stf1b_a2.py`, `stf1b_a3.py`; sha256 in `SHA256SUMS`): every number.
- By hand: the linear-response form of the term; the deep-law identity of L (D1, checked by K6). No Lean file; no theorem
  claimed. ESTIMATE: SPARC, small galaxies, satellites (spherical, at rest).

## Open, and what would settle it

- A second, independent program for the 2D self-consistent solve (A2's grid check is within the same code).
- A local, action-level reason for l proportional to r_M that also works inside a disc (L does not).
- The satellites' amount of cold charge (FLS1's open part) is untouched by this term; motion lanes (LSS2, WSM1) unaffected.
- RSV1's layouts are McMillan-shaped only; the working ones should be checked against the measured disc scale lengths and
  bulge mass with their errors, and against K_z at 1.1 kpc.

## Files

[`FROZEN_CRITERIA.md`](FROZEN_CRITERIA.md), [`ADDENDUM_A1.md`](ADDENDUM_A1.md), [`ADDENDUM_A2.md`](ADDENDUM_A2.md),
[`ADDENDUM_A3.md`](ADDENDUM_A3.md), [`DEPARTURES.md`](DEPARTURES.md), `stf1b.py`, `stf1b_canonical.out`, `stf1b_alt.out`,
`stf1b_results_{canonical,alt}.json`, `stf1b_checks_SABOTAGE_{none,S1..S5}.out`, `stf1b_a1.py`, `stf1b_a1_{canonical,alt}.{out,json}`,
`stf1b_a2.py`, `stf1b_a2_{canonical,alt}.{out,json}`, `stf1b_a3.py`, `stf1b_a3_{canonical,alt}.{out,json}`, `SHA256SUMS`.
