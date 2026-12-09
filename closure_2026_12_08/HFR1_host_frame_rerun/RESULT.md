# HFR1 RESULT: MSP1 and MSB1 re-run at the frame rule's speeds

Criteria: `HFR1_CRITERIA.md` (origin 4e23fc2e4f), frozen and committed alone before any script or number.

| item | files |
|---|---|
| code | `hfr1.py`, which loads MSP1's and MSB1's machinery unchanged from their own files |
| runs | `run_hfr1.txt`, `run_hfr1_MUTATE.txt` |
| numbers | `hfr1.json`, `hfr1_MUTATE.json` |
| certificate | `HFR1.lean`, `HFR1_MUTATE.lean` (from `hfr1_lean.py`) |

Information only: adopts nothing and changes no gate word or tally. Carl's decision 2026-12-09c (92 cells) stands.
kappa = 1/2, 5.41 and ell FITTED. Footings never pooled. No particle. No fetch.

**Premise PF (stated, not derived for this member).** The record's frame rule (KFR1 F-gal, XFI1 Stage A, under rules 4
and 6) carries over to SEF2's member:
- the Sun and wide binaries move through the Galaxy's standing clock at 229.8 km/s;
- isolated galaxies are at rest in their falling clock, bounded at 0.81 km/s;
- satellites move through their host's clock at 150 and 300 km/s.

## Words (graded on the 92 cells)

| footing | word | HP1 planets | HP2 | HB binaries | HG-iso | HG-sat |
|---|---|---|---|---|---|---|
| canonical | **HOST-FRAME WINDOW HOLDS** | 92 | 92 | 92 | 92 | 92 |
| alt | **HOST-FRAME WINDOW HOLDS** | 92 | 92 | 92 | 92 | 92 |

The margins are wide. The worst values on the 92 cells are:

| quantity | canonical | alt | line |
|---|---|---|---|
| planet multiplier M | 1.0012 | 1.0014 | the planets' lines |
| binaries \|B − 1\| | 0.0016 | 0.0018 | 0.10 |
| isolated galaxies \|B − 1\| | 2.0e-7 | 2.3e-7 | 0.10 |
| satellites \|B − 1\| | 0.0043 | 0.0051 | 0.10 |

Speed sensitivity: binaries at 180 and 280 km/s, planets at 280 km/s and satellites at 450 km/s all still pass 92 of
92 on both footings. The by-hand guess (HOLDS) was right.

## The velocity signature (pre-registered information ii)

The member gives **ONE FORMULA** on both footings, with C_sat constant to within 5 % (4.1 % canonical, 4.5 % alt) over the passing cells and both speeds.
For a satellite moving through its host's clock at v, the boost at 1 kpc rises by

    delta = C_sat (v / 300 km/s)^2 / lambda_s

| footing | C_sat (mean) | range over the passing cells |
|---|---|---|
| canonical | 1.054e-7 | 1.037e-7 to 1.080e-7 |
| alt | 1.230e-7 | 1.209e-7 to 1.264e-7 |

The by-hand estimate was 1.1e-7.

**Sign.** The boost is stronger for faster satellites (delta > 0).

**Anisotropy.** The l = 2 term is negative and comparable in size: B_par - B_perp at 300 km/s runs from -0.0048 to
-0.0009 (canonical) and from -0.0056 to -0.0010 (alt). The boost is weaker along the motion than across it, a
direction the formula alone does not give.

**Isolated galaxies.** No signature: |delta| <= 2.3e-7 at 30 kpc.

**Wide binaries** (Galactic speed, 30 kAU). delta x lambda_s = 4.95e-8 (canonical) and 5.77e-8 (alt), at 229.8 km/s.

**Size on Carl's window** (lambda_s >= 3.16e-5), for satellites at 300 km/s at 1 kpc: 0.06 to 0.34 % (canonical),
0.07 to 0.40 % (alt).

## Re-opened window (pre-registered information i, all 660 cells)

Under PF, **187 of 660 cells pass on both footings**. They are every cell with lambda_s >= 3.16e-6: complete rows of
24 or 23 cells, with no partial rows.

The **satellite row sets the cut**: the highest failing lambda_s is 1.78e-6. Below it, the other rows fail at:

| row | highest failing lambda_s |
|---|---|
| binaries (HB) | 5.6e-7 |
| planets (HP1) | 1e-7 (canonical), 1.8e-7 (alt) |
| isolated galaxies (HG-iso) | 3.2e-9 |
| HP2 | never fails |

The by-hand guess was λ_s ≥ about 5.6e-6 to 1e-5, about 140 to 190 cells. The cut came half a decade lower, and the
count of 187 lands at the top of that range.

At the re-opened edge (lambda_s = 3.16e-6), the same formula gives a satellite signature of about 3.3 % (canonical)
and 3.9 % (alt) at 300 km/s, against 0.3 to 0.4 % at Carl's window's edge.

**What this means.** Under PF the CMB-frame speeds MSP1 and MSB1 used were too high for the binaries and the Sun, and
far too high for isolated galaxies. The window PF allows is one decade wider than Carl's decision. Whether to widen
the window is Carl's decision. This lane does not change it.

## Controls

All pass:

| control | what it checks | result |
|---|---|---|
| KH1 | reproduces MSP1's M_zz and MSB1's B at 370 / 600 km/s | 0.0, identical code |
| KH2 | v = 0 gives exactly 1 in every cell and radius | 0.0 |
| KH3 | stiff clock | 1.2e-10 |
| KH4 | analytic j1 at every radius, 0.3 kpc included | 4.9e-9 |
| KH5 | the 92-cell set equals the decision's | 92 / 92 |

## MUTATE

S_v x 10 reads **HOST-FRAME WINDOW FAILS (0 of 92)** on both footings, as required. HP2 still passes, because it does
not use S_v; HP1, HB, HG-iso and HG-sat fail everywhere.

## Lean

`HFR1.lean` re-derives each word from (cells passing, 92): 92 -> 2 (HOLDS) on both footings. `lean HFR1.lean` exits 0;
`HFR1_MUTATE.lean` claims other words and exits 1. This is word arithmetic only.

## Departures

None from the criteria. Notes:
- The spurious macOS BLAS warnings that MSB1 recorded are filtered by message in `hfr1.py`. Every number is finite and
  every control passes.
- Information (iii) labels "planets280" in the log change only the Sun's speed. Every other row stays at its graded
  speed.

## Limits

- **PF is a premise.** The frame rule was derived for the record's earlier action (KFR1, XFI1) and is carried over
  here, not derived for this member. Everything above is conditional on it.
- **Frozen-Fourier linear estimates.** No nonlinear field solve, and c is constant over the band.
- **Single speeds and radii.** The satellite signature is at 1 kpc only. Its radial shape and orbit average are not
  computed.
- **The ±0.10 lines are MSB1's.**
- **No G row changes.** The formula is a prediction of this candidate under PF. It is not a measurement and not a
  graded line.
