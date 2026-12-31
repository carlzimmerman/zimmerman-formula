# KHR1B: blind second program for KHR1 part A

Written from `../../closure_2026_12_29/LTF1_the_final_check/RULES.md` (sections 1 to 4 and 6) and the brief alone; no other file of the repository was opened. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Files: `khr1b.py` (the program), `check_khr1b.py` (section 8, prints PASS/FAIL lines).

    python3 -B khr1b.py run SET GAL ORB N DRAW OUT.json [nomeet] [broken]
    python3 -B khr1b.py body
    python3 -B check_khr1b.py [C0 ... C6]

`KHR1B_DT` sets the step in billions of years (default 0.001); `KHR1B_T` sets the length of a run (default 5.0).

## The two changes from RULES.md (from the brief)

- (a) The middle is the mass-weighted mean place and velocity of ALL bits (stars, and cold bits in G, C or X) within 10 kpc of the last middle, repeated until it moves by less than 1e-5 kpc. Every grid and every sphere is centred on it. "Mean" is read as mass-weighted.
- (b) Cold charge at rest, no speed, on the law. E - D = g, D = max(D0, E/(1+E)) + eps E (solved by bisection), M_cold(<r) = D a0 r^2/G, made non-decreasing. No E1 cut: it ends at the first r_e where (M_stars + M_cold)/(4/3 pi r^3) falls to 200 rho_m (1+z_f)^3 = 63,544 Msun/kpc^3. `body` and C0 give 3.1516e12 Msun at r_e = 228.64 kpc for "3e10", and 3.2842e12 at 233.40 kpc for "1e11".

## What the program does that the page does not say

**Bodies.** The stars are a Hernquist sphere with Ms inside the 60 a cut (normalised to the cut). Eddington's formula is applied in the pull of stars plus cold charge, unsoftened, with the potential measured from its value at 60 a. f = d/de of the integral of (drho/dPsi)/sqrt(e - Psi), and speeds are drawn by rejection. The stars are drawn before the cold bits, so the same DRAW gives the same stars at any N. Cold bits are equal in mass (M_cold/N), placed by inverting M_cold(<r), isotropic, and at rest against the galaxy. The orbit's place and speed are added to everything.

**Grids.** Six nested cubic grids of 32^3 cells, each 4 times finer than the last, centred on the middle. Half-widths are 1280, 320, 80, 20, 5 and 1.25 kpc (cells 80 down to 0.078 kpc). Convolutions are isolated (zero-padded FFT, Hockney) with CIC assignment. A bit belongs to the finest grid whose box, shrunk by 2 cells, holds it. Its field is the sum of the "ring" fields of every coarser grid (bits outside the next finer box) and the "full" field of its own grid. Bits outside the outermost box (more than 1120 kpc from the middle) feel the galaxy as a point mass at the grid mass's centre. They put no mass on the grids and feel no push from the galaxy.

**Gravity.** The kernel is Plummer-softened with s = 0.3 kpc at every level. It is averaged over the source cell for offsets of up to 2 cells, and is 0 in the cell itself. The field is read at the bits by CIC. The cluster's pull is analytic (NFW).

**Push, the exact slope of F.** D_g (bits in G) and D_c (C bits plus the cluster's own settled charge) are evaluated at the cell centres of every grid with the same kernel as gravity, divided by a0. F is summed over the cells each grid owns (each grid minus its finer box; the finest grid entirely). From each part of F the term linear in D_k is taken out: E(D0) R-hat . D_g for G, and the matching terms for C. That part is round about the cluster's middle and is put in analytically (a0 E(D0) on G; a0 [E(D0 + Dc,cl) - b S'(Dc,cl)] on C), as section 2 allows. What remains converges on a finite box. The push on a bit is the exact derivative of that discrete F. Y = a0^2/(4 pi G) times the sum over cells of vol V' . K_D(x - x_c), where V' is the derivative of the integrand with respect to D_k. The cells of finer grids are restricted to coarser ones by the transpose of the interpolation. The bit is accelerated by the CIC gradient of Y. C1 shows force = -dF/dx to between 2e-6 and 2e-4. For C, E is nil beyond R = 3200 in both the analytic part and F; the wall is kept there (the page names only E).

**Cluster tables.** Shares are straight in R and constant outside the given radii (loose share 0 inside 50). The masses of loose and settled charge are integrated from R = 0.01 kpc. Jeans is isotropic, integrated to 1e6 kpc. "Other galaxies" = 0.18 x the share of this galaxy's cold bits in G or C at the start of the round. Broken = the rest, cut at 0.

**Spheres.** Hg, yg, y2, HL and yl are integrals on 900 log-spaced radii from 0.01 to 3e4 kpc. Held is the iteration of section 3, with the potential of shells of held bits (no softening, a bit's own mass left out) and h = Hg for G bits. At rest in the galaxy uses M(<r) of all bits.

**Meetings.** Every 4 million years: 4 steps at dt = 1 million years. Order in a round: own meetings (bits that meet, in random order), then cluster meetings (random order), then let go (heights and held worked out again after the meetings), then shapes (set J). Heights, held and the cluster tables are fixed during a round; "at rest" uses each bit's velocity at the moment it meets.
- Each cold bit draws once in a round, with odds 1 - exp(-k rho h), and if it meets, picks one of its 16 nearest cold neighbours at random. A bit can also be picked as another's partner. This is the literal reading of "a cold bit meets with the odds"; see the ambiguity list.
- rho = 15 m/(4/3 pi r16^3), with r16 the distance to the 16th neighbour (all cold bits, all states), never under 0.3 kpc. 15, not 16, makes the estimate unbiased; C3 checks the rate against the true density.
- 3(c): only the bit whose height falls more may go over; if it may not join, nobody goes over.
- 5 with a loose partner: "the halo it may join" = G if held, else C.

**Set J.** Shape carriers are the G bits with u <= 30 km/s at each round. Each carrier's 16 nearest carriers are found at the round, and L is fitted by least squares from them at every step. After each step h <- (1 - dt L)^T h (1 - dt L). Volume = m/rho (the meeting density); W = a0^2/(4 pi G) U(D1) on spheres. Forces are the exact partner of the flow, pair by pair: f = A^T c with A = 2 vol W (dS^2/dh) h, so momentum is kept. dS^2/dh is taken by central differences. The slopes of volume, W and of the direction n are left out. Guard: a shape with S^2 > 100 (or not finite) at a round is made fresh; it is counted and its energy added up (guard_n, guard_E). Fresh shapes are given to bits that newly carry one and to the bits of a meeting that changed something with w > 30 km/s.

**Time.** Kick-drift-kick leapfrog, the middle worked out again at every step, outputs every 0.1 billion years. OUT.json carries the brief's keys and RULES section 7's keys (stars, G, C, X, rest, held, guard_n, guard_E, U0), plus the meeting ledger. U0 = a0^2/(4 pi G) times the integral of U(|D0 + D_g|) - U(|D0|) at the start.

## Where RULES.md was read one way of several

1. Hernquist mass: Ms inside the 60 a cut (not Ms for the uncut sphere).
2. The middle: mass-weighted mean.
3. Own-meeting count: each bit draws once with the stated odds and can also be drawn as a partner, so a bit's total chance of a meeting is about twice the stated odds. If the first program halves the initiator odds instead, own-meeting rates differ by a factor of about 2.
4. The 16-neighbour density: 15 m/V16 (unbiased). 16 m/V16 is 6.7% higher.
5. "E taken as nil beyond R = 3200" applies to E only; the wall of the cluster's settled charge is kept.
6. F's term linear in D_k is moved into the analytic round part, so the grid only solves what the galaxy adds and F converges on a finite box.
7. "Calm" for the other-galaxies share = G or C.
8. Heights, held and the shares are frozen during a round of meetings.
9. Set J: neighbour lists and volumes are set once per round, and L is worked out every step.
10. The softening of 0.3 is used for the field D that enters the push as well as for gravity; the page gives no smoothing for the push.

## Section 8 at small size (see check output)

- C0, C2, C3, C4, C5 pass.
- C1 push passes in every group, inner, outer and C bits, to between 2e-6 and 2e-4. Groups leave out bits that would cross a grid's edge within the shift, since F jumps there.
- C1 gravity: stars and C bits pass at 0.9%. An off-centre G group at 20 to 80 kpc fails narrowly at 1.15%: cells there are 5 kpc, and pairs closer than about 2 cells are smoothed.
- C6: half the step passes (0.46%). Twice the bits fails at N = 2,000 against 4,000 (12%); see below.

## Known sensitivities, said before any graded run

- **Graininess.** Cold bits sample a stiff law. One bit of 6.3e8 Msun (N = 5,000) makes D of about 3 near itself, where E is very steep (E about 15 at D = 0.98, about 57 at D = 1.17). At 5,000 bits the inner 4 kpc empties of cold bits within 0.1 billion years and the stars inside 4/3 Re lose about 30%. With the cold bits frozen, the stars lose about 5%, from the 0.3 softening against an unsoftened Eddington. Full-size runs (80,000+ bits) were not made here, by the brief's compute limits.
- **The marginal halo.** Outside about 30 kpc the laid body has D only 0.3% above D0 (D tends to D0/(1 - eps)). A 1% error in D on a grid turns E off there, so the outer halo is close to the threshold on any grid.
- **Speed.** 5,000 bits, 0.1 billion years (100 steps): 42 s on the loaded machine (about 0.42 s a step). 88,000 bits for 5 billion years was not timed.
