# MUT2 FROZEN CRITERIA: the full symbolic Lagrangian brute force

> Written before any script of this lane, any run and any number of this lane. Changes after this
> file go in an append-only `DEPARTURES.md`, each entry written before it is used, saying which
> numbers had been seen. **Every output carries:** a null applies only to this grammar, these
> operators, these budgets and these graders. A member that reads well is a member of a grammar,
> not a theory. **kappa = 1/2 and 5.41 FITTED. a0 = c H0 / 5.79 on both footings (canonical
> 9.3603e-11, alt 1.1312e-10 m s^-2), never pooled.** Footings never pooled. Adopts nothing;
> changes no gate word. No network of any kind. Own folder `deepseek_push/AGENTS_2026_12_10/MUT2/`.

## 0. Question, and what is on the record (not blind)

MUT1 (`closure_2026_12_09/MUT1_lagrangian_mutation_search`) is incomplete: its canonical run 1
completed (best 11 / 4 / 2 / 0), run 2 was killed by the shared disk, the alt footing was never
run, and its K1 control failed. Its frozen criteria, core, search and checkpoint are on disk and
are used here read-only. Its smoke run and its main run both found the same structure: form B's
carrier with a body-length screen near the wide-binary scale (L ~ 12 kAU) and a field switch at
g* = 1e-10, reading **11 / 4 / 2 / 0** (G2 passes: bins chi2 10.48 / 11.35, S4 1.1631 / 1.2219,
EXT 1.1662 / 1.2039; G1 0.374 / 0.426 x Park). MUT2 is therefore **not blind** to that member.

Closed grammars read before writing, not repeated here: ASG1 (37,491,750 members; 0 beat form B;
G2 and G6 never pass together), VSG1 (0 beat, 0 tie), MASTER_SCREEN (41,664; best 7/10),
MECH_SYNTH (1,838 genomes; no beat; G2/G6/G8 exclusion), MECH_AUDIT (the harness findings: the
mis-scaled T_L1/T_L2, the template-only G2, the G10c construction artefact), MASTER_CHARGE
(0/1,656 G11a and 0/901 G13a), VORTEX (max dq 0.011/baryon against 1.48-15.05 needed),
form B / SYNTH2 / TSS1 / TWR1, SMR1 (route P passes at 3 R_HI only because SPARC is graded at
0.923 R_HI; route S, both samples at 3 R_HI, FAILS), TWOKEY (its best 2-D qnotch object reads
4/5 at L1 and 5/5 at L2), RAW13b (raw eRASS1 under the G13a line but FRAGILE and NOT EVALUABLE
by its frozen word), RAW11 (the G11a 0.5-1.1 Mpc gap shrinks to +0.068/+0.086; the 1.3-2.7 Mpc
group is -0.36/-0.43 dex), RAW2 (raw G2 gamma 1.0683/1.0757).

**By-hand guess, written before any code.** (a) MUT1's 11 / 4 / 2 / 0 is real and is reproduced.
(b) A 2-D screen can move G10c at one like-for-like key but not both, because the four SPARC CI
words and the rms word need SPARC law-on while the 105 line needs the HUDs law-off, and the
per-object key distributions overlap (q_cos separation 0.45 dex, within-sample spread ~1 dex);
my own pre-freeze probe (disclosed: a hard q_cos cut reads line105 + all + faint + gasrich PASS
and rms 0.2225 FAIL). (c) A derived chameleon/symmetron Yukawa can move **either** G11a's
0.5-1.1 Mpc group **or** G13a's 2-3 Mpc outer bin relative to the other, but the sign G11a needs
at 1.3-2.7 Mpc (a dip; the committed model over-predicts there by 0.32 dex) is opposite to the
sign G13a needs at 2-3 Mpc (a bump; the data exceed the model, Z +4.41), so no single derived
profile passes both. (d) The best card is therefore **11 / 4 / 2 / 0** on each footing, with
G0b, G10c, G11a and G13a the four fails; no member reaches PASS (15 / 0 / 2 / 0). If a charge
profile does pass both, the card is 13 / 2 / 2 / 0 and the binding gates are G0b and G10c.

## 1. The genome (frozen)

A member is one value on every block; `na` where a block does not apply.

**A. Carrier block.** `carrier` in {K, D, Q, A, N, NL, X}: K = k-essence (metric + scalar),
D = disformal (metric + scalar + vector), Q = khronon-QUMOND (one clock tau; ASG1's carrier),
A = AeST (khronon + scalar), N = nonlocal QUMOND, NL = nonlocal completion, X = a new auxiliary
(a second scalar chi with a derivative coupling to the tidal tensor, `chi T_ab T^ab`), with
ASG1's extension axis for K and D and ASG1's (c13, c14) for Q and A, and the matter sign s.
Only Q has a committed card; a carrier without one reads NOT GRADED on the rows ASG1 does not
grade, and is printed beside.

**B. Kinetic and potential block.** `kin` = the law's own F (the only survivor of ASG1's (i) at
the 1e-3 line), or a PySR-proposed F(X) of the form F = X + c1 X^2 + c2 X^3 with **at most two
fitted constants**, accepted only if |g/g_law - 1| <= 1e-3 on ASG1's Plummer set on both
footings. `pot` = V(phi) for the carrier's scalar: none, m2 phi^2/2, or a quartic
m2 phi^2/2 + lam phi^4/4, **at most two fitted constants**, with V >= 0 and V'' >= 0 wherever
the carrier's health test reads it.

**C. Screen block.** Either one screen S, or a field switch (g*, S_hi, S_lo). Each screen is a
product of one or two factors. A **1-D factor** is (key, shape, constants) with MUT1's keys
(B, Tf, Rho, Gf, V) and MUT1's shapes (step, erf, pow, cedge, dpl, logramp, gk, cbox); a
**2-D factor** is (family, vkey, constants) with TWOKEY's families (prod, tiltband, qnotch,
qedge, ridge2d, qband, uband, pysr2d) on u = log10 T and v = log10 q, where
`vkey` in {qcos, qext}: qcos = g_self / a0, qext = g_self / g_ext with g_ext = 0.015 a0
(the committed BPL1 convention). T is the committed tidal invariant
T = 2 G M(<r) / r^3 + T_host (T_host = 9.078628914e-30 s^-2) wherever the committed harness
uses it; the screen's own covariant writing is S(T, q) multiplying the law sector.
Constant ranges: L 0.1 kAU-272.63 pc; T* 1e-35-1e-21 s^-2; g* 1e-12-1e-9 m s^-2;
m, m1, m2 in [0.2, 12]; w in [0.05, 6]; b in [1, 1e3]; x0 in [1e-3, 0.9]; 2-D centres
u0 in [-35, -20], v0 in [-4, 0], widths in [0.05, 3] dex; tilts b in [-2, 2].
**At most four fitted constants per screen.**

**D. Charge block.** `charge` in {one_modulus, two_fluid, second_scalar, topological,
nonminimal, gauss_bonnet, nonlocal, chameleon, symmetron}, where the last two are a second
scalar chi with V(chi) = mu^2/2 (chi - chi0)^2 + lam/4 chi^4 (chameleon) or
-mu^2/2 chi^2 + lam/4 chi^4 (symmetron), a conformal coupling beta chi T (chameleon) or
beta chi^2 T (symmetron), and **at most two fitted constants beyond (beta, mu)**.
`profile` in {none, comp, env, yukawa, thinshell}:
- comp: MASTER_CHARGE's compensated PL/GA/BS profiles, exact neutrality per object;
- env: the same families as an uncompensated positive lobe (support r <= 1 Mpc);
- yukawa: the **derived** static solution of the chameleon/symmetron: the ESD is the Abel
  projection of the fifth-force enclosed mass M_eff(<r) = 2 beta^2 sum_i (1 + m r_i) e^{-m r_i}
  Delta M_b,i (the m -> 0 limit is 2 beta^2 M_b), on the committed cluster/lens stacks;
- thinshell: the same with a per-object thin-shell factor eps(M) = min(1, (M_S/M)^(1/3)) for a
  screening mass M_S, i.e. the field is unscreened only outside the body's thin shell.

**E. Matter block.** Conformal coupling e^{2 beta phi} g (beta_f = 1 for the carrier's own
scalar) and disformal coefficient 0 or 1e-6; the sign s in {+1, -1}.

**F. Constants.** Forced: G, c, H0, a0 = c H0/5.79, T_host, r_M = sqrt(G M/a0). Fitted:
form B's own (kappa = 1/2, 5.41, L* = 25 pc) plus every continuous constant of the member's
kinetic, potential, screen and charge blocks. N_fit counts all of them; a member with N_fit > 8
is not generated.

## 2. The funnel (ordered; a member stops at the first filter it fails)

**(i) Static weak-field law.** ASG1's Plummer set (M_b 1e7-1e11 Msun, 40 radii 0.3-100 kpc,
no external field), |g/g_law - 1| <= 1e-3 at every point, both footings; the member's screen
multiplies the phantom as MUT1's `law_dev` does; the kinetic function must be the law's own F or
a PySR F that passes this line.

**(ii) Health.** H1 no ghost, H2 no gradient instability, H3 bounded below. Carrier part from
ASG1's committed logic. A screen with a **T axis** (Tf, or a 2-D family whose shape depends on
u) in carrier Q is a GHOST (NOGO2 theorem 1, GMA1) -> G8 FAILS; in K/D/A/N it is NOT GRADED
(the jet engine is run where MUT1's code runs it). A screen with only value axes (qcos, qext,
B) is healthy iff 0 <= S <= 1 and the Q kinetic matrix 2 I + S Hess W_Q is positive on
y in [1e-6, 1e8]. A chameleon/symmetron is healthy iff m^2 >= 0 and lam >= 0. A field switch
must loosen as the field rises.

**(iii) GW speed.** |c_T/c - 1| <= 1e-15 (ASG1's line).

**(iv) CMB / G7 lines.** G14: the share 5.41 at recombination PASSES for one_modulus,
two_fluid, topological, chameleon, symmetron; FAILS for second_scalar and hat; NOT GRADED for
env, nonminimal, gauss_bonnet. G7: FAILS for second_scalar (100 % CDM); PASSES for every field
sector (cold dark energy, never a particle).

**(v) The gate card, 17 rows, every row from a committed grader.**

| row | grader |
|---|---|
| G0 | G0a: carrier covariance (Q with a value/body-keyed screen PASSES; a T-axis screen in Q is a derivative coupling and reads NOT GRADED unless the covariant writing is on record; N/NL FAIL). G0b: FAILS for every charge sector that imposes or selects the share with a fitted constant; PASSES only for X none/action. G0 = worst. |
| G1 | CW1's Solver with the member's S at every node (MUT1's `sun_grade`); for a T-axis screen add RGT1's l=2 S' kernel (MUT1's `tf_sprime`); Q2 = q 1.5 a0/r_M <= 5.2e-27 s^-2. A chameleon/symmetron: the Solar-System fifth force must be thin-shell suppressed; the imposed condition is eps_SS <= 1.15e-5/beta^2, and G1 PASSES only if the derived eps(M_Sun) meets it. |
| G2 | MUT1's `g2_grade`: the seven DR4 bins chi2 <= 14.067 on both footings, AND the pooled gamma on TWR1's 4 PQ populations in Arm A's band, AND on TWR1's 16 EXT populations in the band. The Arm **carrier row** (RGT1's local S' push, 0.9000 floor at every T*) is printed beside; a T-axis screen carries it and cannot pass G2 if the carrier row is 0.9000, a value/body-keyed screen has no field-derivative carrier row. |
| G3 | the planet anomalies (Earth 8.6e-15, Mars 1.40e-15, Saturn 6.9e-15 m s^-2) and the Newtonian-limit extra field <= 2.3e-5 of g_N at 1 AU. |
| G4 | (iii). |
| G5 | ASG1's per-carrier word. |
| G6 | Pal 4: central PASSES iff max S <= 0.02 over D10's L*_95 band; corner PASSES iff min S >= 0.98; the word is PASSES if either holds, FAILS otherwise. |
| G7 | (iv). |
| G8 | (ii)'s word: PASSES only if H1-H3 computed or recorded; a T axis FAILS; provisional -> NOT GRADED. |
| G9 | ASG1's per-carrier word. |
| G10 | G10a: SPARC (the G10c harness's SPARC rows, the law's rms <= 0.0344 and median in [-0.034, 0.031]) where the screen can be keyed on SPARC; otherwise ASG1's carrier word. G10c: **BPL1's L1 AND L2 like-for-like keys**, both required, with the point-mass tide at the graded radius (T = 2 g_self R^2/R_L^3 + T_host for a T axis; qcos_L = g_self (R/R_L)^2/a0 for a value axis) and the five committed words (105 line -0.10 at z >= -tol, the four SPARC CI bands, rms <= 0.0344). SMR1's route P key (HUDs 3 R_HI, SPARC 0.923 R_HI) is printed **information only**, labelled ARTEFACT if it is the only pass (BPL1/MECH_AUDIT rule). G10 = worst. |
| G11 | G11a B1 (FBR1 A2's neighbour counts; all five groups |Z| <= 2 and chi2 p >= 0.01) is the word; B2 (ISO1's counts) is printed beside. For a derived charge profile the ESD is added to the record baseline exactly as MASTER_CHARGE's stack does. |
| G12 | the screen length where S reaches 0.99 <= 272.63 pc (body/value keys), or the committed MW midplane S (T keys); a key with no committed MW value reads NOT GRADED. |
| G13 | G13a ZN4 G-OUT-M3 **and G-MID-T3** on both h cells, |Z| <= 2; the RAW13b raw eRASS1 calibration (PRIMARY Z +1.79/+1.59 at f* 0.034, under the line but FRAGILE, and NOT EVALUABLE by its frozen word) is printed beside and never counted as a PASS. |
| G14 | (iv). |
| G15 | NOT DECIDED (data label). |
| G16 | NOT DECIDED if every screen length <= 272.63 pc, else NOT GRADED. |

A parent row FAILS if any sub-row FAILS. Tally = (PASSES, FAILS, NOT DECIDED, NOT GRADED).

## 3. Tolerance ladder (diagnostic only)

For every carded member and every measured continuous line (bins chi2 14.067; Arm/S4/EXT band
half-widths; G10c CI bands and rms 0.0344 and the 105 z line; G11a |Z| 2; G13a |Z| 2), print the
tally the member WOULD read at 1.5x, 2x, 3x. **Bounds (G1, G3, G5, G9, G12) are never loosened;
words (G6, G7, G8, G0, G14) do not scan.** PASS words are given ONLY at the frozen lines; a
loosened tally is printed as "at 2x: ..." and is never a word.

## 4. The search

- **Seeds:** form B; MUT1's best (the checkpoint's canonical run-1 member); MUT1's smoke member
  (the erf length at 11.74 kAU with a switch); ASG1's tying members; TSS1's template (T* 4.22e-26,
  n 0.7); TWR1's best two-length step; MASTER_SCREEN's best band; MASTER_CHARGE's best feasible
  compensated profile; SMR1's route-P q table as a key; TWOKEY's best 2-D qnotch; plus random
  members.
- **Operators:** point mutation, constant perturbation (log-normal 0.3 dex on scales, 0.15 dex on
  exponents/widths), crossover over the blocks, term insertion/deletion, and a **PySR proposal**
  step: a short PySR run over the action's invariant terms (u = log T, v = log q, x = log r,
  y = log M) proposes 1-D and 2-D shapes with <= 4 constants, which are inserted as new shape
  families and then re-graded exactly.
- **Fitness:** lexicographic (PASSES, -FAILS, -NOT GRADED) of the card; a member stopped at a
  filter scores below every carded member, ordered by the filter reached; then minus the summed
  log-distance over the failing continuous lines; ties broken by fewer fitted constants.
- **Budget:** per footing, 3 independent runs, population 100, 30 generations, elitism 8,
  wall guard 90 min per footing; 8 multiprocessing workers (`nice -n 17`, OMP_NUM_THREADS=1).
  Memoised by genome; distinct members counted.
- **Mutated-null population:** as many distinct members as the evolved runs evaluated, drawn
  from the same genome distribution with random constants and no selection; the tally histogram
  and the surplus at every tally >= form B's are reported.
- **Pareto front:** over (tally, chi2, N_fit, health), the non-dominated members are written to
  `pareto.json` and the best action per tolerance is reported.

## 5. Words (per footing, never pooled)

- **BEATS FORM B:** some member reads PASSES >= 11 with FAILS <= 5 and NOT GRADED = 0 at the
  frozen lines. Printed beside: "(carried)" if any PASSES row is carried, and the member's origin.
- **PASS:** some member reads **15 / 0 / 2 / 0** (every gradable gate) at the frozen lines.
- **CANDIDATE (TOL):** some member reads 15 / 0 / 2 / 0 only at a loosened 2x or 3x ladder; never
  a PASS word, always printed with the tolerance.
- **NO MEMBER BEATS FORM B:** otherwise.
The lane also reports the **no-go over the grammar**: for every axis value, the number of genomes
and the best 1-, 1.5-, 2- and 3-sigma tallies, and the structural counts (G2 & G6 & G8;
G10c at L1 & L2; G11a & G13a). The **first kill** is the cheapest committed measurement that
would falsify the best member's new content.

## 6. Controls (all must pass, else the lane word is NOT EVALUABLE)

- **K0:** form B reads 10 / 5 / 2 / 0 on both footings; the MUT1 winning member reads 11 / 4 / 2
  / 0 on both (the checkpoint's member, re-graded here); planted AQUAL reads G1, G3, G5, G14
  FAILS and G4 PASSES.
- **K0-graders:** the bins controls (A4 8.186896 / 9.1168, bare 48.831 / 84.536, all screened
  27.672), S4 (1.146875 / 1.206875; all screened 0.9925 / 1.013125), EXT all screened
  0.99640625, the Solver (plain 6.063 / 6.601 x Park; sfun step = rscr step), G13a at A = 0
  (+4.408 / +4.074), G11a B1 chi2 (319.0077 / 316.8996), and the G10c key control (HUD 1.673 /
  SPARC-faint 2.588 at L1; 0.158 / 0.218 at L2).
- **K1:** a hidden member (a value-keyed 2-D screen) defines a synthetic target vector of its own
  G1, bins and Pal 4 numbers; the same GA must recover within 2 % of every target number in one
  run.
- **K-MUTATE:** the member's a0 x 10 while the graders keep the record's a0 must change the card.
- **K-TWOKEY honesty:** TWOKEY's best 2-D object is re-graded at L1/L2 with (a) its own
  `T_L = 2 g_self/R_L` and (b) the correct point-mass tide `2 g_self R^2/R_L^3` (and with
  T_host). The pair of readings is printed; the difference is the honesty test the brief asks
  for. Its L2 5/5 is labelled ARTEFACT if it does not survive (b).
- **Lean:** `MUT2.lean` certifies the best tally arithmetic and the word; `MUT2_MUTATE.lean`
  (a member planted at 15 / 0 / 2 / 0) must fail.

## 7. Compute and rules

8 workers, `nice -n 17`, `caffeinate -i`, OMP_NUM_THREADS=1; checkpoint per generation; the
watchdog pauses below 15 GB free disk or 20 % free memory (the shared-Mac lines of MUT1 D2/D3);
no large outputs committed. Adopts nothing; changes no gate word; footings never pooled;
kappa = 1/2 and 5.41 FITTED; no network; no fabricated number; every number in the report is
written by a script in this folder or read from a committed file, and the parent re-runs every
script.
