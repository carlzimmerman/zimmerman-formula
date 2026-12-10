# CHQ1 result: X, the charge field's quantum, one unit per baryon

**Verdict. X does not get form B through all its gates.**
- **Q1: NO.** Nothing in the frozen alphabet forces m_X. A dark SU(N <= 5) whose coupling equals QCD's at the GUT or
  Planck scale can make a GeV-scale particle, but it cannot make 5.41.
  - 0 of 192 confinement members and 0 of 14 mirror/twin members land within Planck's 1 sigma.
  - The alphabet's predictions span 37 decades, and the null expects 0.05 hits.
  - Each member's own theory error is 78 x the window (median), so a landing could not be told from chance anyway.
- **Q2: CLUMPS.** A 5 GeV boson cannot be a coherent field inside galaxies.
  - Its occupation number at galaxy densities is ~1e-30.
  - The heaviest boson that could condense there is 40-290 eV.
  - It is collisionless (sigma/m ~ 9e-4 cm^2/g), so it builds its own halos. Those halos double-count with the law:
    G10a FAILS on both footings.
- **Q3: form B + X does not beat form B.**
  - As written it reads 8/4/2 with 3 NOT GRADED, a TRADE against form B's 10/5/2: it loses G7 and puts G12 at risk.
  - With G12 failing, as the Milky Way's X halo implies, it can at best TIE, and only if X's halos also fix both
    G11a and G13a. That is the one line still open, and it belongs to JLS1's (e2) family.
- **5.41 is renamed, not derived.** m_X = 5.0732 GeV (5.0332 on Planck's share) is now FITTED in place of the share,
  exactly as wave 8 found.

Adopts nothing. Changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings never pooled. No network.
Criteria: local 49975d1d0f, committed alone before any code or number. Departures D1-D11 are in `DEPARTURES.md`;
none changes a word.

## Q1: can m_X be forced? NO

**Targets.**
- Record share: R_rec = 5.40698, so m_X = 5.0732 GeV at c_T = 1.
- Planck: R_P = 5.3643 +- 0.0646, so m_X = 5.0332 GeV. The window is +-0.0052 dex.

**Transfer ratios.** They come from an exact SM + X chemical-equilibrium solver.
- c_T = 11/14 for both X <-> udd and X <-> LH, so m_X would have to be 6.406 GeV.
- The Lorentz-correct two-unit operators (D5) give c_T = 11/7, so m_X would have to be 3.203 GeV.
- The candidate's "one unit per baryon" (c_T = 1) is an input. Equilibrium does not give it.

**Confinement alphabet** (`chq1_q1.out`).
- QCD calibration at 1 loop: Lambda^(3) = 142.5 MeV, C_p = 6.584.
- 192 members: N_D 2-5, n_f 1-6, M_U at GUT, reduced Planck and Planck (SM coupling), GUT with the unified coupling,
  and c_T in {1, 11/14}.
  - log10 R spans -23.3 to +13.6. 0 members land.
  - Nearest: SU(3) with n_f = 5 at the GUT scale, R = 8.09 (m_X = 9.66 GeV), 0.41 off in ln R.
  - The only genuinely confined spin-0 baryon is N_D = 4 (D8). Its nearest member is m_X ~ 4e5 GeV, five decades off.
- Null N1 (log-uniform over the members' span, 1e5 draws): mean 0.054 hits. With 0 hits there is no excess to test.
- Secondary, with each member's theory error (alpha_s +- 0.0009 and 2-loop minus 1-loop) added in quadrature:
  3 landers against a null mean of 3.9 (p = 0.75). All three carry errors of a factor ~2.2.
- Two-unit operators (D5): 0 of 96 land.

**Mirror / twin** (r = v'/v from 1 to 10).
- m_p'/m_p rises only from 1.00 to 2.07 across that range.
- Reaching 5.36 at c_T = 1 would need v'/v = 62, a fitted number.
- 0 of 14 members land. The twin baryon is also a fermion, not the spin-0 X.

**Why the word is NO, in one line.** Confinement ties m_X to Lambda_QCD's order of magnitude, a GeV-scale particle,
but Lambda_D is exponential in alpha^-1 / b_0. The precise ratio therefore needs the precise gauge content, matching
and thresholds, and every discrete choice moves R by factors, not percent.

## Q2: does X stay smooth inside galaxies? CLUMPS

Numbers are in `chq1_q2.out`. Density rows are 0.01 and 0.1 Msun/pc^3; velocity rows are 30, 100 and 200 km/s.
- The de Broglie wavelength is 4e-13 to 2e-12 m. The occupation n lambda^3 is 4e-33 to 1e-29.
- The largest boson mass that condenses at those rows is 40-290 eV, 2e7 to 1e8 times below m_X.
- The primordial fine-grained occupation is 1e-13 to 3e-9. Coarse-graining only lowers it.
- The quantum Jeans length is ~1e4 m.
- Self-interaction: sigma/m = 9e-4 cm^2/g, about three decades below the halo-shape line, so X is collisionless.
- **0 of 6 rows are field-like.** X cannot be rule 6's "law's own halo". It makes halos of its own.

**G10a with X halos.** The grader is QX8's loader with KLP2's statistic and line, refitting Upsilon on the grid.
Each galaxy gets an X halo of M_X200 = 5.41 x M_b, the floor.

| reading | canonical rms / mean | alt rms / mean | word |
|---|---|---|---|
| K0, no X (exact field) | 0.0560 / +0.001 | 0.0558 / -0.002 | PASSES (record 0.0563 / 0.0558; D6) |
| NFW, the law sources on all mass | 0.1133 / -0.048 | 0.1288 / -0.060 | **FAILS** |
| NFW, X outside the law | 0.0683 / -0.017 | 0.0764 / -0.024 | FAILS |
| uniform to r_200 (floor, D7) | 0.0589 / -0.001 | 0.0602 / -0.005 | PASSES |

- Line: 0.0660 / 0.0658.
- With X added, Upsilon is pushed to the grid floor (0.30) in 115 of 175 galaxies on canonical and 124 on alt. Even
  with the baryons shrunk that far, the curves are overshot.
- MUTATE (M_X x 10): NFW rms 0.257 / 0.275. The floor cannot move (D7).
- The uniform floor passes only because it keeps X at 200 rho_c, which is the opposite of clumping.

**G10c with X.** The HUD median moves from -0.507 to -0.758 on canonical and from -0.545 to -0.794 on alt. X adds
mass, so it makes the shortfall worse.

## Q3: the card for form B + X

Full card: `chq1_card.out`. The two footings give the same words.

| gate | form B | form B + X | note |
|---|---|---|---|
| G0 (G0b) | FAILS | FAILS | Q1 NO: the share is renamed to m_X FITTED |
| G7 as written | PASSES | **FAILS** | Q2 CLUMPS: X is a particle on galaxy scales. The neutral tally drops the row. |
| G10 (G10c) | FAILS | FAILS | worse by 0.25 dex; G10a also FAILS with X halos |
| G11 (G11a), G13 (G13a) | FAILS | NOT GRADED | X moves the cold share into collisionless halos (JLS1 (e2) family; not rerun) |
| G12 | PASSES | NOT GRADED | the Milky Way's X halo adds Newtonian 96 / 114 km/s at 8 / 20 kpc, before the boost |
| G1-G6, G8, G9, G14-G16 | as form B | carried | X has 2e-13 Msun inside 50 AU |

**Tallies.**
- Letter tally: 8/4/2 + 3 NOT GRADED vs 10/5/2, a TRADE. Neutral tally: 8/1/1 + 3 NOT GRADED vs 9/3/1, a TRADE.
- With G12 FAILS (expected):
  - the letter tally TIES form B only if X's halos fix both G11a and G13a, and is otherwise DOES NOT BEAT;
  - the neutral tally BEATS only in that same case.

**Side numbers** (information, not gates).
- N_eff from a sealed dark sector: 0.03-0.06 for the khronon quantum alone, and 0.12-0.24 if the symmetric X entropy
  ends up there.
- Annihilation through gravity alone gives sigma v ~ 1e-92 cm^3/s, 2e66 times too small. The symmetric part therefore
  needs a dark force: dark gluons on the confinement route, which then leave stable glueballs or dark pions.
- Direct detection: the Higgs portal lambda |H|^2|X|^2 is allowed by every symmetry of X and must be small. It is
  regenerated at two loops by the transfer operator, giving sigma_SI ~ 4e-49 cm^2 at that size. The 5 GeV bound is a
  literature lookup, listed in DEPARTURES for Carl's GO.
- Collider bounds on the transfer operator are listed in the same place.

## Controls

- **K0:** zero X clustering returns form B's card. G10a reproduces SOC1 exactly and the record within 0.0003 (D6).
- **K1a:** an exact mirror gives 1 to 1e-12.
- **K1b:** a planted SU(4) model with n_f = 2, the GUT scale and c = 2 matches its closed form to 1e-10.
- **K1c:** the solver returns B/(B-L) = 28/79.
- **K2:** the nulls above.
- **MUTATE:** alpha_s x 1.1 moves Lambda^(3) from 142 to 244 MeV, and Q1 stays NO. M_X x 10 moves G10a's rms to
  0.26-0.27.
- **Lean:**
  - `CHQ1.lean` (exit 0) checks the tallies, the equilibrium algebra (sphaleron, hypercharge, 28/79, 11/14) and the
    m_X arithmetic (5.0732 <= m_X < 5.0733; Planck 5.0331 to 5.0332; 6.4058 at c_T = 11/14).
  - `CHQ1_MUTATE.lean` flips one word and fails (exit 1), as it must.
- **Compute:** seconds of CPU, peak RSS 0.09 GB. The disk guard was never triggered.

## What would change this

- **For Q1:** a structure that fixes both the gauge content and the threshold scheme of a dark sector to ~1 %, or a
  route that does not run through exponential dimensional transmutation. None is in the alphabet.
- **For Q2:** an X light enough to condense (<~ 100 eV). That breaks one-per-baryon, because m_X = 5.41 m_p is then
  impossible, so it is a different candidate.
- **For Q3:** JLS1's grade of the collisionless layout on G11a and G13a. The card ties only if both pass while G10a
  fails, which leaves G10 FAILS as it is.
