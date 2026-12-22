# NWT14 CANDIDATES. Written before any number of this lane

Criteria `../FROZEN_CRITERIA_NWT8_17.md` (row NWT14, sections 2 and 3) and `../AMENDMENT_NWT8_17_A1.md` (binding). Question: is there ANY
non-negative cold mass profile, free in radius and in baryon mass, that passes G10a (rms <= 0.0660), G11a (KRR B2_ISO1, chi2 <= 73.68) and
G13a (|Z| <= 2 in both h cells at f* 0.034) at once? Information only. Adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings (canonical 9.3603e-11, alt 1.1312e-10 m/s^2) never pooled. Cold = cold dark energy, a gravitating field component.

**Record check (the exact question is not answered).** Nearest: G11R1 (one profile per M_b, on top of form B's layout: best 98.7 / 95.1,
none exists); FXG11 arm (a) and its D1 (form B's layout moved inward plus infall; a free profile per lens bin reaches 59 / 57 with about one
region's mass beyond turnaround, 99 / 97 with the point-seed infall); NWT4 (balls and cores). None has the bare law plus a cold profile free
in mass, readings A and B apart, or a dual certificate. NWT7's folder is not read.

**Not blind.** Known: those numbers; law alone 127.03 / 95.08 in G11a, 0.0541 / 0.0537 in G10a, +4.76, +4.26 / +3.99, +3.51 in G13a; dust
1831.8 / 2514.5 (A) and 130.7 / 149.1 (B); reading A ball30 passes G13a on both footings. No script of this lane exists yet.
Guess: amount free, B passes near 60. With nothing beyond the fair-share radius, both readings fail. A is the harder one.

## 1. The two readings

F(M, r) = M/2 + sqrt(M^2/4 + M a0 r^2/G), the enclosed mass that the law's field shows.
- **A**: M_eff = F(M_b + M_c(<r), r).   **B**: M_eff = F(M_b, r) + M_c(<r).
- D(r) = M_eff - F(M_b, r) is what the cold adds. In B, D = M_c. In A, D is also >= 0 and never falls with r (dF/dr at fixed M grows with M;
  Lean). So every A profile is a member of B's amount-free class, and a lower bound for that class holds for A.

## 2. The class

Every baryon mass the harness calls (lens masses on its 0.05 dex grid, neighbour masses, host masses) has its own profile. Every radius of the
harness's own 3000-point grid (1e-6 to 100 Mpc) is a shell with mass >= 0. Lenses of one mass in two bins share one profile. Neighbours inside
the lens's r_ta stay points, as the harness has them. This is the widest class the harness can see: any smooth profile is inside it.

| set | rule | use |
|---|---|---|
| P0 | M_c <= 5.41 M_b inside r_ta, nothing beyond | strict: the component is only the region's own share |
| **P1** | M_c <= 5.41 M_b inside r_ta, free beyond | **primary, by the letter of the task** |
| PF | amount free | information |

r_ta is the harness's own (its layout nodes, z 0.3); NWT4's z = 0 formula is a sensitivity run. Also reported: the least excess beyond r_ta that
reaches the line, as a multiple of 6.41 M_b.

## 3. Method

1. **Response.** The harness is linear in enclosed mass. Its matrix is built once from its own grids and checked against the harness itself on
   the law, on DCS1's dust and on random step profiles (rel 1e-8), then cached.
2. **Best value.** min chi2 = min |w - m|^2 in whitened data space (48 points), m over the class: a convex quadratic programme, solved by
   non-negative least squares with column generation over every shell and mass.
3. **Certificate.** For any vector y: chi2 >= 2 y.w - |y|^2 - 2 h(y), h(y) = the largest y.m in the class. h is computed over ALL shells and
   masses, not the ones the solver used. NONE needs this bound above 73.68. A failed search is never NONE.
4. **Reading A.** Bound: D non-decreasing, and with a cap D(r) <= F(6.41 M_b, r) - F(M_b, r) inside r_ta. Upper value: descent on the true,
   non-linear problem. If the bound is under the line and the search does not get under it, the word is NOT EVALUABLE.
5. **G10a and G13a.** A PROFILE EXISTS needs one profile through all three graders. First try: no cold inside 0.11 Mpc for galaxies, so SPARC
   sees the law alone. Clusters (M_b above 1e13) may have their own cold amount, because the mass dependence is free; it is run in the real grader.
6. **Where the misfit sits.** Per bin, per radius group, and the harness's own five group levels (|Z| <= 2, printed, not in the word).
7. **Scatter floor.** (i) any non-negative total mass per lens bin, no law at all; (ii) the same, smooth: M piecewise linear in ln r with nodes
   every 0.3 dex; (iii) law plus cold smooth in both: M_c/M_b = f(r/r_ta, lg M_b), hats every 0.3 dex in radius and 0.5 dex in mass;
   (iv) one f(r/r_ta) for all masses.

## 4. Words, per reading and footing

| word | needs |
|---|---|
| PROFILE EXISTS | a P1 profile that passes G10a, G11a and G13a through the real graders. If P0 is certified empty, the word carries "only with excess beyond the fair-share radius" |
| NONE EXISTS | the certified P1 bound above 73.68 (G11a alone is enough), or the same for another row |
| NOT EVALUABLE | neither |

P0 gets its own line with the same three words. A found profile is a FITTED target, not a theory.

## 5. Controls and MUTATE

- K0: form B 199.1118 / 195.8267, law 127.03 / 95.08, dust A 1831.81 / 2514.45, B 130.7 / 149.1 through the matrix.
- Plant: data replaced by law + a known allowed profile must give chi2 below 1e-3.
- The final profiles are re-run through the harness itself, not the matrix.
- MUTATE: the G11a data vector is halved (the law then overshoots and cold only adds). The word must change and the script exits 1. If the main
  word is already NONE, the MUTATE uses the plant instead.
- Lean: the duality bound, the monotonicity of section 1, and the numbers' comparison with the line; the twin must fail.
