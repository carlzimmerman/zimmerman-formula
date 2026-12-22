# HSX4 CANDIDATES (route K of Q2): can the external-field key X be derived from fields already in the action?

Written and committed alone, before any HSX4 script or number. Binds this lane together with `../FROZEN_CRITERIA.md`.
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. Model A's lengths and switch are
FITTED or CHOSEN as SHO31 counts them. Footings (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2) are never pooled.
No dark-matter particle; a field whose quanta have a mass is flagged for Carl's ruling.

**Not blind.** Read before this file: the HSX frozen criteria; SHO25 (RESULT, DEPARTURES, CANDIDATES_R2, sho25.py, sho25.out),
SHO30 RESULT, SHO31 (RESULT, LEAD_NOTE_field), SFR1 RESULT, C5_health README. While reading, rough hand estimates were made
(no script run). They are written here as expectations so they can be checked, not as results:
(e1) the clock's acceleration reads the total field, so Pal 4's key is about 0.2 (in a0) where the Newtonian key read 0.03,
while the Sun's is about 1.9; the window for X_c narrows; (e2) a key not smoothed sees the Sun's own field, which cancels the
external field at a saddle about 6-7 kAU from the Sun; only there does the switch slope differ from zero; (e3) a Yukawa key
(massive field, low-pass on the potential) leaves a cusp, but at 1/m ~ kpc the Sun's own contribution is ~1e-19 m/s^2;
(e4) a disformal factor along the clock does not change the metric on the clock's leaves, so it cannot change the filter's
length; (e5) for a key with no smoothing, its own second variation enters the khronon's kinetic form at all k while the filter
term falls as F^2, so any negative part gives a ghost at short waves.

## 1. Model A as the reference (SHO25)

L = rho(v^2/2 - Phi) - (1/8 pi G)[2 grad Phi . grad phi - |grad phi|^2 - a0^2 Q(|grad K phi|^2/a0^2)],
K = exp(1/2 d_i l^2(X) d_i), l^2 = l_lo^2 + (l_hi^2 - l_lo^2) exp(-(X/X_c)^2), X = |grad phi_N|/a0 smoothed over 1 kpc (L_c).
l_lo 6.978 / 7.234 kAU, l_hi 30 pc, X_c 0.12. Fitted/chosen count per footing (SHO31): l_lo, l_hi, X_c, L_c = four.
Static: phi = phi_N; Phi = phi_N + Phi_ph with lap Phi_ph = K div[(nu - 1) grad K phi_N].
Khronon lift (SFR1, SHO30): the khronon chi plays phi; the clock's acceleration A = grad ln N, so in the static weak limit
c^2 A = grad Phi, the TOTAL field (Newtonian plus phantom). This identification is a premise of every K-a candidate.

## 2. Candidates (each ends in a route word and says DERIVED or not)

| id | key | added numbers | notes |
|---|---|---|---|
| C0 (control) | X = \|grad phi_N\|/a0 at the point, no smoothing | none (drops L_c) | frozen control: must bring back A2's extra pull |
| K-a0 | X = \|A\| c^2/a0 at the point (clock acceleration, raw) | none | sees the Sun's own field and Pal 4's own field |
| K-a1 | X = \|grad K[l(X)] Phi\|/a0: the clock's acceleration smoothed by the filter's own operator, solved self-consistently | none | implicit: uniqueness to be checked |
| K-a2 | X = \|grad K[l_hi] Phi\|/a0: smoothed by the filter at its long length | none (l_hi is model A's) | explicit, unique |
| K-b | matter metric g~ = g + B(.) u u, u the unit clock | B's form | asked to produce a length switch |
| K-c | X = \|grad psi\|/a0, psi a massive auxiliary: (lap - m^2) psi = -m^2 phi_N, coupled with strength eps^2 | m (replaces L_c), eps | SHO25's untried A5; quanta flagged if psi propagates |

Others may be added; every candidate tried is counted, failures included.

## 3. What is computed for each (order of work)

1. **Key values** at the Sun (min and max over r <= 3 l_lo; saddle present or not), at the binaries (1 and 2.5 Msun pairs),
   at Pal 4 (P4R1's E_lo / E_mid / E_hi fields, with and without Pal 4's own field smoothed as the key smooths it), on the web
   (0.010 / 0.008 a0), at the gate's field 1.778e-10, at 1.90e-10 and at 2.32e-10 m/s^2; both footings.
2. **X_c rule, fixed now.** As SHO25: hi = X_Sun,min / sqrt(ln((l_hi/l_lo)^2 / 2e-3)) (length at the Sun moves < 0.1 per cent),
   lo = X_Pal4,max / sqrt(-ln 0.9) (switch at least 90 per cent open at Pal 4, worst P4R1 cell). If lo <= hi, X_c = sqrt(lo hi).
   If lo > hi (window empty), X_c = hi and l_hi is refitted so that the length in the worst P4R1 cell is 30 pc; this refit is
   counted FITTED. Either way G6 is rerun with P4R1's likelihood at each cell's own length (SHO25's machinery, copied),
   bracketed by the key at Pal 4's centre and at its largest value inside 2 half-light radii.
3. **Static lines.** G1 (Q2 <= 5.2e-27 s^-2 at 1.778e-10) and G3 (Saturn 6.9e-15, Mars 1.4e-15, Earth 8.6e-15 m/s^2) with the
   key's leakage into the length included (SHO25's solver, copied); G2 as the shift of the boost per pair from the key
   (line < 1e-3, SHO25's test; the record's pooled values then carry); G6 as above; G10a carried if the length in galaxies
   stays <= 100 pc (SHO25's scan), otherwise recomputed.
4. **A2's mechanism, the key's own variation as a source.** s(x) = dS_filter/dl^2(x) = (1/2) Int_0^1 dt grad(e^{tL} rho^)
   . grad(e^{(1-t)L} phi_N), rho^ = (1/4 pi G) div[(nu - 1) grad K phi_N], on a 3D FFT grid for the Sun in its field.
   **Code control:** Int s l^2 d^3x must equal SHO25's dE*/d ln l^2 (-7.095e3 / -8.357e3 J/kg per solar mass) within 5 per cent.
   Extra source V = s (dl^2/dX) dX/d(grad Phi); extra potential lap dPhi = 4 pi G div V; Q2 and planet pulls at the Sun from
   it, against the Cassini/Park line and the planet lines. Where the length changes by more than a factor of two, first-order
   s overstates the response; a saturated form (dl^2/dX replaced by l_lo^4 d(-1/l^2)/dX) is printed beside, and the grade
   uses the saturated form, with both shown.
   **Frozen control:** C0 (no smoothing) must bring back an extra pull. The line used: extra Q2 >= 0.1 x Park or a planet
   pull >= 0.1 of its line in either bracket. If C0 does NOT bring it back, the control fails as framed; that is reported as
   a finding about A2 (its 0.18 pc was the worst case, slope placed at the Sun), not hidden, and the code control above is
   what vouches for the computation.
5. **Health at linear order (frozen H1-H3 and moving bodies).**
   - Degrees of freedom: does the key add a time derivative (new field or new mode)?
   - The key's own second variation on a curved field (SHO30's open item): R = 4 pi G s d^2 l^2/dX^2 / a0^2 (along the field)
     and 4 pi G s (dl^2/dX)/(X a0^2) (across), averaged over the key's own smoothing, on: the Sun in 1.778 / 1.90 / 2.32e-10
     (SFR1's B2), Pal 4 at E_mid, a uniform field, FRW with the web's field. On a uniform background s = 0 and only the
     cross term (first-order s times first-order length) is left; it is derived in Fourier space.
   - Lines: a key read off chi (Newtonian keys): khronon kinetic form w F^2 + R F_S^2 must stay positive at every k
     (F the filter, F_S the key's smoothing); a key read off the lapse (K-a): the acceleration sector 1 + R F_S^2 > 0.
     With F_S = 1, any R < 0 gives a ghost at large k (H1 fails, NO-GO for that key class).
   - SFR1's growth (negative clock charge under the filter) and SHO30's four failures (G10a, G11a, G13a, G14) are re-read:
     the lane says plainly whether a derived key changes any of them.
   - Moving bodies: the shift of the clock-acceleration key for a body at 600 and 3000 km/s with SHO30's lambda, and what it
     does to the length.
   - H3: carried (criterion B) unless the key adds a propagating field.
6. **K-b.** Algebra (sympy + Lean): leaf metric of g + B u u against that of g; the static effect on matter; GW speed.
7. **K-c.** Range of 1/m that keeps the Sun's and Pal 4's own fields out of the key; the extra pull of A2's mechanism with a
   Yukawa kernel; the eps^2 needed for the psi-sector to stay elliptic or ghost-free (R against eps^2), and what eps^2 does to
   Newton's constant between scales; quanta: mass m c^2 = hbar c m.

## 4. Words

Each candidate: HEALTHY (conditions, rows) / NO-GO (class) / CONDITIONAL (one named premise) / NOT EVALUABLE (what is
missing), and DERIVED (no number added beyond model A's l_lo, l_hi, X_c) or NOT DERIVED. The fitted/chosen count is given
against model A's four and form B's three. A key that reproduces model A's static lines but inherits SFR1's growth is at best
CONDITIONAL (premise: SHO30's lambda cure with the cold dark energy carried apart, and its four failed rows stay failed).
Lane word: the best candidate's word.

## 5. Procedure

Scripts `hsx4*.py` with PASS/FAIL checks, output `hsx4*.out`; `MUTATE=1` replaces K-a2's smoothing by none and must change
K-a2's word and exit non-zero. Lean `HSX4.lean` / `HSX4_MUTATE.lean` (every altered statement fails), outputs `compile.txt` /
`compile_MUTATE.txt`. Compute: single processes under nice -n 10, <= 4 GB, <= ~60 min, df -h before > 100 MB of output.
No downloads, no data fetches. RESULT.md and DEPARTURES.md last; commit with explicit paths only.
