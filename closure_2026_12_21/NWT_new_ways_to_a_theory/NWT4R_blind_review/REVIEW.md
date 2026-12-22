CONFIRMED WITH CORRECTIONS

Blind review of NWT4 (result commit d4e7ce1db7). The word FAILS AT stands on both footings. What carries it for the liquid L is the
outer lensing row G11a, not "spreading". For the plain drop V spreading is real. Information only; no gate word moves; kappa = 1/2,
5.41 and L* FITTED; footings never pooled; numbers are canonical / alt.

**How blind.** `BLIND_NOTES.md`, `review_check.py` and its output were written from the criteria and CANDIDATES alone. Their separate
commit failed on a held index.lock, so they are committed together with this file; the order rests on this statement and the file
times. The session's start-up listing had already shown the first line of the result commit (word, 680 / 901, 2.5 / 5.1 per cent,
"30 passes"), so (b) is an independent calculation, not a blind one. `review_check2.py` was written after everything was opened.

## 1. Own derivation against the lane

| question | own | lane |
|---|---|---|
| (a) contact, no surface energy, cold, at rest | P = 0 and eps_B < 0 give mu_B < 0: no coexistence, charge flows from dust to B | the same |
| (a) surface energy s | balance only at R = 2s/dV, unstable; barrier 16 pi s^3/(3 dV^2) protects dust that touches no drop | barrier named as a limit |
| (a) does it spread into thin dust? | V yes (P >= dV > 0 even at rho = 0). L no: P = 0 at its surface, it grows only by what lands on it | both called SPREADS |
| (b) edge cost / dark energy, log M_b 10.75, z 0.3, 1, 2 | 0.025, 0.13, 0.97 / 0.051, 0.27, 2.02 | the same |
| (c) lensing | up; x 2.53 far outside the ball, near 1 inside it | G11a fails at every wall, worse as the ball shrinks |
| (d) crossing of 3, 10, 30, 100, 665 rho_crit0 | z 1.24, 2.35, 3.83, 6.22, 12.57 | 1.2, 2.4, 3.8, 6.2, 12.6 |

(b) uses the record's stored R_3 and CKC1's formula, so it checks the arithmetic, not those two inputs. A different infall (free fall in
the static field of M_b alone) puts R_3 two to three times farther out and the cost 10 to 50 times lower.

## 2. Attempts to break the fail

- **L without contact conversion.** Remove the spreading row altogether (barrier, slow conversion, or a gap in thin dust). L still
  fails G11a at every wall. With the stored values, G13a's window is about 27 to 41 / 18 to 36 rho_crit, and G11a inside it is at least
  999 / 1288 against 199 / 196. chi2 rises at every step of the wall, so no value between grid points helps.
- **Walls below 3.** G11a must fall to 127 / 95 (no share) as the wall goes to zero, so it passes somewhere below 3. G13a is already
  +4.8 / +4.0 there. No rescue, but "whatever the wall density" is not true of G11a alone.
- **The law reads baryons only.** This drops the premise "the law reads all mass". The double count goes and G11a must be redone. This
  is outside NWT4's model; the fail does not cover it.
- **V.** After conversion everywhere, dV is only a shift of the vacuum and V is a plain stiff field, HSX3's closed class. The fail is
  robust, and does not need the contact premise.
- **Arms.** G11a: ball and core are built as described, in physical units, and the law reads the total. G13a: built as described except
  for the share (correction 6). Controls return HSX3's numbers. The uncommitted rerun of G11a on disk differs only in time stamps.

## 3. Corrections

1. **RESULT.md:5, 28, 9-10; nwt4.py:165. "Spreading" for L.** It is earned only under CANDIDATES' own definition (ii), "dust touching B
   always converts", fixed before any number. L has no outward pressure and does not push into the web. The lane's own "sink" reading
   gives a converted web the transfer of dust (1.000), so for L no harm from conversion alone is shown. Suggested word: "V: spreading, and
   own transfer or G14. L: G11a at every wall; it also converts dust on contact (premise)". Line 10's "in the web as well" needs
   "wherever a drop is already present".
2. **RESULT.md:28 and 9; NWT4.lean:13. What Lean proves.** `paid_phase_converts` proves mu < 0, not conversion. `plain_drop_pushes`
   proves P > 0, not that a front moves. Line 65 lists conversion as a premise; line 28 credits it to Lean. State the scope: one charge,
   zero temperature, dust at rest, no surface energy, a channel that converts, and somewhere for the energy to go.
3. **RESULT.md:12-13, 33. The 30 rho_crit pass needs two different drops.** G13a's ball holds a cluster well only if |mu_B| >= about
   (950 km/s)^2, i.e. dV = 4.4e-4 of dark energy. The floor (line 35) and the heat (line 42) use the median and lower-quartile SPARC well.
   At SPARC's drop a cluster's centre goes back to dust, the arm that reads -19.9 / -22.4. At the cluster's drop the released energy is
   about 30 times larger than at the median SPARC well. The pass also holds only in the sink reading: with heat kept, the wall at 30
   fails own transfer (-0.39 / -0.47). Say so beside the pass. It is rightly called FITTED.
4. **RESULT.md:8. "The payment works: it costs far less than the dark energy present"** is L's price at SPARC's wall (2.8e-4 / 2.4e-4).
   Rule 6's edge with the clock's stiffness is a different price: 2.5 / 5.1 per cent at z 0.3, about all of dark energy at z 2. It is also
   a lower bound, since CKC1 takes the softest allowed mu_in. The plain-words part should name both.
5. **RESULT.md:51. "Cannot pay ... without going negative locally"**: right as worded, but a locally negative vacuum energy is not itself
   excluded by anything computed here. Alt passes 1 by z 2 (2.02), not only by z 2.2.
6. **RESULT.md:65. "5.41 M_b falls in"** holds for G10a and G11a. In G13a the share is the control's halo, set by the gas-mass relation and
   cut at 2 R200, minus the baryons (nwt4_g13a.py:22-24; LFX1's lfx1_g13a.py:73-88).
7. **nwt4.py:139-141 against CANDIDATES item 6; missing in DEPARTURES.md.** The G10a arms leave out the "soft remnant" the plan named.
   Checked here: at SPARC's drop the kept share is 21 / 20 per cent at wall 3, 9 / 8 at 10, 2 at 30. The rms becomes 0.058 / 0.063,
   0.055 / 0.057, 0.054 / 0.055: all still pass. The floor of 5e10 / 7e10 Msun is for the wall at 665 / 506; at 30 it is 2.4e11 / 2.8e11.
8. **RESULT.md:36-37. HSX3's C-b2 "fails G10a"** follows only if three things hold: the kept clumps survive, there is no floor in the
   starting spectrum (1e-6 Msun is an assumed value), and HSX3's collapse fraction is right. Only the first is named. Lean's
   `unpaid_phase_does_not_convert` covers contact at zero pressure, not tides or mergers. Better: "fails G10a under HSX3's premises; HSX3's
   NOT EVALUABLE becomes a conditional fail".
9. **nwt4.py:102-104, nwt4.out section 4; inherited from hsx3.py's c_req25 line. "Empties three quarters" is wrong.** The 25th percentile
   of the well depths holds off the shallowest QUARTER. The error is generous to the candidate, so no verdict changes. HSX3's "three
   quarters, c_s >= 40 / 42 km/s" has the same slip and should be corrected there. RESULT.md:42's 122 / 128 is that lower quartile.
10. **nwt4.py:165-167. Word logic.** "FAILS AT spreading" is a fixed string: no computed quantity can remove it, MUTATE does not test it,
    and the CARRIER FOUND branch checks neither spreading nor transfer. The rewrite after the first run is disclosed (D4) and changed no
    verdict: FAILS AT came out either way, and the G11a part is computed. Add one line saying the spreading part comes from the lemma.
11. **RESULT.md:11. "Whatever the wall density"** should read "at every wall tried, 3 to 2000 rho_crit"; add the window argument of
    section 2 here, which is stronger than the grid. **Line 32's** form B comparison and line 29's "every K" are likewise over tried values.
12. **NWT4.lean, `liquid_density`** is the identity (a-b)(a+b) = a^2 - b^2; its comment says it is the zero-pressure density, which only the
    sympy check shows. `g11a_worse` compares typed literals and holds for the walls tried.

Not rechecked: the G13a and G11a harness runs (being rerun by the lead), V's cluster runs from HSX3, XJ1's forest table.

Files: BLIND_NOTES.md, review_check.py / .out (about 25 s of processor time), review_check2.py / .out (6 s).
