# BEAT: UPHELD WITH CORRECTIONS (FAILS AT F3 / FAILS AT F3 stays, by more than it says)

**Own derivation.** Push amplitude A obeys div(push field) + k^2 A = source, k = omega/c. At rest A = phi + constant, so the law is missed by k^2 times the volume integral of A. Calm needs k R below about 1. Two clocks differ by k (v/c)^2 c T/(2 pi) turns. With T = d/v that is (k d)(v/c)/(2 pi). The window is shut by v/c, for any galaxy. Its argument holds.
**Own numbers in SI:** k = 3.58 per Mpc, depths differing by (500 km/s)^2, 10 Gyr: 0.0049 turns.

Corrections, by weight:
1. **The largest frequency is too high by a factor of two.** The program sets the swinging field to zero at the halo's edge. The constant is not free: outside the halo the field is the halo's own outgoing wave, about - v^2 at the edge, not 0. Joined to that wave (`brk_beat.py`; it gives BEAT's numbers when I use BEAT's edge):

   | largest k per Mpc, 1e10 / 6e10 / 2e11 | BEAT | joined |
   |---|---|---|
   | canonical, end 100 kpc | 1.83 2.77 3.58 | **0.93 1.41 1.85** |
   | alt, end 100 kpc | 1.75 2.66 3.44 | **0.88 1.35 1.77** |
   | canonical, end 50 kpc | 5.06 7.41 9.15 | **2.58 3.84 4.85** |
   | alt, end 50 kpc | 4.85 7.14 8.88 | **2.46 3.69 4.68** |

   The best pair now makes 0.02 turns.
2. **Pairs at the allowed k are worse, not between.** The page says that at 1.8 the score lies between 6.2 and 6.7. Run: k = 1.8 gives **7.9 / 8.0**, k = 0.93 gives **7.0 / 7.2**. The point push x sin x + cos x exceeds 1 up to x = 2.3, so such a wave slows pairs more than form B does.
3. **The loophole of section 4 closes.** It needs k of 5 or more. Joined to the wave outside, even a 50 kpc edge allows 2.6 (small galaxies) to 4.9 (the largest), and 60 kpc, the least that rotation curves allow by ROOM, 2.0 to 3.8. Only a 30 kpc edge is left, and there ROOM finds 23 per cent of the measured discs beyond it.
4. **Is that wave a healthy equation? No.** To push, a field without direction must carry negative energy, as the page says in F1. A swinging halo then sends out negative energy and gains by it. It would hold a halo at rest for k R well below 1 only. A healthy field with a direction needs a conserved source, and cos(omega T) is not one.
5. **The missing control now exists:** `beat_pairs_control.py CONTROL` lets the two halos really run through 20 turns: 1.2 on canonical, ALLOWED, exit 1. The claim (k = 1.8) exits 0. So the program can tell a beat from no beat.
6. **F5's line is too wide.** "No growth from 0.1 to 5 per Mpc and redshift 3000 to 3" was computed at four corners only. Scales longer than the swing's wave grow: at 0.1 per Mpc that is so from redshift 35 down (k = 3.58), at 1 per Mpc from 2.6. Just past that point the push turns into a pull and growth is faster than usual. F5 still fails for 1 to 5 per Mpc.
7. Not a flaw: F3 is graded for a clock soft for 3.8 Gyr. The turns were kindly given 10.

**Rescue it did not name:** none that is a beat. A rate that follows depth 200 to 400 times more strongly than a clock does would do it; nothing in the action has such a rate.

CKP1 BREAKER; information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
