# STA1B: second way. The action whose push carries y a_m

Information only; adopts nothing. Canonical and alt never averaged. Nothing here proves the theory.
**Seen by accident:** the session's own notes and a list of commit titles were loaded before the task. They hold the OLD action's outcome (EWG1, CCT1) and the title of STA1's criteria (its question, no answer). STA1's folder was not opened.

**The way.** N P.(Dy + y D ln N) = P.D(N y). With Y = N y the lapse meets the push only in -N W. Two consequences, by hand:
- The push is an electric field with potential A = -Y dtau (n_m y): charge couples to Y dtau, no magnetic part.
- Gravity and matter do not know the slices. Put slices t = tau - pi in a fixed static metric: pi stands only in the push and in lam theta^2.
  - T = max over p with div p = 0 of Int [W' p_par n - (1/2) p H p] >= 0 for every body (n = -dpi/dtau, H = second derivative of W, positive).
  - V = lam (lap pi)^2/(16 pi G)-type term + (1/2) Int W'|P| |grad_perp pi|^2 >= 0, for every lam >= 0.
Checks: full second-order action by machine, metric + clock + y + P + two dusts, two ways of fixing labels (`s1_*`, borrowed from EWG1B); round galaxy forms, own (`s2_*`, background from CCT1B); a large plane ripple (`s3_*`); small numbers (`s4_*`).

## 1. Count (`s1_count.out`)
Push off: 8 motions (2 gravity waves, 3 for each of 2 dusts). Push on: 9, ONE more, at lam = 1e-3, 1e-9 and 0, also exactly ACROSS the flux. Exactly ALONG the flux: 8. (The old action had it along and not across.)

## 2. The extra motion (angle to the flux; E' = dE/dD)
al = 2 (a0/k c^2)^2 E^2 sin^2/[E' sin^2 + (E/D) cos^2]

w^2/k^2 = lam (2 - al)/(al (2 + 3 lam)) + cos^2 + (D E'/E) sin^2
| patch, lam = 1e-3, canonical | w^2/k^2 | period |
|---|---|---|
| E 0.3, 10 kpc, 45 deg | +6.3115e12 | 0.0130 yr |
| E 0.3, 10 kpc, 80 deg | +3.6509e12 | 0.0171 yr |
| E 10, 1 kpc, 45 deg | +1.8975e13 | 0.00075 yr |
- 1 deg +9.016e15, 5 deg +3.623e14 (E 0.3, 10 kpc); 100 kpc +6.312e10; E 0.0805: +6.598e13; E 1: +1.134e12; E 100: +7.64e9. All ring, energy of motion +, all 9 kinetic signs +.
- lam = 1e-9: same numbers times 1e-6, positive (falling of the patch kept). A frozen patch gives the false minus sign (known trap); its rows in `s1_count.out` and the "det" and "kinetic sign" columns at 1e-9 are that trap.
- lam = 0: w^2/k^2 = cos^2 + (D E'/E) sin^2 >= 1: 1.149, 1.289, 4.668 for the three patches. The full patch gives these digits when matter is thinned by 1e12.
- With real matter density and lam below about 1e-14 the patch does not settle it: terms t^2 in its falling, which I dropped, are as large as what is left. There I rely on the argument by hand (gravity + matter blind to slices), not on the patch.
- Matter's slow motion: same as the slow limit, to the 2e-4 by which my two values of the solar mass differ. At E = 0.3, 45 deg: +1.305e-31 and -1.084e-31 s^-2. The minus is matter falling together. Nothing else grows.

## 3. Whole galaxy (`s2_galaxy_*.out`, 100, 200, 300 cells agree to 4 digits)
OLD action reproduced: l = 0 grows by e in 1.346 yr canonical, 1.342 yr alt; l = 1: 0.547, 0.545; l = 2: 0.204, 0.204.
| NEW, lam = 1e-3 | T | V | slowest period, canonical | alt |
|---|---|---|---|---|
| l = 0 | exactly 0 | + | no motion | no motion |
| l = 1 | + | + | 5.20 yr | 5.18 yr |
| l = 2 | + | + | 2.05 yr | 2.04 yr |
l = 1 at lam = 1e-9: 5.19e3 / 5.18e3 yr; at lam = 0: 6.3e5 / 5.8e5 yr. Matter held in these ripples (it is far slower). The factor for gravity's share is taken from the patch.

## 4. Static law
Rest of calm charge: DN + D(N y) = 0, so g = a0 E(D) exactly. RFM3 gives g (1 + y) = a0 E(D). Weak field: g_N = g^2/(a0 + g) - eps g in both. They differ by y, 2.8e-6 at the centre canonical, 2.9e-6 alt.

## 5. Large ripples
By hand: in a FIXED static space-time (Killing vector xi), slices space-like,
 Energy = Int sqrt(h) (-xi.n) [W + lam theta^2/(16 pi G)] + Sum over matter (-xi.p), conserved, every term >= 0.
With charges held at rest, the state with untilted slices is its least value for a tilt of ANY size, since W(|P|) only rises when slices tilt. So no ripple can run away in energy.
- Not covered: gravity answering fully. Then the energy is the mass at infinity. For slices with theta = 0 its positivity follows from the positive mass theorem (R3 >= 0). For theta not 0 I have no proof. Collapse under own weight stays, as in Einstein's theory.
- Bounded energy is not the same as a smooth solution for all time. Plane ripple, exact in size: slopes up to 0.6 ring through 6 periods, longer period (E 0.3, 45 deg: 3.38 to 4.16), energy kept to 0.5 per cent for E = 0.3 (4 per cent lost at E = 10).
- **Open:** slope 0.9, or flux ripples of 0.6 to 0.9 of the tangential flux, make short waves; my program loses the energy (up to 30 per cent) and stops with a diverging lapse, at times that do not settle from 24 to 96 points. I cannot say if the solution breaks or the program does.

## 6. Attempts to break it
- **lam = 0 exactly is ill in two ways.** (a) A tilt along the flux touches nothing: slices are undetermined (all round tilts). (b) The clock's equation becomes div(Y X) = 0 with div X = -(net change of calm charge); so inside each surface Y = const the net change of f m must vanish. At lam = 0 calm charge may not change its state freely.
- lam > 0: the current is not asked to be conserved. The slices tilt instead, slope about 2 G M y/(lam c^3 t) for a mass M changing in time t. 1e10 Msun within 10 kpc in 3e6 yr: 2.7e-15/lam, harmless at 1e-3 and 1e-9, of order 1 near lam = 3e-15. **An exactly instantaneous change has no regular solution;** for 1 Msun, lam = 1e-3, 3e-8 s is long enough. RFM3 has the same source by hand; not checked by program.
- Where the push lets go (E to 0) and near the flux direction, w goes to infinity, not to a wrong sign. The galaxy's lowest ripples do not care.
- Below E = 0.0743 the push across the flux is weaker than gravity: calm charge there falls together under its own weight (slow, matter's own).
- All extra waves are faster than light (at lam = 0 at least c). With a preferred clock that is no contradiction, and slow matter cannot radiate them.
- Strong pulls: D E'/E >= 1 for all E from 1e-5 to 1e6. al < 2 needs ripples shorter than about c^2/a0-like lengths; met in all bodies tried here. Horizons not looked at.
- Empty space: P does nothing, no extra motion. Expanding universe: P = 0, y = 0, so this change of the action drops out and CCT1B's c_a = 0 growth stands; by hand, not rerun.
- Moving galaxy: above lam about 1.6e-13 (canonical, 100 kpc) the clock stays with the universe, below it goes with the galaxy. T and V stay >= 0. By hand.

## Not checked
Matter moving within the l = 1, 2 ripples of the whole galaxy; mergers; the galaxy inside an expanding universe by program; random motions; quantum corrections; full gravity for large ripples.
