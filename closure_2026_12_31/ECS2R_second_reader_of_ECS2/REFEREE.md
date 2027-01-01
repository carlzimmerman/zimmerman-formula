Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled

**VERDICT. I tried to break this proof and could not.** Theorem 1 is right as mathematics, with (F1) to (F5) given. Section 3 does get (F1) to (F5) from what the papers state. So the main claim stands, given the papers: in their space-times the even clock stops at a finite far time, for an open set of starting states. **One theorem needs a repair.** The last sentence of Theorem 2 does not follow from what the theorem assumes, and the theorem has to ask for empty space. The repair is in the wording: Paper I states all that is missing. One expectation outside the theorems should be struck (section 6, item 1).

| part | word | in one line |
|---|---|---|
| Theorem 1 | **HOLDS** | every step checked by hand; no counterexample found; right on every case that I could compute |
| Section 3 | **HOLDS** | the bounds used are bounds that Paper II states; the factor 1/(1+abs(u)) is right |
| Theorem 2 | **HOLDS WITH A REPAIR** | the slices do leave every compact set, and nothing even comes after T_max; "curvature without bound" needs three more facts of Paper I as assumptions |
| Theorem 3 | **HOLDS** | the estimates, the fixed point and "open set" are right |
| Theorem 4 | **HOLDS** | short and right |

# ECS2R: second reader of ECS2

1 January 2027. I refereed [RESULT.md](../ECS2_the_clock_in_the_new_vacuum_collapse/RESULT.md) as it stood at 00:19 EST (sha256 bb3b241a...), with its frozen page, departures and tests. I did not write it, and I asked its author nothing. "Given the papers" means the same as there: what "Vacuum gravitational collapse I to VI" state is taken as claimed.

My task sheet spoke of an older version: squares added over the slice, Hardy's inequality, a factor 1/(1+abs(u))^2. The version that I refereed adds up along rays. It needs 1/(1+abs(u)) only.

## 1. Theorem 2: what is wrong, and the repair in full

**The sentence.** "What they have left behind holds curvature without bound, and the collapse region's own clock without bound."

**What is missing.** The theorem assumes the setting, (F1) to (F5), and a list of three ends. The sentence does not follow from these.

**Counterexample.** Take flat space and an event p at x = 0, t = t_p > 0. Take away p and all that p can reach. Call the rest M.

- M is globally hyperbolic, and t = 0 is a Cauchy slice of it. E = 0.
- With V = d_t and u = t - r: (F1), (F2) and (F4) are trivial. (F3): u < t_p on M, and the line x = const leaves M at t_p + r. (F5): du = dt - dr < 0 outward along every spacelike curve with fixed direction.
- Every future-endless causal curve ends at p, on the light cone of p, or at null infinity with the last cut u = t_p. This is the theorem's list: tip, regular Cauchy horizon, null infinity.
- The even slices are the planes t = T with T < t_p. So T_max = t_p, and the slices leave every compact set of M. So far the theorem is right.
- But the curvature is zero everywhere, and there is no collapse region.

The proof on the page is not fooled. It uses more facts of Paper I than the theorem names. So name them.

**Second omission.** The proof inverts Lap - |K|^2. That is the operator in empty space. The setting asks only that the energy density is nowhere negative. With matter the operator is Lap - |K|^2 - Ric(n,n), and that can fail to have an inverse if Ric(n,n) < 0 somewhere. Theorem 1 does not need this. Theorem 2 does.

**Third, wording.** "Its slices leave every compact set inside" must mean: no compact set holds the whole inner part. A piece of each slice may stay.

> **Theorem 2, repaired.** Let the setting and (F1) to (F5) hold. Let M be empty space (or let Ric(n,n) >= 0 for every unit timelike n, and let the matter fall off so fast that E stays the same along the foliation). Then the even foliation with rate N -> 1 that starts at S_0 exists up to a finite T_max and no further. No even slice as in Theorem 1 with far time T_max or later exists. For every compact set Q of M, the inner part of S_T is not contained in Q once T is close enough to T_max.
>
> Suppose also:
>
> - (E) every future-endless causal curve of M goes to the tip, to the regular Cauchy horizon, or to null infinity with its last cut;
> - (P1) there are events p_1, p_2, ... on the way to the tip along which the curvature scalar K and the collapse region's clock a grow without bound, and every point of the Cauchy horizon has all late p_j in its chronological past;
> - (P2) near the tip M consists of disks a = const, of size about L(a) -> 0, and on a strip about their rim all future causal directions point strictly outward;
> - (P3) there are D > 0 and c > 0 such that, for all late a, every null ray that stays in the disks over a stretch of a of length D meets there a tide of at least c, in units of L(a) and in the frame of the disks;
> - or, in place of (P2) and (P3): (Q) for every bound B, every late enough disk a = const lies wholly in the chronological future of an event of the disks where abs(K) > B.
>
> Then what the slices S_T, T < T_max, have left behind holds curvature without bound, and values of a without bound. (If the limit curve goes to the tip and only (P2) and (P3) are known, "curvature" means its size in the frame of the disks.)

With this the page's proof works word for word. Paper I states (E) on p. 677, (P1) on pp. 18 and 20, (P2) and (P3) on p. 17. Papers V (pp. 34-35) and VI (p. 94) state (E), (P1) and (Q). For Paper V one needs (Q): it says itself (p. 34) that it has no bound like (P3). Paper VI has a tide test too (Lemma 9.3, p. 77). With (Q) the case of the tip is one line: the limit curve crosses late disks, so the peaks lie behind the slices. So the words in the page's tables for T2, "PROVED, given the papers" and "yes" for Papers V and VI, can stay. The row for Paper VI should name p. 94, as the row for Paper V names p. 35.

**What I checked in the rest of Theorem 2.**

- *Far control until T_max.* Right, with l = r_2 in Steps 2 and 3. The barriers need R_0 much larger than T_max. That is allowed.
- *Slopes below 1 far out.* Right. A straight light ray in the limit would have to run to infinity at one end at least, and the height is bounded.
- *Could the slices pile up inside a compact set?* No. I could not open Bartnik 1988 either. Two second-hand sources agree on it: his 1987 survey (pp. 38-41) and [gr-qc/9712036](https://arxiv.org/abs/gr-qc/9712036), p. 26. The limit is smooth and even except on light rays that begin and end on the edge. Here the edge is strictly spacelike, so there is no such ray. The limit is a Cauchy slice, and the foliation goes on.
- *Could they reach the Cauchy horizon?* That is leaving every compact set, for the horizon is not in M. Then all late peaks lie behind the slices. So the slices also meet the emitters nearer and nearer to the tip. In both cases they do run to the tip.
- *Nothing even from T_max on.* Right. Two touching even slices are the same slice. This needs no energy condition.
- *Is the list of ends really Paper I's?* Yes, p. 677, as a result under conditions that the paper verifies on pp. 719-720.

## 2. Theorem 1, step by step

- **Complete, and a graph far out.** Right.
- **Step 1.** Right. The mass of v^4 h is E - 2b. The cross terms in the flux drop out at this fall-off. v stays above a positive number, so v^4 h is complete. Momentum does not matter: the theorem is used on a metric with zero scalar curvature. E is the energy, not the rest mass.
- **Step 2.** Identity (2) is right. The factor 7 is safe; 4.6 is enough. I get 384 pi E/r + 392 pi J^2, below the page's 400 pi.
- **J is small.** Right. The danger is a ray that leaves the zone near the last light and comes back. It cannot. Where t > (1-delta) r, u falls outward. Where t <= (1-delta) r, u is already far below the zone. So each ray meets the zone in one piece. Here the factor 1/(1+abs(u)) is really needed.
- **Step 3.** Right. F <= abs(X) + o(1) holds for every X except 0, so c <= 0.
- **Step 4.** Right. The floor stays at t <= 0.1125 r, deep inside the zone of (F4). I tested it in a random weak field that obeys only (F4) and is even at t = 0, for r from 2T to 300T, also with the floor shifted down. The corrections are 1.9 T^(-1/2) s^(-2.4), the size that the page claims ([output](check_floor.out)).

**Three points of wording.**

1. "Fall-off r^(-1/2) at least" must be read as square-summable, as in Bartnik 1986 and in the papers' own class. With a plain bound C r^(-1/2) the energy is not fixed. Flat space in the coordinates x + a r^(1/2) x/r has energy a^2/8 ([exact](check_energy.out)). The shift is never negative, so b <= E/2 is not in danger.
2. delta is one fixed number, at most 1/2, the same in (F4) and (F5).
3. If f < r/2 everywhere, put r_1 = R_1.

**Test cases.**

| space-time | (F1) to (F5) | even slices | Theorem 1 |
|---|---|---|---|
| flat, with the future of one event p taken out | hold | planes up to t_p | true, T* = t_p |
| any good space-time, cut by hand at the light cone of an ordinary event p | hold | those of the full space-time that pass below p | true, and believable |
| hole from an even ball, b = 10 and 30 | (F3) fails | go on for ever | says nothing, as it should |
| round dust, point seen from far | hold | stop at the far times in the table below | true |

The first two rows teach something. The theorem is also true where nothing singular happens. It is a statement about the decided part of space-time and nothing else. "The clock stops" alone is no sign of a singular end. That is why Theorem 2 needs (P1) to (P3).

I also looked for a counterexample in the steps themselves: a slice that leans only where the last light is near, rays that go in and out, slices that bulge inside, a floor that touches S at t = 0, matter with odd pressure, a boosted far end. None works.

My own program for round dust ([program](check_dust.py), [output](check_dust.out)) shares no code with ECS1. Density at the start falls like 1 - (r/b)^2. Units GM/c^2 and GM/c^3.

| b | slices stop at far time | last light from the point |
|---|---|---|
| 100 | 290.9926 | at 289.4402 |
| 40 | 72.5007 | at 75.2099 |
| 30 | 47.3676 | at 53.8931 |
| 26 | 38.6068 | at 60.7860 |
| 25.94 | 38.4820 | at 74.0474 |
| 25.935 | 38.4716 | never gets out |
| 25.5 | 37.5727 | never gets out |
| 20 | 27.3054 | never gets out |
| 14 | do not stop, pull 1.299038 | never gets out |
| 10 | do not stop, pull 1.299038 | never gets out |

ECS1 has the same 290.99262 and 27.30540. Dust is only a test with known answers here. The cold field of the theory is cold dark energy, never a particle.

## 3. Section 3, the step that the page calls its weakest

- **The three lines for nabla V.** Exact. Checked with fractions, misfit 0, in the most general metric of this form ([output](check_frame.out)).
- **Sizes near y = 0.** As stated in Paper II, Theorem 14.1 and its item 3, and again in Paper VI, p. 93. psi and chi are at most C y^(-1/2). zeta and H_AB are at most C y^(1/2). d_y b is bounded. Angles and the last cut are included. So abs(nabla V) <= C r^(-1/2) at finite u.
- **The factor 1/(1+abs(u)).** Right. Work in units of D = abs(u), with Y = Dy. Paper II, Lemma 14.3 bounds the differences from the reference, down to Y = 0. With the weight put back it says: Y (X^2 + U^2) + Z^2 <= C/D. X stands for the incoming parts, U for chi, Z for the outgoing parts. So X and U are at most C (DY)^(-1/2). H_AB and zeta are Y times an incoming part, so at most C D^(-1/2) Y^(1/2). psi is one power of Y worse, but it enters nabla V with Y^2. The reference itself differs from flat space by C/D. So nabla V is at most C D^(-1/2) Y^(1/2) in units of D. In real units that is C y^(1/2)/D. This is (F2). The bound holds on the whole early end, uniformly in the angle, and D^(-1/2) comes with a square-summable factor (Theorem 14.1, item 1).
- **A cross-check.** A linear wave from data that fall like r^(-1/2) has first derivatives of size r^(-1) abs(u)^(-1/2). (F2) allows more than that.
- **Coordinates.** The change to Bondi time uses only derivatives along the boundary. It is allowed.
- **(F1), (F3), (F4), (F5).** Right. (F3) is the finite last Bondi time (Paper I, pp. 18, 677).
- **Papers V and VI (T4 table).** The passages named there say what the table needs. For Paper VI's pulses with b < C the boundary is C^(1,3/5) and the Hessian of y vanishes on it (Proposition 18.4, p. 212). The physical space-time is cut out of a larger evolution, so the strip keeps its depth up to the last cut. So T1 carries over, also for B < b < C.

Two remarks. (a) The sentence "In the two smoother classes ... it is even C/(r (1+|u|))" does not follow from the bounds quoted on the page, which give C r^(-1/2) there too. It is true, but it needs one more line: in those classes chi and its change along u stay bounded (Paper II, pp. 85 and 90), so H_AB is at most C y. The sentence is not used. (b) Where the two charts are blended, say that they are not boosted against each other. They are not: in the marking of the starting slice the cuts become round as u -> -infinity.

What section 3 cannot give is the truth of Paper II's estimates. I did not check those.

## 4. Theorem 3

- **Estimates.** Paper II, Proposition 15.2 (p. 91) says what the page says. In units of T_0 the first derivatives are of size 1 only in a shell of thickness 1/T_0. The norm T_0^(-1/p) with p > 3 is right.
- **Fixed point.** Right. For a given small phi the equation is linear in the new one. The map is compact on the ball.
- **Far out.** The slice t = T_0 is exactly even beyond about 2.5 T_0, where the chart is Schwarzschild's static one.
- **Sign.** Lap - |K|^2 has the good sign. With growth r^(1/2) allowed its index is 1. By the maximum principle its kernel has dimension at most 1. So it is onto.
- **Open set.** Right, in the papers' finite-order topology.
- **Better sources.** For nearby data use Paper II, Lemma 15.3 (p. 96): it is this very slab. For Paper VI use its Proposition 11.1 (p. 106): smooth data with an exact Schwarzschild end and a smooth past.
- S_0 lies before the data slice. So (F4) must start at S_0. The evolution over bounded time gives this.

## 5. Theorem 4

Every line is right, also the formula for Lambda > 0 and the case of equality. That closed hyperbolic spaces have a Yamabe number strictly below 0 is a deep theorem (it comes with Perelman's work). Name a source. The example is marked as a sketch, and it is one. Its background fits Paper V's gluing: that needs only data without Killing fields.

## 6. Smaller errors, and sentences that say more than is shown

1. **T4 table, last row: "I expect slices that go on for ever."** Strike this. In round dust the slices do not notice whether the point is just seen or just hidden: see b = 25.94 and 25.935 above. ECS1's own table has a wide range of clouds whose point is hidden and still met. The abstract of Eardley and Smarr 1979, a paper that the page cites, says it of a cloud that ends as a black hole. For Paper VI just above C I would expect the slices to stop as well. Honest entry: open.
2. **"Near an ordinary hole nothing is wrong."** True for an ordinary hole. Add: a hole can also hide a point that the slices do reach.
3. **"There is not one regular even slice left."** Shown for Cauchy slices after S_0, with one flat end, at rest against S_0 far away. A slice that dips below S_0 is no way out in empty space: the argument of item 4, used once from each of the two slices, excludes it. Boosted even slices are not covered.
4. **T6, "it picks exactly the even slice (PROVED)".** The proof compares only with slices inside the foliated part. Repair: let S' be any Cauchy slice of M that agrees with S_T outside a compact set. Join each point of S' to S_T by the longest normal line. Along these lines theta starts at 0 and cannot grow, so volume does not grow. S' cuts them with a lean of at least 1. No two points of S' are joined by a timelike line, so no normal line meets S' twice, and every foot lies where S' differs from S_T. So the changed part of S' has no more volume than the part of S_T that it replaces. Equality holds only for S' = S_T. This covers all of M.
5. **Remark (d), dust.** Fine for Theorem 1. For Theorem 2 see the second omission in section 1.
6. In passing, not under review: ECS1's page says that b is the cloud's radius when the first point forms. Its frozen page and its program use the radius at the start. The two differ by 0.63, 0.51 and 0.44 for n = 1, 2, 3.

## 7. Earlier work (section 12 of the page)

Four web searches, and the sources themselves where they open.

- The 1997 paper, the 1989 problem list (p. 256), Rendall 1996 (p. 4) and the survey of 1999 say what the page reports.
- The dust example and the vacuum spaces without a CMC slice are quoted rightly. Earlier vacuum examples exist; the cited paper extends them.
- The breakdown criterion is quoted rightly.
- I found no earlier proof of the claim and no outside check of the six papers.

## 8. What I did not check

- The six papers' own proofs and estimates. I read the statements that are used, and the text around them.
- Papers III and IV. Of Paper VI I read only pp. 1-5, 91-94, 106-108, 200-205, 212-214 and 218-220. Of Paper V only pp. 3-5, 26-36 and 54-60.
- Bartnik's papers of 1984, 1986 and 1988 themselves.
- What the page says about the time after T_max (section 8 there). It is marked as argued, not proved.
- No numbers of my own in a far zone with waves. No Lean.
- The page's own tests give the same output when run again from a copy, and so does its sabotage. They test signs and constants only.

## Odds, written before any check

Written 01 January 2027, 00:25:02 EST. At this moment I had read RESULT.md, FROZEN_CRITERIA.md and DEPARTURES.md once from top to bottom, and nothing else: no paper, no test program, no calculation.

| part | HOLDS | HOLDS WITH A REPAIR | A GAP | WRONG | CANNOT TELL |
|---|---|---|---|---|---|
| Theorem 1 (F1 to F5 taken as given) | 0.60 | 0.26 | 0.09 | 0.03 | 0.02 |
| Section 3 (F1 to F5 from the papers) | 0.22 | 0.37 | 0.29 | 0.05 | 0.07 |
| Theorem 2 | 0.28 | 0.37 | 0.25 | 0.05 | 0.05 |
| Theorem 3 | 0.28 | 0.32 | 0.30 | 0.03 | 0.07 |
| Theorem 4 | 0.80 | 0.14 | 0.03 | 0.02 | 0.01 |

Found: HOLDS, HOLDS, HOLDS WITH A REPAIR, HOLDS, HOLDS.

## Files

[check_frame.py](check_frame.py), [check_energy.py](check_energy.py), [check_floor.py](check_floor.py), [check_dust.py](check_dust.py), each with its output beside it. One process at a time; the longest takes about a minute. Dust: `python3 check_dust.py 2,100,9 2,20,9`. Its one warning (check_dust.err) comes from trial steps of slices that fall into a hole; the program rejects those.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
