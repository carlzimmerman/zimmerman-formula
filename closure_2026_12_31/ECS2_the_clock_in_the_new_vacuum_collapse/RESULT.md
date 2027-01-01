# ECS2 result: PROVED, if the new papers are right. In the new vacuum collapse the even clock stops at a finite far time, on an open set of starting states. Its slices run into the singular end

1 January 2027. [Page](FROZEN_CRITERIA.md) 3d089c53, frozen 31 December 2026, 23:14 EST, before the proof and before any program ([stamp](FREEZE_STAMP.txt)); [departures](DEPARTURES.md). **Information only; adopts nothing; moves no gate word.** kappa = 1/2 and 5.41 are FITTED; a0 does not enter; footings never pooled. Cold dark energy, never a particle. No data were read.

## The word

"Given the papers" means: with the statements of "Vacuum gravitational collapse I to VI" listed in section 10 taken as claimed there, **unchecked**. I know of no outside check of them. A second reader who had not written it tried to break this proof ([ECS2R](../ECS2R_second_reader_of_ECS2/REFEREE.md)): Theorems 1, 3 and 4 and section 3 hold as they stood; Theorem 2 asked for too little in its last sentence and is given here as repaired; three smaller sentences were corrected ([departures](DEPARTURES.md)).

| part | word |
|---|---|
| **(T) as a whole** | **PROVED, given the papers**, for a non-empty open set of the starting states of Paper I, Theorem A. (Section 3 turns their bounds near the last light into the ones used here. Who does not accept that section reads: PROVED UNDER THE HYPOTHESES (F1) to (F5)) |
| T1, no late even slices | PROVED as a theorem with five listed hypotheses on the far zone. Given the papers, Paper I meets them. **Its argument is now in Lean too**, under named hypotheses, and needs one of the five less, (F5): [LCC28](../LCC28_no_late_even_slice_under_a_last_light/RESULT.md) |
| T2, the clock stops because its slices run into the singular end | PROVED, given the papers, as repaired by the second reader |
| T3, there is a first even slice | PROVED, given the papers, near their centre datum (an open set). Not shown for the other members |
| T4, Papers V and VI | T1 and T2 carry over to Paper V (if a first slice is given) and to the open set of Paper VI, Theorem 10.1 (there a first slice exists for an open part). Details in section 6 |
| T5, closed and expanding | a conditional theorem is PROVED. That one of their closed examples meets its condition is a SKETCH |
| T6, "now is the slice of largest volume" | until the clock stops, it picks exactly the even slice (PROVED). After that it needs a future that somebody gives it first |

## In plain words

- **The question.** On this clock "now" is the slice whose expansion is even. Far from everything it shows ordinary time T. Can it be followed for ever, with nothing in the universe but gravity waves? An old hope said yes.
- **In these space-times, no.** At some finite T the slices reach the singular end. From then on there is not one regular even slice left in the part of space-time that the start decides (slices across all of it, at rest far away against the first one; tilted ones are not covered).
- **Why, in three steps.** (1) Light from the singular end goes out. A slice that stays in the decided part must stay under that light. So when T is late, the slice has to lean by a good part of the speed of light over a region as large as T. (2) Leaning costs bending. (3) The total bending of a regular even slice is paid for by its mass. So it can lean strongly only near the middle, within a distance that the mass sets. The mass is fixed, T grows. So late slices do not exist.
- **Near an ordinary hole nothing is wrong.** There no last light exists, the slices need not lean, and they go on for ever, as is well known. The proof does not "prove" too much. (A hole can also hide a point that the slices do reach: ECS1 has such clouds.)
- **So the even clock needs one more rule, for what comes after, in empty space too**, not only for matter that falls to a point ([ECS1](../ECS1_even_clock_at_singular_places/RESULT.md)).
- **The rule "largest volume" is not enough alone.** It says which slice, once a future is given. It does not say which future. The papers claim a continuum of them for the same start.

## What this does not do

- It closes none of the failures on record (small satellites, the Milky Way, galaxies in clusters).
- It does not show that nature makes such a collapse, or that the even clock is nature's.
- It uses ordinary gravity in empty space. The push of the theory is not in it.
- It is a proof by hand. No Lean file was compiled here, theirs or ours. Since then the far-zone argument of Theorem 1 has been proved in Lean ([LCC28](../LCC28_no_late_even_slice_under_a_last_light/RESULT.md)). By hand stay: that the papers' space-times meet its hypotheses (section 3), the constraint with the positive mass theorem, and Theorems 2 to 4. Their Lean statement says nothing on how the far zone looks, so the two proofs cannot be joined in Lean as they stand.

---

## 1. The theorem

**Words.** An even slice is a smooth spacelike slice S with tr K = 0. K(X,Y) = g(nabla_X n, Y), n the future unit normal, h the slice's own metric, R its scalar curvature. Units G = c = 1. r = |x|. omega(r) is a function that goes to 0. C is a constant that may change from line to line.

**Setting.** M is globally hyperbolic with Cauchy slices like R^3. Energy density is nowhere negative (in empty space it is 0). S_0 is a first even Cauchy slice, asymptotically flat, with energy E. Far time is counted from it: T = 0 on S_0. "Asymptotically flat" is meant as in [Bartnik 1986](https://doi.org/10.1002/cpa.3160390505): fall-off r^(-1/2) at least, R with a finite sum.

**The far zone.** For r > R_1 there are coordinates (t,x) on M to the future of S_0 = {t = 0}, for 0 <= t < t_end(x). eta = -dt^2 + dx^2.

- **(F1) nearly flat:** |g - eta| <= omega(r), and there is a unit timelike field V with |V - d_t| <= omega(r).
- **(F2) a steady frame, up to the last light:** |nabla V| <= C r^(-1/2) / (1+|u|), where u is close to t - r in the sense |d(u - t + r)| <= omega(r).
- **(F3) last light:** u < U_max on M. The lines x = const leave M at t_end(x) <= r + o(r), at the first light of the singular end.
- **(F4) space-like infinity:** where t <= (1-delta) r, |d^j (g - eta)| <= C r^(-1/2-j) for j = 0, 1, 2 (C may depend on delta).
- **(F5)** where t > (1-delta) r, u falls as r grows along any spacelike curve with fixed direction x/r. (Theorem 1 does not need it: LCC28, `no_late_slice`.)

"S reaches far time T" means: S is t = f(x) in the far zone, with f -> T and df -> 0.

> **Theorem 1 (no late slices).** There is a finite T* such that M holds no even Cauchy slice to the future of S_0 which is asymptotically flat with energy at most E and reaches a far time T >= T*.

> **Theorem 2 (where it stops; as repaired).** Let M be empty space, or let Ric(n,n) >= 0 for every unit timelike n and let the matter fall off so fast that E stays the same along the foliation. Then the even foliation with rate N -> 1 that starts at S_0 exists up to a finite T_max and no further. No even slice as in Theorem 1 with far time T_max or later exists at all. For every compact set Q of M, the inner part of the slice at T is not contained in Q once T is close enough to T_max.
>
> Suppose also (E) every future-endless causal curve of M goes to the tip, to the regular Cauchy horizon, or to null infinity with its last cut; (P1) there are events p_1, p_2, ... on the way to the tip along which the curvature and the collapse region's clock a grow without bound, and every point of the Cauchy horizon has all late p_j in its chronological past; (P2) near the tip M consists of disks a = const of size about L(a) -> 0, and about their rim all future causal directions point strictly outward; (P3) there are D > 0 and c > 0 such that, for all late a, every light ray that stays in the disks over a stretch of a of length D meets there a tide of at least c, in units of L(a) and in the frame of the disks; or, in place of (P2) and (P3), (Q) for every bound B every late enough disk lies wholly in the chronological future of an event of the disks where the curvature is above B. Then what the slices have left behind holds curvature without bound, and values of a without bound. (If the limit curve goes to the tip and only (P2) and (P3) are known, "curvature" means its size in the frame of the disks.)
>
> Where the papers state it: (E) I, p. 677; (P1) I, pp. 18 and 20; (P2) and (P3) I, p. 17; (E), (P1) and (Q) V, pp. 34-35, and VI, p. 94. Without (P1) to (P3) the last sentence is false: flat space less everything that one event can reach meets (F1) to (F5) and (E), its even slices stop, and its curvature is nil.

> **Theorem 3 (it starts).** A non-empty open set of the data of Paper I, Theorem A, in the same topology, has a first even slice S_0.

Theorems 1 to 3 give (T). The tip is not a point of space-time. Paper I calls it a limit of scales and shows that no point can be added there, not even for a merely continuous metric (Lemma 3.2, p. 19).

## 2. Proof of Theorem 1

**S is complete, and a graph far out.** A line x = const starts on S_0 and ends only by leaving M, so it meets the Cauchy slice S exactly once: S is t = f(x) for r > R_1, and f >= 0. S is like R^3, so a large sphere cuts it into a compact inside and the end. Hence S is complete.

**Step 1. The bending is paid for by the mass.** The constraint gives R = K_ij K^ij + 16 pi rho >= |K|^2. Let v solve Lap v = (R/8) v, v -> 1 far away. Then 0 < v <= 1. Let 4 pi b be the flux of grad v through the far sphere (v = 1 - b/r). The metric v^4 h is complete, has zero scalar curvature, and has mass E - 2b. The positive mass theorem says b <= E/2. Multiply the equation by v and integrate: 4 pi b = Int (|grad v|^2 + (R/8) v^2). So

    (1)   Int_S ( 8 |grad v|^2 + |K|^2 v^2 )  <=  16 pi E.

**Step 2. Far out the lean dies away.** Let gamma = -g(V,n) >= 1, the lean of S against the steady frame. For a unit vector X along S, exactly

    (2)   X(gamma) = - K(X, V_tan) - g(nabla_X V, n),      |V_tan|^2 = gamma^2 - 1.

Put q = (2 - gamma) v where gamma < 2, and q = 0 elsewhere. So 0 <= q <= 1, and q -> 1 far away. Where gamma < 2,

    |grad q| <= A + 7 |nabla V| ,     A = sqrt3 |K| v + |grad v| ,     Int_S A^2 <= 96 pi E   by (1);

elsewhere the slope of q is 0. Go in along a ray x/r = const from far away: 1 - q(r) <= Int_r^inf |dq/dr'| dr'. Where gamma < 2 the volume of S is at least (1/2 - o(1)) d^3x. So Cauchy-Schwarz along each ray and the sum over all directions give, for large r,

    (3)   Int_(directions) (1 - q)^2   <=   400 pi ( E/r + J(r)^2 ) ,

where J(r) is the largest value, over all rays, of Int |nabla V| dr' over the points beyond r with gamma < 2.

*J is small.* Take slices S_n with far times T_n -> infinity. Let r_1 be the largest r at which f >= r/2 somewhere on the sphere; it is finite because f -> T_n. Put l = max(T_n, r_1) and fix a small rho > 0. Claim: J(rho l) -> 0.

- Where t <= (1-delta) r, |u| is at least delta r/2, so (F2) gives |nabla V| <= C r^(-3/2). From rho l outward this adds up to at most C (rho l)^(-1/2).
- Where t > (1-delta) r, we have r <= r_1 <= l. If |u| >= delta rho l/2 there, then |nabla V| <= C l^(-3/2), over a length of at most l: together at most C l^(-1/2).
- Where t > (1-delta) r and |u| < delta rho l/2: by (F5) u falls outward, and a ray that leaves this zone never comes back to it. Where gamma < 2 the slope of f is at most sqrt3/2 + o(1), so u falls at a rate of at least 1/10. So this part is at most C (rho l)^(-1/2) times 10 Int du/(1+|u|), that is C (rho l)^(-1/2) log l.

**Step 3. So on the large scale the slice is level.** Measure lengths in units of l: x = l X, F(X) = f(l X)/l. By (3), q -> 1 in measure on |X| > rho. So gamma -> 1 and dF -> 0 in measure there. The slopes are at most 1 + o(1), so a subsequence of F goes to a constant c, locally uniformly on |X| > rho. Do this for rho = 1/2, 1/3, ...: F -> c away from X = 0. By (F3) F <= |X| + o(1) for each X, so c <= 0. And f >= 0. **So c = 0.**

**Step 4. But it cannot be level.** If l = r_1 for infinitely many n, then F = 1/2 at a point with |X| = 1, and c = 0 is false. So l = T_n from some n on, and f < r/2 for r > T_n. Now put a floor under S. Take

    w(2) = 0,   w' = C(s)/sqrt(s^4 + C(s)^2),   C(s) = C_0 + mu s^(1-k)/(1-k),   k = 0.4, mu = 0.02,

with C_0 such that w(infinity) = 0.95. In flat space its bending is exactly mu s^(-2-k) > 0. By (F4) the field changes the bending of W(x) = T w(r/T), in the same units, by at most C T^(-1/2) s^(-2-k): the slices t = const start even at t = 0 and have bending at most C t r^(-5/2). So for large T, W bends the right way for r >= 2T, also when shifted down by a constant. f >= W at r = 2T and far out. At a lowest negative point of f - W the two bendings would contradict each other. So f >= W for r >= 2T, and F >= w(4) = 0.45 at |X| = 4. This contradicts c = 0. **QED**

**Remarks.** (a) One late slice is enough. Nothing is followed in time. (b) Nowhere is the pull constant on spheres. Angular momentum does not enter. A boosted far end only changes the value of E. (c) For an ordinary hole (F3) fails. The same steps then show only that late slices become level on the scale T, which is true. (d) The theorem does not need the new papers to have examples: round clouds of cold matter whose singular point is seen from far have Schwarzschild's far zone and a last light. ECS1 found the meeting by numbers in all 31 such clouds that it ran.

## 3. Why the papers' space-times have such a far zone

All of this is for the broad class of Paper I ((6.1), p. 36), which contains the strong classes. Take the strip of Paper II, Theorem 14.1 (pp. 71-72), in length units with c = 1: g = h/y^2, h = 2 f du dy + sigma_AB (dtheta^A - b^A du)(dtheta^B - b^B du), 0 < y <= Y_g/|u|, and the Cauchy horizon is u = -1. N = grad_h y and L = -d_y are null, h(N,L) = -1.

**The steady frame: V = N + (y^2/2) L.** It is exactly a unit vector, and it is d_t in flat space. Write psi = Hess y(L,L), zeta_A = Hess y(L,e_A), H_AB = Hess y(e_A,e_B), and chi_AB = h(nabla_A L, e_B), all for h. Then

    nabla_N V      = (y^2/2) nabla^h_N L ,   with  h(nabla^h_N L, d_A) = (1/2)(d_A log f + sigma_AB d_y b^B / f)
    nabla_(y^2 L)V = - y^2 psi N + y^2 zeta^A e_A + (y^4/2) psi L
    nabla_(y e_A)V = y [ (H_AB + (y/2) sigma_AB + (y^2/2) chi_AB) e^B - zeta_A N + (y^2/2) zeta_A L ] .

(Checked as identities with numbers, test N8.) A vector of h-length 1 along the sphere has g-length 1/y. So |nabla V| <= C ( y + y^2 |psi| + y |zeta| + |H_AB| + y^2 |chi| ).

- **Finite u, through the last cut.** Stated there: d_y b and the derivatives along the boundary are bounded; psi and d_y sigma, so chi, are O(y^-1/2); the rest of Hess y is O(sqrt y) ((14.1) and item 3, p. 72). So |nabla V| <= C sqrt y, which is C r^(-1/2).
- **Early end, |u| ~ D large.** Measure in units of D. For flat space the sum of the terms is 0. The differences from it carry a factor D^-1/2 (p. 72, item 1; p. 84), down to y = 0 (Lemma 14.3, p. 81; also Paper VI, p. 93). This gives |nabla V| <= C r^(-1/2)/D.

Together: (F2). In the two smoother classes of Paper I, Theorem 6.2 (strong fall-off; data that come from incoming waves) it is even C/(r (1+|u|)).

**Coordinates.** On null infinity take Bondi time and the round angle (II, p. 72: every cut is unit round; I, p. 677). Let u be the null coordinate whose sheets end on the cuts of equal Bondi time. It solves a first-order equation in y whose coefficients are continuous in y and smooth along the boundary, so it comes from ordinary equations along its characteristics. Carry the angle along these sheets. L changes by bounded terms along the sphere, and since Hess y(N, .) = 0 the bounds above stay as they are. Now f = 1 and b = 0 at y = 0, so f - 1 = O(sqrt y), and zeta = O(sqrt y) gives d_y b = O(sqrt y), b = O(y^(3/2)). Put r = 1/y - u/2, t = u + r + 2E log r. This gives (F1). (F3) is the finite last Bondi time (I, p. 18 and p. 677). (F5): with the angle fixed, spacelike means 2 f du dy + |b|^2 du^2 > 0. If du > 0, then -dy/y^2 <= o(1) du, so dr = -dy/y^2 - du/2 < 0. So outward u falls. (F4) is the zone between the first slice and the strip, a problem of bounded time in units of the local radius (II, p. 72, item 1, and p. 73); where the two zones overlap, |u| is about r, and the two sets of coordinates can be blended. To count t from S_0, shift t by a function of size r^(1/2) with matching derivatives.

**Energy.** In the broad class the metric falls off like r^(-1/2), the edge case. Mass and the positive mass theorem still hold there when R has a finite sum (Bartnik 1986; the papers use the same source, II, p. 73). Along an even foliation E does not change: its rate of change is a flux of first derivatives of N K_ij through the far sphere, which goes to 0.

**The bound (F2) is not written there in this form.** What is written gives it in the few lines above.

## 4. Proof of Theorem 2

**Start and go on.** At an even slice the linear operator is Lap - |K|^2. It has an inverse between the usual weighted spaces (fall-off between 0 and 1). So the foliation exists for a short time, N > 0, and all leaves are even Cauchy slices with the same E. Let T_max be the end of the longest such foliation. By Theorem 1, T_max <= T*.

**The far part stays under control until T_max.** Let r_2(T) be the largest r at which f_T >= r/4 somewhere on the sphere. If r_2(T_n) -> infinity for some T_n < T_max, take l = r_2 in Steps 2 and 3: F -> 0, but F = 1/4 somewhere on |X| = 1. Contradiction. So r_2 is bounded. Barriers as in Step 4, from above and from below, give a bound on f_T and |f_T - T| <= C r^(-0.4), for r >= R_0, uniform in T < T_max. The slopes stay below a number less than 1: otherwise shifted pieces of slices would converge to a limit that contains a straight light ray longer than the height range allows (Bartnik's compactness theorem, next).

**The inside must leave every compact set.** Suppose the inner parts stay in one compact set of M. By Bartnik's theorem a subsequence of even slices in a compact set converges to a slice that is smooth and even except along light rays that begin and end on its edge ([Bartnik 1988](https://link.springer.com/doi/10.1007/BF02392297), Theorem 3.8, as quoted and used by [Andersson and Iriondo](https://arxiv.org/abs/gr-qc/9712036), p. 26). Here the edge lies in the far part, where the limit is strictly spacelike. So no such ray exists, and the limit is an even Cauchy slice with far time T_max. The foliation starts again from it, and by the maximum principle it is the same one. So it goes beyond T_max. Contradiction.

**Nothing even from T_max on.** Suppose S' is an even slice as in Theorem 1 with far time T' >= T_max. By the maximum principle no S_T with T < T_max can touch it from below. So all S_T stay between S_0 and S', and their inner parts stay in one compact set. That was just excluded.

**So they run into the singular end.** Take points p_n on the inner parts of S_(T_n) that leave every compact set, and causal curves from S_0 to p_n. They start in a compact piece of S_0, because in the far part t is bounded and speeds are bounded. A subsequence converges to a future-endless causal curve c, and everything in the chronological past of c lies behind the slices. c cannot go to null infinity: there t -> infinity, but behind the slices t is bounded in the far part. Two cases are left.

- *c ends on the Cauchy horizon.* Then all late curvature peaks of Paper I lie in the past of c ((3.3), p. 20), and the curvature along them has no bound ((3.1), p. 18).
- *c goes to the tip.* Then the chamber's clock a goes to infinity along c. A light ray followed back from c cannot leave the chamber's disks sideways (the cones there point outward, p. 17). On every long stretch of a it meets a tide that is not zero in the local unit L(a) (p. 17), and L(a) -> 0. So the curvature in the past of c has no bound, measured in the frame of the chamber's slices. **QED**

There is a general criterion that fits: an even foliation of a vacuum space-time can only break down if |K| or |grad log N| becomes infinite ([Klainerman and Rodnianski](https://arxiv.org/abs/0801.1709)). It is not used.

## 5. Proof of Theorem 3

**The centre datum.** Paper I, Theorem 6.2 (p. 37) has a smooth centre datum with an exact Schwarzschild end, and a regular past (p. 40). Paper II, Proposition 15.2 (p. 91) gives coordinates (t,x) on all of its past, t counted into the past, with S = t + r, u = t - r, H = g - eta. Near |u| << S: H = O(1/S), also after (1+|u|) d_u, r d_r and rotations. Elsewhere |d^k H| <= C S^(-1-k) log S or better. For u very negative the metric is exactly Schwarzschild.

**An even slice at a large time T_0 in that past.** Measure lengths in units of T_0. Then |H| <= C (log T_0)/T_0, and |dH| <= C/(1 + T_0 |u|) near the light cone, C (log T_0)/T_0 elsewhere. So the bending of a nearly level slice is of size 1 only in a shell of thickness 1/T_0. In L^p with p > 3 its norm is at most C T_0^(-1/p) -> 0, the same for all slices of small slope. Far out start from Schwarzschild's own even slices. The equation reads Lap phi = (small terms), in the weighted space W^(2,p). Schauder's fixed point theorem on a small ball gives phi. W^(2,p) lies in C^1, so the slopes are small; phi is smooth. This is S_0.

**Nearby data.** Over the bounded time between the start and S_0 the metric changes little, in weighted norms, when the data change little (local existence in units of the local radius, as in II, section 14.3). Lap - |K|^2 is onto between the weighted spaces that fit; in this topology K falls off like r^(-3/2), so shifts of size r^(1/2) must be allowed. So the even slice survives, by the implicit function theorem, and an open set of data has a first even slice. **QED**

The incoming waves of Paper I, Theorem B come along. Proposition 6.3 (p. 40) works for any neighbourhood of the centre datum, so it works for this one. So there is an open set of incoming waves, with short pulses dense in it, for which the clock starts and stops.

**Not shown:** a first even slice for the other data of Theorem A. Without one there is no even clock there at all.

## 6. Papers V and VI (T4)

| space-times | T1 | T2 | first slice |
|---|---|---|---|
| Paper V, all basins (Theorem B, p. 4; far end Lemma 4.3, pp. 27-29; strip and last cut pp. 32-33; the three ends pp. 34-35) | yes, if there is a first slice | yes, likewise. There whole late slices of the chamber lie after peaks of unbounded curvature (p. 35) | not shown. That paper claims no regular past |
| Paper VI, open set of Theorem 10.1 (p. 91; strip p. 93; three ends p. 94) | yes | yes | yes, for an open part: its reference has a regular past of the kind needed (p. 92) |
| Paper VI, pulses with b < C (finite last Bondi time, Theorem A, p. 2; boundary regularity and early end, Proposition 18.4 and text, p. 212) | yes, if there is a first slice. Also for B < b < C, where part of space-time is black | only "the slices leave every compact set". I did not find a full list of ends | not checked |
| Paper VI, b >= C | no statement: null infinity is complete, (F3) fails. Open. (In round dust the slices stop whether the point is just seen or just hidden) | - | - |

## 7. Closed and expanding space (T5)

Here "even" means: the expansion theta = tr K is the same everywhere on the slice (CMC). The clock is theta itself. If space expands for ever it should fall to 0 (to sqrt(3 Lambda) if Lambda > 0).

> **Theorem 4.** Let space be closed with a negative Yamabe number -s (so it carries no metric of scalar curvature >= 0; closed hyperbolic spaces are such), in vacuum with Lambda >= 0. Let S_0 be a Cauchy slice with volume V_0 and expansion at most theta_0, theta_0 >= 0. Suppose no causal curve after S_0 is longer than a finite L. Then every CMC slice after S_0 has
>
>     theta^2  >=  3 Lambda + (3/2) s / ( V_0^(2/3) m^2 ),    m = 1 + theta_0 L/3  if Lambda = 0.

(For Lambda > 0: m = cosh(aL) + (theta_0/3a) sinh(aL), a = sqrt(Lambda/3).) So the clock stops before it has run down. (For S_0 one can take the first CMC slice itself.)

*Proof.* The constraint gives R >= -(2/3) theta^2 + 2 Lambda. On such a space the least R times volume^(2/3) is at most -s. So volume^(2/3) >= s / ((2/3) theta^2 - 2 Lambda). On the other side each point of the slice is reached from S_0 by a longest, normal geodesic of length at most L. Raychaudhuri's equation bounds the growth of volume along it by m^3, and a tilted slice has less volume than the normal flow. So volume <= V_0 m^3. Put the two together. QED. (In the empty expanding universe with hyperbolic slices the first inequality is an equality: theta = 3/t, volume = t^3 V.)

**An example? SKETCH.** Paper V, Theorem C (pp. 4-5, proof pp. 55-60) sets small collapsing balls into a closed background with k = h and scalar curvature -6. On a closed hyperbolic space take the hyperbolic metric itself for that background: the empty expanding universe. It has no Killing data either, so their gluing should go through. Take Lambda = 0 and one small site. Light from the site crosses all of space in a finite time. No event of the decided part can have all late peaks in its past. So the decided part should end when the light has swept the space, and L should be finite. **Missing:** a bound on the length of causal curves in the thin layer just before the last light and in the core, uniform in the size of the site; and a first CMC slice. The paper speaks only of local observers (p. 5). If the sketch holds, it breaks the conjecture of 1996 quoted in section 12, which says that the clock runs all the way.

**Open:** that the slices there stop at the singular end (the twin of T2); Lambda > 0 when the light does not reach all of space; spaces that can carry scalar curvature >= 0, where the slices should turn round and recollapse; Lambda < 0.

## 8. What "now is the slice of largest volume" does (T6)

- **Before T_max: exactly the even slice. PROVED** (the second reader's argument, which covers all of M). Let S' be any Cauchy slice that agrees with the leaf S_T outside a compact set. Join each point of S' to S_T by the longest normal line. Along these lines the expansion starts at 0 and cannot grow (empty space, or Ric(n,n) >= 0), so the volume they carry does not grow. S' cuts them with a lean of at least 1, no normal line meets S' twice, and every foot lies where S' differs from S_T. So the changed part of S' has no more volume than the part of S_T that it replaces, and as much only if S' = S_T. The rule adds nothing here.
- **From T_max on, with only the decided part of space-time:** by Theorem 2 no regular even slice is left. A largest slice can only lean on the edge of that part, held by the singular end. In flat space with one point such slices exist for every T, with pull C = (T/1.854)^2 (test N1), and they stay under the first light for ever. So every clock would stop when that light reaches it. This is argued from the flat case, not proved here.
- **From T_max on, with more than the decided part:** the future must be given first. That is: which extension, and what sits where the tip was. The papers claim a continuum of smooth vacuum extensions for the same start (I, Theorem 7.2, p. 42; V, Theorem B(4), p. 4). They do not show that any of them holds a complete slice later than the collapse.
- **If a future is given** that is again predictable from a regular slice and asymptotically flat, there is at most one even slice for each T, and small changes of it always lose volume. That is standard ([Bartnik, Chrusciel, O Murchadha 1990](https://projecteuclid.org/journals/communications-in-mathematical-physics/volume-130/issue-1/On-maximal-surfaces-in-asymptotically-flat-space-times/cmp/1104187930.pdf); cited from its summary). If a singular line goes on in that future, uniqueness is open.
- **What the rule cannot decide:** which of the futures happens, and whether the singular end is over after one moment. That is the same answer as in ECS1.

## 9. Hostile questions

- *No first slice, then (T) is empty?* It is there for an open set (Theorem 3). For the rest (T) says: if there is a first slice, the clock stops.
- *Could the slices stop for another reason?* Theorem 2: they can only stop by leaving every compact set, and there are only three places to go.
- *Slices that are not Cauchy, other topology?* Handles do not matter in Step 1, only a compact inside. Slices with a second complete end are not covered. Slices that run into the tip are incomplete; they are not covered and must not be. In flat space they exist for every T, and there the engine fails: b = 0.707 sqrt(C) with mass 0 (test N2).
- *Boost, angular momentum, radiation that makes the pull uneven?* See remark (b). Test N4 shows a pull that grows outward; the proof does not mind.
- *Weak fall-off, what is far time then?* It is counted from S_0 along the end. Only f -> T is used.
- *Would it also forbid late slices at a hole?* No, remark (c).
- *Is the Cauchy horizon a wall that even slices avoid?* Such walls must contract ([Eardley and Smarr 1979](https://doi.org/10.1103/PhysRevD.19.2239)). This one is an outgoing light cone.
- *The weakest step?* (F2), the bound near the last light all the way from the early end to the last cut. It rests on long estimates of Paper II that nobody outside has checked, as far as I know. Next: the list of ends in Theorem 2. If Paper II fails, Theorem 1 still stands, but without vacuum examples. Among my own steps I would look first at the change of coordinates in section 3 and at the short proof of Theorem 3.
- *Quoted at second hand?* Yes. I could not open Bartnik's papers of 1984 and 1988. I used his own surveys of [1984](https://maths.anu.edu.au/files/4-CMAProcVol5-Bartnik.pdf) and [1987](https://maths.anu.edu.au/files/CMAProcVol12-Bartnik_2.pdf) (theorems on pp. 38-41) and a later paper that applies them.

## 10. Taken from the papers, unchecked

| used for | what | where |
|---|---|---|
| (F1), (F2), (F5) | strip, its bounds, through the last cut | II, Theorem 14.1, pp. 71-72; section 14.5, pp. 84-85; V, p. 33; VI, p. 93 |
| (F2), (F4) at the early end | differences carry a factor D^-1/2, down to y = 0 | II, p. 72 item 1, p. 73; Lemma 14.3, p. 81; p. 84; V, pp. 27-29, 33; VI, p. 93 |
| (F3) | finite last Bondi time in every direction | I, pp. 18, 677; V, Theorem B, p. 4; VI, pp. 2, 91 |
| ends of causal curves | tip, horizon, null infinity | I, pp. 17-18, 677, 719; V, pp. 34-35; VI, p. 94 |
| curvature behind the slices | (3.1), (3.3); disks, outward cones, tide | I, pp. 17, 18, 20; V, p. 35 |
| first slice | regular past of the centre datum | I, pp. 37, 40; II, Proposition 15.2, p. 91, section 14.3; VI, p. 92 |
| T6 | many futures; nothing can be added at the tip | I, p. 42, p. 19; V, p. 4 |

From older work: the positive mass theorem ([Schoen and Yau 1979](https://doi.org/10.1007/BF01940959), [Witten 1981](https://doi.org/10.1007/BF01208277), Bartnik 1986), Bartnik 1988, standard elliptic theory.

## 11. Tests (signs and constants only; they prove nothing)

[ecs2_tests.py](ecs2_tests.py), [output](ecs2_tests.out), [sabotage](ecs2_sabotage.out). All lines pass. Here M is the mass.

| test | found |
|---|---|
| N1 known answers | 1.8540747 sqrt(C); 1.2990381 M^2 at 1.50000 M; slowing by e in 1.83715 M |
| N2 the engine, 15 regular round slices | b = M/2 to six digits on each (in the round case the bound is sharp); a <= 3.69 M, under 4M, and a <= 8b. Flat slice held at a point: b = 0.707 sqrt(C) with mass 0, so the bound fails there, as it must |
| N3 identity (2) | 40 random graphs in random metrics: miss 7e-12 |
| N4 outgoing radiation (Vaidya) | slice even to 4e-11; the pull grows outward from 4.0 to 10.1 and 14.4 M^2 |
| N5 exact linear wave without symmetry | slopes fall like 1/r near the light cone. Along each ray, over a part that is not steep, their sum falls like 1/T (87.4/T, 90.2/T, 91.0/T for T = 100, 400, 1600), as Step 2 needs; along parts that follow the wave it does not fall |
| N6 the floor of Step 4 (added) | bends the right way everywhere; 0.450 T at r = 4T. My first floor was wrong near 2T; this test caught it |
| N7 slope for gamma <= 2 (added) | at most 0.8660 |
| N8 the frame V (added) | a unit vector; constant in flat space; the three lines of section 3 hold as identities (miss 2e-41); its derivative falls like y when h has first derivatives at the boundary, like sqrt(y) in the rougher class |
| sabotage: two signs turned round | both seen (N2 and N3 miss) |

## 12. Has it been said before?

**The idea, yes. A proof, or these space-times, not found.**

- [Beig and O Murchadha 1997](https://arxiv.org/abs/gr-qc/9706046), p. 2, report the hope of Moncrief and Eardley (Gen. Rel. Grav. 13, 887, 1981): even slices with proper time far away can be followed to any late time, whether or not singular ends form.
- **Bartnik's problem list** ([1989](https://maths.anu.edu.au/files/CMAProcVol19-Bartnik.pdf), p. 256) says that such a theorem for large data would imply "the absence of globally naked singularities". (T) is this sentence turned round, with the new papers put in. So the link is not new. No proof is given there.
- Eardley and Smarr 1979, dust: in some clouds even slices reach the singular point before they have covered the outside. Known for matter, then, since 1979.
- [Rendall 1996](https://arxiv.org/abs/gr-qc/9606049), p. 4, conjectures for closed vacuum spaces that CMC slices run through all values, and says himself that singular ends which can be seen could break this. [Andersson's survey](https://arxiv.org/abs/gr-qc/9911032) knew no vacuum counterexample. [One with dust](https://arxiv.org/abs/gr-qc/9710053) exists, and [vacuum universes with no CMC slice at all](https://arxiv.org/abs/2407.21524).
- None of the six papers mentions maximal slices or this hope (text search). Nothing on it since 30 December turned up in four searches; the [page of Paper I](https://www.alphaxiv.org/abs/2612.cosmic-censorship) listed no outside check.

## 13. Expected before, and found

| | odds for PROVED | found |
|---|---|---|
| T1 | 0.72 | proved |
| T2 | 0.45 | proved, given the papers |
| T3 | 0.45 | proved, given the papers, for an open set |
| T4 | 0.50 | T1 and T2 yes; first slice only for Paper VI |
| T5 in some class | 0.45 | conditional theorem proved; example a sketch |
| the papers state the far-zone bound as I need it: 0.6 | | not in that form, but what they state gives it in a few lines |
| somebody said (T) before: 0.3 | | the implication, yes; not a proof |

## Limits

One reader, one night, by hand. The proof leans on more than a thousand pages of which I read the parts named above. T_max has no number. Nothing is said about what comes out of the singular end. A second reader should start with section 3, the far part in section 4, and section 5.

Run again: `run_all.sh` (about one minute, one process).

Termination line: ECS2; information only; adopts nothing; moves no gate word.
