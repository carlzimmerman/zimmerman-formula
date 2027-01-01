# OWH17, claims B and G: the motions counted by hand, for any W, and the books

**Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.**

The action is in [FROZEN_CRITERIA.md](FROZEN_CRITERIA.md), section 2. c = 1. The slice is closed (a box). i = 0 is loose charge, k = 1..n are halos. rho_i is the calm charge of kind i per volume, nu_i its mean. W may be **any** function of the slopes D chi_0 ... D chi_n: no property of it is used before step 7.

**1. The clock's rate goes into one letter.** a_m = D_m N / N, so N (D_m y_i + y_i a_m) = D_m (N y_i). Write Y_i = N y_i. A calm bit of kind i adds - m y_i N dt = - m Y_i dt. Everything that belongs to the push is then

    Int dt Int sqrt(h) { Sum_i [ D^m chi_i D_m Y_i - (rho_i - nu_i) Y_i ]  -  N W }.

N stands in front of W and nowhere else. (The zeta term makes nu_i even; its partner says that Y_i has no mean.)

**2. Each pair can be solved on a slice.**
- Vary Y_i: D^2 chi_i = -(rho_i - nu_i). No N, no W, no other kind, no rate of change. The right side has no mean, so D chi_i exists and is the only one.
- Vary chi_i: D^2 Y_i = D_m (N W_i^m), with W_i^m the slope of W with D_m chi_i. The right side is a divergence, so Y_i exists and is the only one without a mean. For i = 0 that slope holds every halo's pull.
- Both use the inverse of D^2 alone. In the second-order action the Y-Y part is nil and the chi-Y part is D^2, so W's second slopes never have to be inverted. It does not matter whether W is convex.

**3. Put back.** Y_i stands in the action once, with a factor that is nil by step 2. It drops out. What is left of the push is

    - Int dt Int sqrt(h) N W( D chi_0, ..., D chi_n ),   chi_i fixed by h and by where the bits are.

No N inside W, no speeds, no momenta. This is linear in N.

**4. Gravity and the helper.** Let V = D_m Lam^m. Then N k_ij = (1/2) d_t h_ij - D_(i N_j) - h_ij V. With the momenta pi^ij = sqrt(h) (k^ij - h^ij k)/(16 pi G),

    S = Int dt { Int pi^ij d_t h_ij + Sum p dx/dt - Int [ N C + N^j C_j + 2 pi V ] },
    C = 16 pi G (pi_ij pi^ij - pi^2/2)/sqrt(h) - sqrt(h)(R3 - 2 Lambda)/(16 pi G) + sqrt(h)( energy of the bits + W ).

N, N^j and Lam^m are all multipliers. Lam^m says D_m (pi/sqrt(h)) = 0: **k is even** on each slice.

**5. The count, per place.**

| | |
|---|---|
| h_ij and pi^ij | 12 |
| C_j = 0, and the freedom to rename places on a slice (W is built from h and scalars, so C_j renames everything) | - 2 x 3 |
| C = 0 and "k is even": two conditions that fix each other's multipliers (step 6) | - 2 |
| left | 4 = two gravity waves |

Each bit adds 6 numbers, its 3 motions. The push adds none, neither for loose nor for settled charge, at any size of the ripple.

**6. The two conditions stay true, and N and V are fixed.** Let C[M] = Int M C and K[l] = Int l pi, l without a mean.
- K[l] stays nil if Int sqrt(h) l (L N) = 0 for all such l. So **L N is the same everywhere**:
  L N = - D^2 N + N [ k_ij k^ij - Lambda + 4 pi G ( E + S of the bits + Sum_i P_i.W_i - 2 W ) ] + 4 pi G Sum_i [ P_i.D Y_i + 3 nu_i Y_i ], P_i = D chi_i. Y_i is linear in N (step 2), so this is a linear equation for N.
- C[M] stays nil if B N + L^T V = 0, B(M, N) = {C[M], C[N]}. B is not nil where charge moves. It changes sign when M and N change places, so <N, B N> = 0. That is just what V needs to exist.
- Together: the matrix ((B, L), (- L^T, 0)). Its inverse needs the inverse of L only, **whatever B is**. C has one condition more than K (the even one), so exactly one zero is left. It is the clock's pace.
- With OWH12's clock the lower right corner is not nil and L is missing. There B alone decides, and half a motion is left over on a stream.

**7. Where W comes in at last.** It changes the number in L, and B. It cannot add a motion. It can spoil the answer for N only if it is as strong as gravity itself. That is claim E, not this count.

**8. What would break it** (the sabotages):
- y_0 without the clock's rate. Then D_m (N D^m chi_0) = - N (rho_0 - nu_0), so chi_0 holds N, W is no longer linear in N, and N is no multiplier. One motion too many, half a one on a stream with the even clock.
- A free flux P_i in the place of D chi_i. Then W's slope at P_i equals D(N y_i)/N: N again stands inside W.
- A W that holds a slope of N or a speed.

**9. Kinds without charge.** rho_k = nu_k = 0 gives D^2 chi_k = 0, so D chi_k = 0 on a closed slice. W is then the W without that kind. Y_k need not be nil, but no bit feels it. So n is no number of the theory.

**10. The books at a touch (claim G).** A bit's term in the action is Int pi_m dx^m with pi_m = p_m + m (f y_i + kap) n_m. At a touch the lines meet in one point. The action does not change when that point is moved only if Sum pi_m is the same before and after. Along n this is energy, with the field's share m f y_i; across n it is momentum.
- Kind and state may change. No equation says that a kind's charge is kept: step 2 holds on each slice for whatever charge kind i has then.
- **The field takes exactly what the bits give.** If delta rho_i of each kind changes at one moment, D^2 delta chi_i = - delta rho_i, and the field's energy changes by Int N W_i.D delta chi_i = - Int D_m(N W_i^m) delta chi_i = - Int Y_i D^2 delta chi_i = Int Y_i delta rho_i. That is the sum of m (Y_j - Y_i) over the bits that went from i to j.
- Gain and loss lie at different places. What is left of C at a place has no sum over the slice, so the helper can take it up (step 6: L^T V has an answer for just such a right side). If the bits do not pay, the sum is not nil and there is no answer.
- Action and reaction: the force on all bits is the flow of one stress, for any W that knows only the pulls' lengths and angles ([owh17_algebra.out](owh17_algebra.out)). So what loose charge gets, the halos lose.

**Checked by program:** steps 1 to 3 in the full static round action for an unnamed W ([owh17_algebra.out](owh17_algebra.out)); steps 1 to 3 and 5 in exact numbers for random W without meaning, 1 to 5 kinds, at rest and streaming ([owh17_patch_count.out](owh17_patch_count.out)); steps 6 and 10 on boxes with lumps that move ([owh17_box.out](owh17_box.out)).

**Not shown:** that the full equations always have an answer; anything about black holes or a slice that ends; quantum corrections.

Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
