# A nonzero witness for the moving slice

The direct proof target is now [Astra63.Moving.actionToInfall](../../astra_63_push/Moving.lean). The following is an analytic example for the nonvacuity job in [01_TASKS](01_TASKS.md). Formalize the instantiation in your own lane. This example is deliberately independent of the fitted grid.

Let s ∈ [0,1/25], u = 1−s. Use the exact rationals

    b = 200,  x = 112,  T = 120,  δ = 1
    p = 1/(b² x² + 1),  q = T−1−3/4−x²p
    h = 3−u,  S = −h/b²,  D = −1/b²
    z = −u²+u³/4,  v = 2u−3u²/4,  a = −2+3u/2
    C = q−u z,  Q = C + x²u²p
    U = 0,  Φ = −T s,  A = S+T s
    At = T−1/b²,  Ur = 0,  f = 1−1/(b²T).

Here v and a are derivatives of z. U is the inward clock velocity. A denotes θₜ on the slice and At in the theorem is the spatial derivative of A at zero. One local clock extension is θ(t,s) = t A(s). It has U = θₛ = 0 at t = 0 and ∂ₜU = A′ there.

1. Both variation directions vanish identically. Indeed h+b²S = 0 and p/(1−p) = 1/(b²x²). Consequently the path is constant in its parameter, the rate is zero, |p| < 1, and the first variation vanishes. The density h ≥ 2 and p > 0. To supply the derivative of W, use the integral from 0 to y of w(t) = t/(1−|t|) and the fundamental theorem on |y| < 1. A global differentiability claim at ±1 is unnecessary.
2. Differentiate z twice. Direct substitution gives u v−z = u²(3−u). Both C and Q exceed q throughout. Q(0) = T−1 and the gap 3/4+x²p < 0.751. The inner C is strictly positive.
3. For a sign test change p alone to −p. Recompute Q and q consistently to retain the mass identities. The p residual becomes −2/b². Use a nonzero variation to show loss of stationarity. Merely observing that f is still above 99% would miss the failure.

This checks the local premises. The affine potential only supplies the required gradient at s = 0. For a separate interior Poisson check replace Φ by the primitive of −(1+Q)/u², set A = S−Φ and recompute At. All slice identities survive. Neither construction gives time evolution or certifies a physical grid solution.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
