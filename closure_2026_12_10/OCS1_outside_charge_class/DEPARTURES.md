# OCS1 departures

- **D1 (implementation, before any word was read).** The first run stopped on a sympy error in the F2' class line. In
  the second run the F2' emptiness reduction did not simplify, because a pattern substitution failed to match. Both were
  fixed in the code: the class is now read by `.has()`, and the reduction is taken as Es - xin*Ex/sigma, which is the
  xi_int equation used on shell. No criterion changed. Only the final run's outputs are kept.
- **D2 (disclosed).** F1's EMPTY word is carried, not computed: form B and MUT2 switch the law on, per FLH1 KJ and ZBS2.
  The MUTATE run still carries "non-empty" for the law-off-clock F1. That run tests whether the class word flips. It does
  not test emptiness: by FLH1 L4 a law-off-clock frame would read EMPTY. So the MUTATE "DERIVES BOTH" only shows that the
  routine bites. It is not a reading of a member.
- **D3 (disclosed).** The Lean emptiness theorems for F2 and F3 are lattice skeletons: one difference step and one
  explicit Euler step. The general statement is the sympy output: the F3 frame equation is P_t + v P_x = 0, and the F2
  multiplier equation is B = 0.
