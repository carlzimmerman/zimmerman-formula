# FMC2 frozen criteria: W-C1, is form C's law-clock geodesic on the cosmic web?

- **Committed alone,** before any script of this lane and before any number it forms.
- **The ask.** The owner typed "Yes, run W-C1" in this session's chat on 2026-12-05. The programme is form C (owner
  decision b3f427e8c7). The first lane was FMC1 (f0fd88247b / 006ec0baa5), and its addendum is d3e6c006a0.
- **Coordination.** The lead session holds FMC3 (W1, the zero-mean phantom's compensation). It also carries form C v0's
  quadratic health and degree-of-freedom count inside its DOF1, as information. This lane does not grade those.
- kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B stays adopted. The cold field is a field, never a particle.
  Adopts nothing. No download.

## 1. The question

FMC1 named W-C1 as decisive. If the law-clock stands on the cosmic web, two things follow there:
- the law switches on, enhancing growth;
- the barrier U switches on, expelling the cold field.

This lane asks, for form C version 0 (FMC1 section 1: I0 = 0, the v3s law sector, S_bar with S(y) = y^2 / (1 + y^2)):
1. Linear order about FRW: is the law-clock's acceleration A zero on every scale and for every mu_K?
2. Beyond linear order: is the geodesic state (Q = 1, P = 0, lambda = 0) an exact solution wherever the clock's
   congruence is single-valued?
3. v0's barrier near A = 0: how large is its quadratic term against the law sector's own A^2 term, and when in
   cosmic history does it change that term's sign?

## 2. Method

**Reduced linear Lagrangian (sympy).**
- Use Newtonian gauge, ds^2 = -(1 + 2 Phi) dt^2 + a^2 (1 - 2 Phi) dx^2, with the khronon tau = t + chi.
- The quasi-static web is far above L*, so gamma_L = 0.
- Q, delta Q and A are derived from the metric, not assumed (KA-metric). The expectations are
  delta Q = chi-dot - Phi and A_i = -d_i delta Q.
- The P sector is maximised at small |P|. W(p) = p^2 / (2K) + O(p^3) gives P = A / K and a contribution
  A^2 / (2K). sympy derives this from PAPER70's W.
- The barrier at small A: -rho_s U with U = (v_b^2 / 2) S(|A| / a_b). Its quadratic piece is -rho_s v_b^2 S''(0) / 4 x
  A^2 / a_b^2, which for S = y^2 / (1 + y^2) is -rho_s v_b^2 A^2 / (2 a_b^2).
- The clock's quadratic Lagrangian is mu_K^2 delta Q^2 / (2K) + (1 - kappa_U)(grad delta Q)^2 / (2K), with
  kappa_U = 4 pi G rho_s-bar v_b^2 / a_b^2 for v0.
- Its Euler-Lagrange equation in chi is d_t(a^3 rho_Q) = 0. In Fourier space,
  rho_Q,k = [mu_K^2 + (1 - kappa_U) k^2 / a^2] delta Q_k / K.

**The exact state (sympy).** Q = 1, P = 0, lambda = 0 is substituted into E1-E3 of PAPER70 with the blend
(F'(0) = 0) and into S_bar. Each must vanish identically, and the clock's stress tensors (T^Q, T^W, T^P and the
barrier's) must vanish, so that E4 is GR + matter + Lambda.

**kappa_U(z).**
- rho_s-bar(z) = Omega_c rho_crit (1 + z)^3, with Omega_c = (5.41 / 6.41) Omega_m, Omega_m = 0.3153 and H0 = 67.4.
- v_b = v*(0) on each footing.
- a_b = a0 / 100 is graded. a0 / 10 and a0 / 1000 are reported beside it.

## 3. Words (per footing where a0 enters; the first two are footing-free)

| part | word | condition |
|---|---|---|
| L1 linear | **GEODESIC AT LINEAR ORDER FOR EVERY mu_K >= 0** | sympy's linear equation is d_t(a^3 rho_Q) = 0 with rho_Q,k proportional to [mu_K^2 + (1 - kappa_U) k^2 / a^2] delta Q_k, and the bracket is nonzero for every k > 0 when kappa_U < 1 (so delta Q_k = 0 from smooth initial conditions) |
| L1 linear | **DEGENERATE AT k_0** | kappa_U >= 1, giving a zero of the bracket at k_0 = a mu_K / sqrt(kappa_U - 1) |
| L1 linear | **NOT GEODESIC** | any other outcome |
| L2 exact | **THE GEODESIC STATE IS EXACT WHILE SINGLE-VALUED** | every substitution of section 2 vanishes identically |
| L2 exact | **NOT EXACT** | any substitution fails; it is named |
| H v0's barrier | **V0'S BARRIER KEEPS THE CLOCK'S A^2 SIGN** | kappa_U(z) < 1 for every z in [0, 1100] at a_b = a0 / 100 |
| H v0's barrier | **V0'S BARRIER FLIPS THE CLOCK'S A^2 SIGN AT z = z_1** | z_1 is where kappa_U(z_1) = 1 |

The H word is a statement about the quadratic coefficient only. Whether a flip is a ghost, a gradient instability or a
strong-coupling point is DOF1's question.

**Lane word.**
- If L1 reads GEODESIC (with v0's kappa_U, or with the quartic-onset barrier S = y^4 / (1 + y^4), for which
  kappa_U = 0 exactly) and L2 reads EXACT, the lane word is **W-C1 CLOSES AT LINEAR ORDER: THE WEB STAYS LAW-FREE AND
  BARRIER-FREE; THE LAW CAN SWITCH ON ONLY WHERE THE CLOCK'S CONGRUENCE FOLDS**. Which barrier the word holds for is
  named.
- Otherwise the lane word is **W-C1 STAYS OPEN**, with the failing part named.

## 4. Checks (any failure means NO VERDICT, with the would-be words printed)

| check | what it must show |
|---|---|
| KA-metric | delta Q and A_i, computed to first order from the metric and tau with sympy, equal chi-dot - Phi and -d_i(chi-dot - Phi) |
| KA-W | the series of PAPER70's W(p) to second order is p^2 / (2K), and max over P of [P A - W] at small A equals A^2 / (2K) (sympy) |
| Twin T-sign | with mu_K^2 replaced by -mu_K^2 in the reduced Lagrangian, the bracket vanishes at k = a mu_K, so L1 reads DEGENERATE (bites) |
| Twin T-kappa | with kappa_U set to 2, L1 reads DEGENERATE at k_0 = a mu_K (bites) |
| Second route (numeric) | for 4 modes (k = 0.01, 0.1, 1 and 10 per Mpc) and mu_K in {0, 0.1, 1} per Mpc, integrate the linear chi equation through matter domination (a from 1e-3 to 1) with Phi(t) from linear dust growth. Start at delta Q = 0: max \|delta Q\| / \|Phi\| must stay <= 1e-10. Start at delta Q = 1e-6 Phi: a^3 rho_Q must stay constant to 1e-8 |

## 5. Information (sets no word)

- What L1 / L2 imply for:
  - where the barrier sits (inside folds, not at 100 r_M);
  - linear cosmology (P9's, exactly, at linear order);
  - FMC3 (W1).
- The "fold layout" this suggests for a next lane: the law inside the fold radius, the cold share outside, the
  phantom compensated at the fold. It is stated as a hypothesis only.

## 6. Review and outputs

- **Review.** An independent Opus subagent, at medium effort, reads the script and the derivation against these
  criteria and PAPER70. Its findings are D1... in `DEPARTURES.md`.
- **Outputs:** `fmc2.py` -> `fmc2.out` / `fmc2.json`, log `run_fmc2.txt`, `RESULT.md`.
- **Compute:** one process, nice 17. Seconds to minutes.
