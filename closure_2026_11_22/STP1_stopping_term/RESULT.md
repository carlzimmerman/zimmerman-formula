# STP1 RESULT: the stopping term (2026-11-22)

Scratch theory lane, untracked (commit freeze until Gaia DR4); nothing committed or pushed; nothing downloaded; no
existing file edited. Criteria `FROZEN_CRITERIA.md`, sha256
44939f913b225165ff1b28f266192ca8a360060e3602d16cdfcbff6e4fb61101, frozen 2026-11-22T16:35:48Z (UTC) after INVENTORY.md
and before any script or number. Four amendments (`AMENDMENTS.md`): A1-A2 before any T6 number (set-up and step-rule
fixes), A3-A4 POST HOC. Cold dark energy is a gravitating field component, never a particle. Footings canonical
a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled; every word below is the same on both footings.

## 1. Words

| class / test | word (canonical = alt) |
|---|---|
| **Lane** | **NOT CONSTRUCTIBLE (payment)**: no action term with a dark-energy scalar pays the count switch through the field equations; T6 **NO VERDICT** as frozen (KA-C fails) |
| C-A mu_K(n)^2 F(psi) | **ALREADY CLOSED** (DEX1 (i)): psi takes 0 of the step |
| C-B Theta(n-k) g U(psi), U(psi_sw) != 0 | **ALREADY CLOSED** (DEX1 (i)): an explicit step, not an exchange |
| C-B0 costless switch | **NOT CONSTRUCTIBLE** (section 3) |
| C-C a0 -> a0 exp(beta Theta psi) in W (the sink) | exists and healthy (T1, T2', T3, T5 PASS at beta <= 250); pays nothing (step theorem); sink 2e-15 to 4e-13 of the oscillation energy per Hubble time: **NEITHER PAYS NOR STOPS** (T6 graded NO VERDICT) |
| C-D heavy new scalar | **ALREADY CLOSED** (MBS1 D5, second carrier) |
| T4(b) momentum part at R_k | **SIZED, NOT NEGLIGIBLE**: Pi = 0.490-0.497 |
| T6 CONTROL / TERM (ungraded) | DOES NOT STOP, 0/8 per footing (f_osc 0.09-0.31) |
| T6 positive control (friction, not a term) | STOPS OFF THE LAYOUT (stops 15-16/16, holds 2/8 per footing; D_k 0.88-1.86) |
| MUTATE | M1 DOES NOT BITE (T2' fails as planned, its T6 run is numerically unstable); M2 BITES (ghost, T3); M3 BITES (exchange 0); Lean twin fails |

Said plainly:
- **The switch cannot be paid by a field it does not touch at the event.** At a count step, every field's canonical
  data are continuous. So psi's energy is continuous too, and the whole jump is Delta E = N^2 K (1/(m_in F_in) -
  1/(m_out F_out))/2 + g U_in(psi_sw), taken at fixed data. psi's share is exactly 0 (sympy; Lean S1).
- **The costless switch fails.** It needs m_in F_in(psi_sw) = m_out F_out(psi_sw) and U_in(psi_sw) = 0 at every event.
  - As galaxies grow, psi at the front sweeps a range. On that range U, U' and F' must all vanish, so the gate exerts
    no force there (sympy). psi then never leaves the range, nothing is paid, and the stiffness stays mu_out.
  - Where psi does leave the range, the switch is keyed on psi, not on the count. That is a depth key, MBS1 D6
    (closed).
  - For a light dark-energy psi the range must also hold the cosmic roll. The paid deformation is only
    Delta psi_pay = 4e-8 to 3e-7, while the roll is >= 8e-5 per 0.1 Gyr at 1 + w = 6.3e-5 (more than 250 times
    larger). The window needs 1 + w <= 1e-11 (1 Gyr) or 1e-13 (10 Gyr), against DEX1's rolling floor of 6e-5.
  - A light field's tail puts psi(R_k) at 0.25-0.32 of its central value.
- **The sink is too weak, whatever the coupling.** C-C couples psi to the held sector through a0. The term is healthy
  and passes the static law, and the record's other lines hold up to beta_max = 253 / 250. The cosmic drift of a0 sets
  that bound; the local bound is 3e4 to 2e5.
  - The scalar source is (a0^2/K)(w - wstar) = -(a0^2/K)(s^3/3 + s^4/2 + ...).
  - Monopole radiation removes dE/dt = -2 G beta^2 Sdot^2 / c^5. Over a Hubble time, at beta_max, that is 2e-15 to
    4e-13 of the held oscillation energy.
  - The static distortion grows as beta^2 too. Their ratio does not depend on beta and is about (T_dyn/t_H)(c/v), so
    no window opens.
- **Momentum part.** The front pressure Delta L(R_k) is 0.49-0.50 of the weight of a column of held charge of height
  R_k. Deep in the regime it tends to 1/2. This momentum non-conservation is not small, and no term here carries it.

## 2. The action (one line)

    L = L_ACT2[mu_K(n)^2 F(psi)] - Theta(n-k) g U(psi) - W(|P|; a0 e^{beta Theta(n-k) psi}) + (c^4/16 pi G)(psi_t^2/c^2 - |grad psi|^2) - V(psi)

Key equations (`stp1_derive.out`, residuals 0):
- Noether: d_t N + div(N v) = 0, with N = m2 F(psi) h/K + div P. Residual 0 in 3D for arbitrary m2(t,x), gate, F, U, V
  and W.
- psi equation: (c^4/8 pi G)(lap psi - psi_tt/c^2) = m2 F' h^2/(2K) - g Theta U' - V' - dW/dpsi. Residual 0.
- Energy (1+1D, off shell): d_t e + d_x S = -dL/dt|explicit - Sum q_t EL_q. Residual 0. All non-conservation sits in the
  explicit gate.
- Static law: s^2 + s y - y = 0 has one positive root (lawS_unique), with a0 -> a0 e^{beta psi}.
- n = 0: the gated terms vanish, so the action equals the adopted one (difference 0). An ungated F is not identical: it
  leaves mu_out^2 (F - 1) h^2/(2K).
- W(p; a) = (a^2/K) w(s) >= 0 for every a > 0. The chi kinetic coefficient is positive.

## 3. Numbers (`stp1_numbers.out`)

| item | canonical | alt |
|---|---|---|
| beta_max (local / cosmic) | 3.4e4-1.9e5 / 253 | 3.1e4-1.8e5 / 250 |
| T3 2nd variation, min det / (W_pp grad) | 0.9969 (PASS) | 0.9956 (PASS) |
| T5 Omega_exch, xi_eq, \|Delta sigma\| | 9.6e-12, 5.3e-12, <= 3.1e-10 (PASS) | 9.8e-12, 5.4e-12, <= 3.2e-10 (PASS) |
| Pi at R_k | 0.490-0.496 | 0.491-0.497 |
| Delta psi_pay; tail psi(R_k)/psi(0) | 4.1e-8 to 3.1e-7; 0.26-0.32 | 4.5e-8 to 3.1e-7; 0.25-0.32 |
| chains known answer (DEX1 LCDM row) | PASS | PASS |

## 4. T6 shell runs (`stp1_shells_*.out`; A3 re-runs `stp1_shells_A3_*.out`)

Self-similar cold dust (500 shells) falls from turnaround with Plummer baryons. Each shell switches to held at its first
apocentre after the k-th centre passage. Runs go to t0, 16 cells per arm.

- **Known answers.** KA-S passes (static held law: 9.7e-12). KA-E fails as frozen in one CONTROL cell (0.01003 against
  0.01) and passes under A3 (max 4.2e-3). **KA-C fails** as frozen and under A3: R2/R1 0.63-1.40, and R1 lies beyond the
  turnaround radius. The pre-switch dust stage gains energy through the centre. So T6 is **NO VERDICT**. A one-cell
  A4 diagnostic did not fix it.
- **Ungraded, A3 (the frozen arms give the same words).**
  - CONTROL: f_osc 0.11-0.31, 0/16 stop. The time-averaged D_k is 0.53-1.32, and 11/16 cells sit in the band while
    still oscillating.
  - TERM: f_osc 0.09-0.26, 0/16 stop. Its recorded loss, 0.02-0.83 of the held kinetic energy, is an artefact of the
    s = 0.999999 clip (A4).
  - PC (friction, not a term): f_osc 0.005-0.026, 16/16 stop, but only 4/16 hold. D_k reaches 1.86, because unswitched
    dust and over-filling put too much charge inside R_k.
  - Switch work in the runs: +10.6 to +26 M_b v_f^2 per galaxy. That is above ACT2's 3.3-10.2, because the dust arrives
    moving.
- The clip fraction is <= 0.76 % of held shell-steps in every graded arm, so no cell is NOT EVALUABLE.

## 5. Limits and caveats

- Newtonian order and spherical symmetry. The covariant form is not derived. The beta_max local kernel uses r >= 0.05
  r_M on point-mass baryons (log-sensitive near the centre); the cosmic line binds anyway.
- The positive-control result (a sink would stop the charge but over-fill R_k) is ungraded and rests on a dust stage that
  fails KA-C.
- Compute: derive ~2 s, numbers ~1 s, shells ~6 min (frozen) + ~10 min (A3) + one A4 cell, on 12 CPU cores at nice 19.
  Memory was under 1 GB. No GPU.
- Lean `STP1.lean` (S1 costless iff c = d = 0; S2 source identity; S3 Rayleigh sink non-positive) compiles. The twin
  `STP1_MUTATE.lean` (S3 with Gamma = -1) fails, as it must.

Files: INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md, stp1_derive.py/.out/.json (+ _MUTATE),
stp1_numbers.py/.out/.json, stp1_shells.py (frozen) and stp1_shells_A3.py (post hoc) with .out/.json per arm,
stp1_shells_A4.py (one-cell diagnostic only), stp1_sink_estimate.py/.out, STP1.lean, STP1_MUTATE.lean, compile*.txt,
run_commands.txt, run_shells_frozen.txt, run_shells_A3.txt.

Adopts nothing. Nothing committed. kappa = 1/2 FITTED; not theory closed.
