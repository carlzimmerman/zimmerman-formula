# SHK4 FROZEN CRITERIA: interpenetrating held and hot phases (2026-11-22 lane)

Scratch lane, untracked; nothing committed or pushed; nothing downloaded; no existing file edited (scripts are
modified copies of SHK1's shk1_fluid.py / SHK3's shk3_fluid.py, shk3_kth.py, shk3_grade.py, in this folder). Frozen
after INVENTORY.md and before any physics script or number of this lane; hashed into FROZEN_SHA256.txt; never edited
after; changes go in AMENDMENTS.md (POST HOC if after numbers). CPU only, nice -n 19, <= 6 processes, < 1 GB per
process, total wall < 2 h. Cold dark energy is a gravitating field component, never a particle; the "fluid" is the
clock's conserved charge. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Adopts nothing.
kappa = 1/2 FITTED; not theory closed.

**Disclosure (not blind).** SHK1's, SHK2's and SHK3's numbers are known (INVENTORY.md). No SHK4 number exists.

## 1. Model (SHK1 under its A2-A4 for the hot charge; GLR1's held shells for the held charge)

Units G = a0 = M_b = 1 per footing; Plummer baryons b = 0.3; supply = STP1's cycloid start, turnaround exponent p.

**(H) hot charge** = SHK1's fluid exactly: equal-mass zones, Q edges linspace(0, 1.25 X_s, N_z + 1); central point
Qc = dM_0/2 with SHK1's Plummer-shaped potential; VSH1's hydro_step with nu = 0 (q: CQ 2, CL 0.3), gamma 5/3; node
masses dm_j = (dM_j + dM_{j+1})/2; SHK1's A2 step rule; DTFAC 0.25; dt_max 0.5; 1.2 growth cap.

**(P) held charge** = a set of point shells (radius r_k, mass m_k, velocity u_k), no pressure, no heat, no q. Each
force evaluation sorts the held shells by radius (GLR1/STP1 practice; crossings among held shells allowed). Push =
the exact derivative of the held field energy E_W of the sorted shell set (SHK1's node form, tail included):
a_push,k = r_k^2 [w(s_a) - w(s_b)] / m_k, s_b = S_below,k / r_k^2, s_a = (S_below,k + m_k) / r_k^2,
w(s) = -s - ln(1 - s); S_below = held charge below in the sorted order ("enclosed held charge by held-shell ordering").
s clipped at 0.999999 (the solvability edge); a clip = a held shell-step with s_a > 0.999999; clip fraction = clips /
held shell-steps. A held shell reaching r < 1e-3 is reflected (r -> 2e-3 - r, u -> -u; counted, reported).

**Gravity** (the only coupling besides switch events): every element (hot node j, mass dm_j; held shell k, mass m_k)
feels -(M_b(r) + Qc r^3/(r^2 + b^2)^1.5 + M_below + m/2) / r^2, where M_below is the hot + held mass below it in one
combined stable sort (ties: hot before held). PE = sum m (Phi_b - Qc/sqrt(r^2 + b^2)) - sum m (M_below + m/2) / r.
This is SHK1's conservative node form; with no held shell it is SHK1's formula and code path exactly.

**Energy** E = KE_hot + KE_held + PE + E_W(held) + U_hot + U_res.

**Switch event** (arm MAIN). Key, threshold, payment and order are SHK1's: K = (gamma - 1) e rho^(-2/3) >= k_th
(latched, checked every 10 steps); keyed hot zones taken inside-out; switch iff dM_i e_i >= c_i, paid from the
element's OWN heat only, c_i = E_W(held + new shells) - E_W(held) at fixed positions; linear-cost screen (SHK1 A1:
skip if dM_i e_i < the linear cost dM_i/2 [Psi(r_{i-1}) + Psi(r_i)], Psi(r) = Int_r^inf w'(S(r')/r'^2) dr', convexity
makes it a lower bound), re-screened after each switch. On a switch of hot zone i (i >= 1):
1. **Transfer.** Zone i's mass becomes two held half-shells: dM_i/2 at node i-1 with velocity v_{i-1} and dM_i/2 at
   node i with velocity v_i (in SHK1's node form zone i's mass sits half on each edge node, so kinetic and potential
   energy are unchanged exactly). Hot node masses drop by dM_i/2 each.
2. **Payment.** c_i is drawn from zone i's heat; the residual dM_i e_i - c_i >= 0 stays in the hot component at that
   location: half to the nearest hot zone below (i-1) and half to the one above (i+1); all to the one that exists.
3. **Re-mesh (free expansion).** Zone i is deleted from the hot grid; nodes i-1 and i merge into one node at the
   mass-weighted radius with momentum-conserving velocity; the neighbours' heat is unchanged (free expansion into the
   vacated volume does no work). The energy change of this re-mesh (kinetic loss of the merge plus the potential
   change of moving the node) is computed and put back as heat into zones i-1 and i+1 in proportion to their mass
   (if that would make an e negative, the shortfall is booked in U_res). Its total magnitude is reported against the
   switch work W_sw (reported only; "re-mesh not small" noted if > 0.05 W_sw).
So each event conserves E exactly (event identity to rounding). Zone 0 (the innermost hot zone, 1/N_z of the charge,
whose lower half is Qc) never switches (frozen simplification, reported). A hot zone inversion stops the run
("zone inverted").

Determinism: no wall-clock cap. Each run stops at t0, at the STEP CAP 4,000,000 steps ("stopped (step cap)"), on a hot
zone inversion or at dt < 1e-12. Held-shell step limits (all x DTFAC): 0.05 sqrt(r/|g_grav|), 0.02 r/|u| (|u| floored at
1e-3), 0.05 sqrt(r/|a|), and 0.2/omega with omega^2 = max_k a_push,k x 2/(r_k (1 - s_a,k)) (SHK1 A2's stiffness rule).

## 2. Supplies, cells, threshold

- **S1 (DECLARED PRIMARY):** STP1's uncalibrated 1D smooth infall, p = 1.5, lambda = 1 (SHK1's S1). Lane words graded
  on S1. **KA-SUP is a known limitation, reported, NOT gated** (S1 delivers dust D_2 0.35 / 0.68 at 9.4 / 10.45).
- **S2 (reported only):** SHK1's lambda (0.4496251698570734 at 9.4, 0.6996441979480941 at 10.45), arms BASE and MAIN,
  graded by the same rules and labelled "S2 (reported; KA-SUP(S2) and KA-RES(S2) failed in SHK1)".
- **Cells:** per footing, log M_b 9.4 and 10.45 x k = 2, 3 (RRG1 z 0 rows). Dwarf end = the two 9.4 cells. **Cluster
  cell** 11.5 (k 2, 3), S1, MAIN (N_z 400 and 200): reported, not in the lane word.
- **k_th:** SHK1's frozen rule (0.5 x charge-weighted 2nd percentile of K inside R_sh of the supply's BASE run at
  N_z 400), from this lane's BASE runs by a copy of shk3_kth.py; fixed before any MAIN run; N_z 200 uses N_z 400 k_th.

## 3. Arms

- **BASE** (no switch: hot charge only). **MAIN** (section 1).
- **C-contact** (control): SHK3's MAIN (heat-free held zones in pressure contact), run from an unmodified copy of
  shk3_fluid.py; must reproduce SHK3's runs_S1 main_ states and stop (S1, N_z 400, both footings, 9.4 and 10.45).
- **C-SHK1** (control): SHK3's c1 arm from the same copy (held zones keep heat, contact); must reproduce SHK1's
  fluid_runs_S1 main_ states.
- **MUTATE MU (switch unpaid):** as MAIN, switch on the key with no work drawn; the whole heat goes to the neighbours
  as residual. E rises by c_i at each event.
- **MUTATE MP (held shells given pressure contact):** as MAIN, but each held shell also feels the hot fluid's
  pressure acceleration at its radius (the node acceleration -4 pi r^2 (P_out - P_in)/dm of the hot grid, thermal + q,
  linearly interpolated between hot nodes; 0 outside the hot grid), with no reaction on the hot charge.
- **MUTATE MA (push A off):** as MAIN, but held shells feel gravity only (no push); switch events, costs and payment
  unchanged; E_W booked as paid work (energy reported, not graded).
- Resolution: MAIN at N_z 200 for every cell (both footings, 9.4, 10.45, 11.5); BASE canonical 10.45 at N_z 200 (KA-RES).

## 4. Known answers (any failure in the S1 primary set: lane word NOT EVALUABLE; numbers still reported)

- **KA-B (no switch = SHK1 BASE exactly):** this lane's BASE on S1 N_z 400 (both footings, 9.4, 10.45) reproduces
  SHK1's fluid_runs_S1 base_ final states (r, v, e) to max relative difference <= 1e-12.
- **KA-S (static held law at rest):** SHK1's KA-S set-up (400 held shells at the node equilibrium of the law,
  Qc = 0.5, no hot charge) under this lane's held-shell integrator (sorting, gravity, push) stays within
  max |r/r0 - 1| <= 1e-3 over 20 dynamical times at x = 10.
- **KA-G (held-only, gas-free, reproduces GLR1's equilibrium):** (i) the node equilibrium of KA-S equals the law for
  (baryons + Qc) to median |dlog g| <= 1e-3 dex; (ii) on GLR1's own shell set (glr1_shells.py setup, c0y = 1, 300
  shells, Plummer scale 1, its units) the equilibrium of this lane's exact node-form push and GLR1's midpoint push
  agree to median |r/r_GLR1 - 1| <= 1e-2 and both reproduce GLR1's law charge inside R12 = 4/3 to <= 1e-2.
- **KA-N:** Noh with the copied hydro (SHK1's lines).
- **KA-E (every MAIN run):** (i) event identity: sum over events of |E_after - E_before| <= 1e-8 E_scale; (ii) drift
  max_t |E(t) - E(t_s)| <= 0.02 E_scale; (iii) ledger: residual heat leaving switched zones = heat received by hot
  zones + U_res to <= 1e-10 relative.
- **KA-RES:** BASE canonical 10.45 at N_z 200 vs 400: D_2 and the charge-weighted median e inside R_2 within 10 %.
- **KA-CTRL:** C-contact reproduces SHK3's MAIN (same stop status and step, r v e H bit for bit) and C-SHK1
  reproduces SHK1's MAIN (r v e H to <= 1e-12), 8 runs each.

## 5. Grading at t0 (per cell; MAIN on S1 at N_z 400)

Total charge Q(<R) = hot enclosed (SHK1's node interpolation, Qc at r = 0) + held enclosed (sorted held shells,
cumulative charge at shell centres cum - m/2, linear interpolation in r, 0 at r = 0, all held charge beyond the last
shell).
- **settled:** S_kin,held <= 0.10, S_kin,held = sqrt(sum m u^2 / sum m r g) over held shells with r <= R_k
  (g = (M_b + Q(<r))/r^2); and sd of D_k over the last 10 % of t0 <= 0.05 of its mean. S_kin,hot (SHK1's definition on
  hot zones inside R_k) reported. If no held shell is inside R_k, the cell is not settled.
- **f_held** = held charge inside R_k / all charge inside R_k (Qc included) >= 0.794.
- **D_k** = Q(<R_k) / X(x_k), band [0.794, 1.26].
- **layout:** median |log10(g_run / g_law)| at 20 log-spaced radii on [0.1, 1] R_k <= 0.054 dex,
  g_run = (M_b + Q(<r)) / r^2.
- **Reported:** held static balance = median over held shells in [0.1, 1] R_k of |a_push - g_grav| / g_grav; hot
  charge inside R_k as share of all charge inside R_k (= 1 - f_held) and over Q_law(R_k) (a hot halo on top of the law
  is what SHP1 excludes); R_hot (VSH1's rule on hot zones) / R_k and / R_ta; held half-mass radius; switch work, number
  of events, re-mesh energy / W_sw, U_res, clip fraction, reflections, keyed-but-unswitched hot share inside R_k and
  their heat / exact cost, time of the first switch.

**Lane word per footing** (MAIN S1 N_z 400, four cells; first that applies):
1. **ALREADY CLOSED** (INVENTORY says no).
2. **NOT EVALUABLE**: a known answer in section 4 fails, a MAIN run stops early (step cap, inversion, dt underflow),
   or a MAIN cell's clip fraction > 1 %.
3. **DOES NOT SETTLE**: some cell not settled.
4. f_held < 0.794 in at least two of the four cells: **HELD ON THE LAW BUT HOT HALO REMAINS** if every cell has D_k in
   band and layout <= 0.054; otherwise **HOT HALO REMAINS, OFF THE LAYOUT**.
5. **OFF THE LAYOUT**: some cell fails the D_k band, the layout or f_held >= 0.794.
6. **LANDS ON THE LAW**: every cell passes all.
**Dwarf-end word**: the same rule on the two 9.4 cells (rule 4 if f_held < 0.794 in at least one).
**Resolution:** the same word from the N_z 200 MAIN runs; if it differs, "(NOT RESOLUTION-STABLE)" is appended.
**Cluster cell (11.5)**: same rules on its two cells; reported, not in the lane word.

## 6. MUTATE (separate outputs; graded with the same rules)

- **MU** BITES if KA-E (i) fails in every MU run.
- **MP** BITES if, on each footing, the word or at least one cell outcome (settled, D_k band, layout, f_held) differs
  from MAIN's.
- **MA** BITES if in every cell the held charge falls: held half-mass radius at t0 < 0.7 x MAIN's, or
  S_kin,held > 0.10 (held charge not supported).
A MUTATE that does not bite is reported as DOES NOT BITE and weakens the lane's reading.

## 7. Hand estimate (before any number)

Without contact, a switched element no longer gets crushed or re-heated. The hot neighbours expand freely into the
vacated volume: heat unchanged, density down, so K rises (more keys) but e per unit charge does not rise (payment no
easier). The held shells sink until their own push balances gravity from baryons + hot + held, i.e. they form a law
core for the enclosed mass; the hot halo then contracts onto that core and heats adiabatically, which feeds more
payment. I expect much more switching than SHK1 (f_held 0.6-0.9), the cost (which grows with the held charge already
present) cutting off the outer charge, and the held core over-concentrated in the hot charge's potential. Probabilities:
HOT HALO REMAINS (either sub-word) 45 %, OFF THE LAYOUT 20 %, LANDS ON THE LAW 10 %, DOES NOT SETTLE 10 %,
NOT EVALUABLE 15 % (clip at the edge or step cap). Dwarf end: same ordering. Cluster cell: not on the law 85 %.
MU bites 95 %, MP bites 70 %, MA bites 90 %. The rules above, not the estimate, set the words.

## 8. Output

INVENTORY.md, FROZEN_CRITERIA.md, FROZEN_SHA256.txt, AMENDMENTS.md (if any), scripts (shk4_fluid.py, shk4_kth.py,
shk4_grade.py, shk4_contact_copy.py, run_*.sh) with .out/.json per stage, run_commands.txt (exact commands and
runtimes), RESULT.md (words first; short plain sentences; what is set by hand; caveats: kappa = 1/2 FITTED; not theory
closed; cold dark energy is a gravitating field component, never a particle; adopts nothing; nothing committed; never
that the data favour the framework over LCDM).
