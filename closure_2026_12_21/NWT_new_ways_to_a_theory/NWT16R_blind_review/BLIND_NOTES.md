# NWT16R BLIND NOTES

Saved and committed before RESULT.md, DEPARTURES.md, any output, the scripts, the Lean files or the commit messages of NWT16 were opened.
One disclosure: the reviewer's session start listed recent commit titles, so the lane's word (NEEDS ONE INPUT on both footings, 5.07 GeV
per baryon, 0 hits in 11 forms) was seen beforehand. The route below does not use it. Numbers: `blind_check.py`, `blind_check.out`.
Read: the amendment's NWT16 section, criteria sections 2 and 3, CANDIDATES.md, and gate definitions of R541B and R541D (for K = 4 pi G).

Setting: L = N a^3 [P(Q) - rho_pl] + eps N_B tau-dot, P = M (Q-1)^2/2, n = P_Q = M (Q-1), rho = Q P_Q - P = n + n^2/(2M).

## (a) What is left after the change
- p = a^3 (n + eps n_B) is conserved for any eps(t). So n_after = n_before - (Delta eps) n_B. Shape and date of the change drop out.
- It depends on history through one number: p at the start. Only the baryon part is history-free. Without friction nothing is fixed.
- Sign: positive only if Delta eps < 0 (off to -5.07 GeV, or +5.07 GeV to off). The sign is chosen, not derived.
- Energy n + n^2/(2M): positive and dust-like once n << M. For n >> M it is stiff (a^-6). With mu_K = 8.887e6 per Mpc, n = M at
  1 + z = 1.6e7 (3.7 keV); with 2.512e4 at 3.2e5.

## (b) Friction
- Energy per unit charge is Q. A bath at rest that only dissipates gives dn/dt + 3Hn = -gamma Q, so it drives Q to 0, not to 1.
  Then n = -M: negative charge, energy density -M/2 with pressure +M/2 (constant while the friction holds).
- Two starts differ by exp(-integral of gamma/M dt), so the start is erased. The remainder is -M (a_d/a)^3: negative dust, not radiation.
  It is below 1 % of the needed amount only if friction ends above 1 + z = 7.3e7 (17 keV) for the stiff mu_K, 1.5e6 (0.34 keV) for 2.512e4.
- Frame: at Q = 0 the clock's gradient has no time direction; the unit normal d tau/Q is undefined. The preferred frame is lost.
- **Instability.** c_s^2 = P_Q/(Q P_QQ) = (Q-1)/Q is negative for 0 < Q < 1. With friction on, Q = 3HM/gamma and inside the horizon
  d ln(delta tau)/dN = (k/aH)^2/3: growth exp[(k eta)^2/6], whatever the size of gamma (checked numerically: 5.95, 5.995, 5.999 against
  6). After friction stops and before the change, growth exp(2.43 k eta_d). Unbounded at short lengths unless another term of the
  action stops it. In the bare P(Q) sector this phase is not healthy. Homogeneous equations do not show it.
- Energy is conserved only if the bath takes the exchange; the bath's action must exist. Friction is not in an action of tau alone.
- Escape: friction toward Q = 1 (rate proportional to n) leaves zero, no negative phase, no remainder. It needs a bath that itself
  runs at Q = 1, i.e. a driven bath. That is an extra premise.

## (c) When, and what it does to baryons
- After sphalerons stop (131.7 GeV); otherwise the coupling is a chemical potential and makes baryons of the wrong sign.
- Full amount in place stays below 0.067 of the radiation only below about 100 keV (mu_K 8.887e6) or 0.28 keV (2.512e4). So the change
  must be late, during or after nucleosynthesis.
- Early enough: "in place by z = 1e5" is too weak. The new component starts with the baryons' ripples, not with grown ones, on all scales
  inside the horizon at the change: k_H = 0.22 per Mpc at z = 1e5, 4.3 at 2e6. Small-scale structure is suppressed above k_H. Published
  late-formation limits are of order z of a few 1e6 (from memory, PROVISIONAL).
- Baryons: homogeneous coupling = chemical potential eps Q, no change of rest mass or inertia. With B conserved it does nothing in
  equilibrium. Force = field strength d eps ^ d tau: Q grad eps in the clock's frame. No force where eps is uniform.
- Ripples outside the horizon: if eps depends on temperature only and n_B/s is uniform, cold, baryons and photons stay adiabatic: S = 0.
- Energy: with eps a function of the plasma's entropy density the action conserves the entropy EXACTLY. The 5.07 GeV per baryon is paid
  by the pressure term -s eps'(s) n_B Q (work of the expansion), not by plasma heat. The baryon-to-photon ratio does not move at all if the
  change is reversible. A heat reading (irreversible) gives 2.4e-3 of the photon energy at z = 2e6.

## (d) Traces today
- Constant eps with conserved B is a total derivative: no fifth force, no unequal fall.
- **But eps depends on temperature, and matter today is hotter than the change.** The change must lie below about 100 keV. Burning white
  dwarfs (hundreds of keV), supernova cores (tens of MeV) and heavy-ion collisions (150 MeV) are above it; the Sun's centre (1.35 keV) and
  fusion plasmas (10 to 20 keV) may be. There eps goes back to its early value and each baryon's potential energy steps by 5.07 GeV, against
  0.1 to 0.2 GeV of neutron-star binding. Hot regions would hold baryons with 5 GeV each and expel antibaryons. This applies to both the
  late-on and the released variant. A local plasma temperature cannot be the switch. The coupling is also proportional to baryon number,
  not mass, so the force breaks equal fall wherever temperature varies.
- Escape: let eps depend on the expansion of the clock's own slices (K = 3H on average). It is shift symmetric, keeps p conserved, and is
  not switched on by hot matter. Not checked further here.
- Late-on variant: antibaryons sit at 0.94 - 5.07 < 0 GeV; the vacuum is unstable if baryon number is broken at all. Released: no problem.

## (e) Honest count
Two free functions (gamma, eps) and one bath. Numbers: size of the eps step (tuned, fixes R), its sign, date and width of the change,
strength and end date of the friction, mu_K. One tuned number for R, at least five more that must lie in windows. "One input" is fair for
the amount and only for the amount.

## Can the size of the step be fixed inside the action?
No, for eps an external function: p, n, and all homogeneous equations are linear in Delta eps in the dust limit; if (eps, n) solves,
so does (c eps, c n), and a constant shift of eps is a total derivative. The gravity equation then only reads R. So no equation selects it.
With eps a field with its own potential, the endpoints are inputs of the potential. With a compact clock of period T0 and a discrete
symmetry eps -> -eps the endpoints are 0 or half a period, pi hbar/T0: that quantises the step but trades it for T0.
