# Neon pack: the action, the target, and what is closed (one file)

1 December 2026. This is everything a proposal has to be aimed at, in one place. It gathers material from:
- `NEON_UPDATE_2_RULE6_CHECKS_DONE.md`, section 4 (the target);
- `NEON_UPDATE_3_KAPPA_CLOSED_XFI1_THETA_GATE.md` (the θ objection, XFI1, the pre-send checks);
- PAPER68 (`qwen_claude_field_theory/papers_2026/PAPER68_screened_khronon_action_2026.tex`, the action);
- KR1 (`closure_2026_11_08/KR1_running_k_mass/FROZEN_CRITERIA.md`, sections 1 and 4, GC-T);
- the lanes of 1 December.

Where this file and a source disagree, the source wins.

κ = 1/2 and 5.41 are FITTED, and the theory is not closed. The footings are canonical (a0 9.3603e-11) and alt
(1.1312e-10 m/s²), never pooled. The cold component is cold dark energy, a field, never a particle (outside the
quarantined Path A). Rule 6, the law unscaled inside the third caustic R_3, is ADOPTED and not derived. Gaia DR4 is
released on 2 December; the sealed scorers run form B as frozen.

## 1. The action: v3s (PAPER68), adopted in scope

$$
S=\frac{c^3}{16\pi G}\int\sqrt{-g}\,\big[R-2\mathcal J(\mathcal Y)+2\mathcal K(\mathcal Q)\big]
-\frac{\gamma_L}{2}\int\sqrt{-g}\,\big[\max(D_iP^i,0)\big]^2+S_m[g,\text{matter}]
$$

- **τ is the khronon,** which sets the preferred foliation.
- **A_μ** is the acceleration of the foliation's unit normal, and 𝒴 = A_μA^μ/c⁴.
- **𝒬 = c√(−g^{μν}∂_μτ∂_ντ).**
- **P is an independent spatial covector** (n·P = 0), and D is the spatial derivative on the leaves.
- There is **no extra curvature term (β = 0)** and **no P kinetic term (η = 0)**.
- 𝒥(𝒴) = Λ − 2a_geo²[u − ln(1 + u)], with 1 + 𝒥′ = u/(1 + u), u = √𝒴/a_geo and a_geo = a0/c².
- 𝒦(𝒬) = μ_K²(𝒬 − 1)², and γ_L = K L⋆²/2.
- a0 = κc√(Gρ_DE) = c²√(Λ/32π) at κ = 1/2.

| input | status |
|---|---|
| κ = 1/2 | fitted; not derivable from the programme's premises (Lean `half_not_derivable`; κ-branch note v1.2, DOI 10.5281/zenodo.24721031) |
| 𝒥(𝒴) | postulated; outside Blanchet–Skordis's admissible class |
| L⋆ | postulated, lower bound only: L⋆ ≥ 21.7 / 22.9 pc (canonical / alt), from outer globulars |
| μ_K | free: μ_K ≤ 14.8 h/Mpc (Blanchet–Skordis); isolated-galaxy lensing wants < 0.1 Mpc⁻¹ |
| dust abundance | an initial condition |

**Static limit.** AQUAL with a mass term: ∇·[μ(|∇ψ|/a0)∇ψ] + μ_K²ψ = 4πGρ_b, with **μ(x) = x/(1 + x)** (the simple μ) and
φ = ψ. In the isolated spherical case with μ_K = 0: g_N = g²/(g + a0).

**Weak field.** The lapse perturbation is Ξ = φ − σ̇ + |∇σ|²/2. Then:
- 4πGρ_τ = −[∇·(𝒥_Y∇Ξ) + μ_K²Ξ];
- ∇²φ = 4πG(ρ_b + ρ_τ);
- Dv_τ/Dt = −∇φ + ∇Ξ, and Dv_b/Dt = −∇φ.

**Dispersion of the khronon pair** (μ_K = 0): ω² = 4πGρ_τ(M_θ − 1 + L⋆²k²/2), with M_θ ∈ [1 + x, (1 + x)²] and
ρ_τ = D·P + μ_K²(𝒬̄ − 1)/(4πG).

**Why the switch:** without the max(·, 0), the theory is Hadamard ill-posed wherever the khronon charge is negative. The
switch must be exact; any smoothing gives c² ≈ −0.058 εγ_L < 0. The switched theory is well-posed at leading WKB order
(Lean), and lane X3 confirmed it beyond leading order.

**What passes, in scope** (each lane's README is the record):
- **SPARC:** rms 0.054 dex on both footings.
- **Solar System (Cassini Q2, planets):** PASS, with a margin to the Hees bound of at least 4.8e7 (canonical) and 5.7e7
  (alt). The pass belongs to the screen. The unscreened law fails Cassini by 2.44 to 5.19 times, and every unscreened
  action class fails Q2 by 1.69 to 5.18 times (AX1).
- **PPN:** γ = β = 1.
- **Gravitational waves:** c_T = c.
- **Binary pulsars and static black holes:** pass.
- **Health gates:** pass.

So **Solar System screening is not an open problem for v3s.** It is a gate that any replacement or addition has to pass:
Saturn δg ≤ 7.0e-15 m/s², Q2 inside Hees's 2σ interval [−3.0e-27, 9.0e-27] s⁻², and α₁, α₂ (AX1's engine).

**What fails, out of scope, and the one identity behind it.** The khronon dust's coupling weight is fixed by kinematics at
α ≡ 1: its acceleration relative to free fall is ∇Ξ, the same field that carries the law. From that one identity:
- **Hosted dwarfs:** a static host has Ξ = Φ + C, so hosted dwarfs come out Newtonian. Six hosted sets disagree at ≥ 5σ.
- **Linear growth:** the dust is held only below μ_K. At the μ_K that galaxies allow, σ8/σ8,dust = 0.003–0.005.
- **Clusters:** 0 of 1,804 cells pass.
- **Radiation era:** quadratic 𝒦 carries a stiff partner ∝ a⁻⁶. BBN needs μ_K ≥ 8.89e6 /Mpc, far above what galaxies allow.
- A separate dust that weighs in hosts and grows would have to be a separate field, and it double counts in isolated
  galaxies.

**Weak spots carried:** several items are undecided (V3X W2, W4c(b), the AZ35–AZ39 re-audit). The constraints act
instantaneously. Single-stream caustics need a new constant. There is no 2D or 3D time evolution of the switched
interface.

## 2. KR1's GC-T: why the cold sector cannot be stiff on the forest and free in galaxies

From KR1's equations (section 1):
- For any K(Q), the cold sector's mass is M²(a) = Q̄²K″(Q̄)/2.
- For convex K, ρ_K(Q) is strictly increasing, so **M is a single-valued function of the sector's own local density**, in
  the background and in collapsed regions alike.
- In a static bound system, δQ = −ψ/c². That is kinematic and does not depend on K.

**GC-T** (KR1, section 4): for ANY convex K(Q), if M meets the growth line on the background (M ≥ 630.957 Mpc⁻¹ for z in
[3, 1100]), the dust is captured in every galaxy that turns around at z_c ≥ 1.259.
- The reason: the turnaround density is 5.55(1 + z_c)³ ρ_K0. At z_c = 2 that is 149.9 ρ_K0, which equals the background
  ρ_K at z = 4.31.
- So the galaxy's dust feels the same M as the forest-era background, and its Jeans length falls below r_ta.
- The forest line alone (a·M(z) ≥ 2πh/0.42 at z 2–4.6) already needs M ≥ 53 Mpc⁻¹ at ρ_K(z = 4.31).

**Any escape must make the stiffness depend on something other than local density.** It has to tell a z ≈ 4 background
apart from a turnaround shell at the same density. Already killed as selectors:
- tidal isotropy, vorticity and the cubic galileon (FA1);
- density alone (KR1);
- the matter's θ (update 3);
- the khronon's own θ with β > 0 (TCN1, below).

Untested: the local acceleration y, the flow history, and anything else that differs between the two at equal density.

## 3. The target: what a closure must do at once (update 2, section 4)

1. **Delivery.** Put law-form cold charge where KiDS early types need it, without reaching the uncut law, which the data
   sit below (RGK1).
   - The clock's own flow delivers only 1–12 % of the charge needed at the caustics (CSD1).
   - Early-type outer halos need about 300 M_b by 3 Mpc, against a share of 59.5 M_b that is used up by about 580 kpc
     (ROF1).
   - Moving or reshaping the cut does not help: ROF1 found NO SMOOTH KEY. The shortfall is MASS, not shape.
2. **Stiff on the forest, free in galaxies:** GC-T, section 2 above.
3. **Pay and carry.** Pay for the switch: CKC1 found it costs 5.65–128.6 / 10.6–241.5 × the infall budget, payable in 0
   of 16 cells. And have an outlet: OUT1 found NO OUTLET in the action as written.
4. **Stay clean:**
   - SPARC: rms 0.0560 / 0.0558 for the law with the exact field; line 0.0660 / 0.0658.
   - The Milky Way to 82 kpc.
   - BBN: μ_K ≥ 8.89e6 /Mpc.
   - KiDS: μ_K ≤ 1.00 / 0.77 /Mpc; early-type stack ratio 0.487 ± 0.071 (RGK1).
   - The forest: Δχ² ≤ 4.
   - DESI.
   - The Solar System, as in section 1.

Or show why the law needs no extra charge at all (JCL1, section 9, condition 1) without landing on the uncut law.

The hosted-dwarf, linear-growth, cluster and radiation-era failures in section 1 are the same problem seen from other
sides: one cold field with weight α ≡ 1 cannot both carry the law and grow.

## 4. Closed doors: do not re-propose

From update 1 (`NEON_UPDATE_PATH_TO_CLOSURE.md`, section 3), still closed:
- FLH1, a field-law cold part;
- OUT1, an outlet in the action as written;
- CKC1, a count-key carrier;
- TCM1, a tensor-cone-matched shear term;
- PAR1, a parent action from one carrier;
- CLOSE-2 and SMF1, wave or particle carriers;
- dark-energy conversion (excluded by DESI);
- the clock past the fold (not constructible);
- the horizon, entropic and nonlocal routes (HZN1, HZN2, NLX1);
- KAP32;
- NEON07 B and NEON09, the gauged clock;
- ROF1, a smooth roll-off;
- PA1 and PA2, quarantined;
- QXA1.

Added since:

| route | word | lane |
|---|---|---|
| exponential-K(Q) AeST | closed by GC-T, C10/AX1 and RGK1 | reply, 30 November |
| θ gate on the matter's θ | the khronon's θ stays at 3H(t) | update 3 |
| acceleration-gradient gate W(I) | a density switch, another cut (ROF1), unscreened (AX1) | reply, 1 December |
| L³-norm khronon | FAILS: Saturn 5.4 / 7.1 × 7.0e-15, Q2, KiDS, bare cosmology, SPARC on canonical; the α₁/α₂ screen passes (PROVISIONAL) | L3K1 |
| any θ_u-coupled khronon, β > 0 | CLASS CLOSED by a tachyon (canonical FRAGILE); the simple-μ law cannot be built in the class at any β; v3s untouched | TCN1 |
| black holes as dark-energy conduits | budget EXCLUDED (CFG775 B1); baryon-eating version EXCLUDED at 7.8σ by the radio-burst census (CFG779); only the timing matches DESI | CFG775, CFG779, CFG783 |
| zero-Λ normal-branch braneworld | does not accelerate (your own correction) | reply, 1 December |
| κ = 1/2 from any principle, horizon, loop, unit choice, lattice, closed space or cube | not derived; reduces to premise A | κ note v1.2; PEV1, CUB1 |

**Still open from update 1 (best first):**
1. AEK1, the aether kinetic frame. It needs a non-spherical solution that does not fold, one mode speed for every mass,
   and a healthy keep-out.
2. NEON09's V(B²): a forced V that passes BBN and KiDS and solves delivery.
3. NEON08 P1: tie a P1 key to a physical variable that also supplies charge.
4. The data door: a framework-native isolated early-type KiDS prediction, made before the check.

## 5. XFI1: what a moving isolated galaxy does in the action

The falling clock is geodesic (A = 0 where P = 0), so an isolated galaxy co-moves with the cosmic frame. Their relative
velocity decays as 1/a, to about 0.03 km/s today. Isolated dwarfs keep their phantom; hosted satellites are swept (XF1).
A sweep cannot be used to empty isolated galaxies.

## 6. Before you send: six checks

1. The Hessian is taken after Φ is eliminated.
2. FRW allows the construction.
3. Any KiDS number targets RGK1's stack ratio (early types 0.487 ± 0.071).
4. GC-T: is the cold part captured in galaxies at the density where it must be stiff?
5. Any θ you use is the khronon's, not the matter's. Note too that TCN1 closes θ_u couplings with β > 0.
6. The Solar System: Saturn δg ≤ 7.0e-15 (not 1e-12), and Q2 in 3D with the Milky Way's external field.

Answer in the round-4 form: the term, the hypothesis dropped, the equations, one known answer, one wrong twin, the gates,
every assumption a number depends on, and how it could fail. Say which of the four target conditions the proposal
addresses. Mark ΛCDM-processed inputs and literature not read in full as PROVISIONAL.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
