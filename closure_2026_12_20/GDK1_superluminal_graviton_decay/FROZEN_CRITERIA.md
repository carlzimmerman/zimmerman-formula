# GDK1 — FROZEN CRITERIA (written before any script, Lean file or number)

**Question.** On CONE1's mildly superluminal causal branch, which SPC1 found open (word SPC1-BRANCH-OPEN, on Carl's
high-k reading of S2), the scalar and vector fronts move at about 1.005 c and the gravitons at c. A quantum of a mode
faster than gravitons can emit gravitons: vacuum Cherenkov radiation of the new modes, which SPC1 listed as not computed.

- Which decay channels are kinematically open?
- How fast are they?
- Do they spoil anything: the new modes as well-defined quasiparticles, the stability of gravitons, matter or the vacuum,
  or any observed sector?

Information only. Adopts nothing; no gate word moves. Frozen v3s κ = 1/2 stays FITTED. The law, a0 and κ are untouched
(CONE1 C6). Canonical (9.360324825027975e-11 m s⁻²) and alt (1.1312035414413022e-10 m s⁻²) footings computed separately,
never pooled. Nothing here is for or against string theory.

## Record checked before freezing

- **SPC1** (`closure_2026_12_19/SPC1_superluminal_branch_cherenkov`, result e3ef11d939, decision 658cef429b):
  - candidate β = 1e-3, η = 0.99 γ_L, γ_F = γ_L, μ_K = 0, L★ = 24 pc;
  - window η/γ_L ∈ {0.99, 0.9, 0.5, 0.25, 0.1};
  - front v²: vector γ_F/η, scalar γ_L Δ/η;
  - a slow long-wavelength scalar (ω ∝ k² at y = 0) below kL★ ≈ 633;
  - tensors in a field faster than light by ~1e-20;
  - z = 3 completion only for Λ_HL ≲ 2.6 eV.
- **C5** (`covariant_push_2026_10_22/C5_health/c5_health.py`): `build_local()` writes the full nonlinear khronon + P action
  (lapse, shift, ζ, h₊, h×, P) and truncates it at second order (`trunc`, `coeff(eps, 2)`). Fields depend on (t, z)
  only. No cubic vertex exists in the record.
- **PFT1**: the non-tensor radiation of the double pulsar is 7.5e-14 of its quadrupole power. That is the record's bound on
  energy fed into the new modes by a known source.
- **Literature**, to be read in full before any number, with identifiers checked on reading:
  - Moore & Nelson 2001: the Cherenkov emission formula for a source faster than gravity;
  - Elliott, Moore & Stoica 2005;
  - Jacobson's Einstein-aether reviews (modes ≥ c and their stability);
  - Babichev, Mukhanov & Vikman 2008 and Dubovsky et al. on superluminal modes and the frame of the Hamiltonian;
  - Blas, Pujolàs & Sibiryakov 2011 for khronometric cubic structure, if given there.

  A source not read in full is listed as UNREAD and used for nothing.

## Two routes to the rate

- **Route U (universal).** To leading order in 1/M_pl a quantum of any mode couples to the graviton through its own
  stress tensor (equivalence principle). A quantum of energy E = ħω moving at group velocity v_g > 1 is then a source
  faster than gravity. The emission is Moore & Nelson's formula with source speed v_g and source energy-momentum
  (ω, k), with the graviton momentum cut by energy-momentum conservation with the decaying mode's own dispersion
  (exact kinematics, not the classical-source limit). This gives Γ_U(k) = (1/E) dE/dt.
- **Route C (direct check).** A third-order expansion of C5's nonlinear action, written by this lane as a new file
  without editing C5:
  - same action, `trunc` to order 3, and the inverse metric and √h kept to order 3;
  - fields depending on (t, x, y, z), so that the three momenta of a vertex need not be collinear.

  It gives the φφh vertex (φ = the scalar or vector mode, h = TT graviton). From it, Γ_C(k) follows by Fermi's golden rule
  with the modes normalised by C5's Krein form.

  **Control C0** (must pass before any rate is used): the order-2 part of the new expansion equals C5's L2 symbol by
  symbol on the (t, z) restriction.

  Route C is first done at P̄ = 0 (flat). It is extended to P̄ ≠ 0 only if the flat case closes within the compute budget:
  stop at 8 CPU-hours for the symbolic stage.

  If Route C cannot be completed, it is NOT EVALUABLE with the reason stated, and the word rests on Route U with that
  stated.

## Checks

- **G1 kinematics.** For each channel, from the dispersions of C5 (the EFT, k from 2.4e-9/L★ to k_L(1e20 eV)) and
  LVUV1's z = 3 completion (BPS-sign operators, Λ_HL ∈ {5.11e-3, 1, 2.6} eV): is it open, and over which k?
  - Channels:
    - (a) scalar → scalar + h;
    - (b) vector → vector + h;
    - (c) scalar → vector + h;
    - (d) scalar → vector + vector and the other internal 1 → 2 channels;
    - (e) h → any two new modes;
    - (f) matter → new mode (SPC1, restated).
  - Reported as a table. Channel (e) must be closed for all k by the Lean theorem below, or the lane says so.
  - PASS iff the table is computed on both footings at the candidate and every window η.
- **G2 quasiparticles.** For every open channel, the rate Γ(k) of route U, and of route C where available.
  - PASS iff Γ/ω < 1e-3 for every mode at every k up to k_L(1e20 eV) in the EFT, and in the z = 3 completion up to
    k = M_pl, both footings, every window η.
  - The largest Γ/ω and where it occurs are reported.
  - Information: the lifetime of a quantum at kL★ = 1, 1e6 and 1e20.
- **G3 agreement.** Where route C exists: PASS iff Γ_C/Γ_U ∈ [1/3, 3] at three k per channel. Otherwise the discrepancy is
  reported and the larger rate is used in G2.
- **G4 stability of everything else.**
  - (i) Gravitons do not decay into new modes (G1(e)).
  - (ii) Matter does not radiate the superluminal modes (SPC1; the slow long-wavelength scalar is restated with its loss
    distance).
  - (iii) The vacuum cannot produce φ + h or φ + φ': every mode has positive Krein energy in the khronon frame, which is
    the frame of the Hamiltonian; S1 of SPC1 is restated on the window.
  - (iv) The boosted-frame argument of Babichev et al. and Dubovsky et al.: state whether a second background frame exists
    in the record's setting that could make a superluminal mode carry negative energy (matter flows and the cosmic
    microwave background frame are checked).

  PASS iff (i)–(iii) hold and (iv) names no such frame, or names one and shows it is harmless; otherwise FAIL with the
  frame named.
- **G5 observables (report).** Energy drained into gravitons from the new modes' known sources: PFT1's double-pulsar
  non-tensor power and SPC1's cosmic-ray emission into the slow scalar. It is bounded above by the energy those sources
  put into the new modes. It is reported against the stochastic-background sensitivity named from the literature
  (UNREAD if not read).

## Words

- **GDK1-DECAY-BENIGN**: G1 and G2 pass, G3 passes or is NOT EVALUABLE with route U standing, and G4 passes. The decays
  exist but the new modes stay sharp quasiparticles, and nothing else is destabilised.
- **GDK1-NO-DECAY**: G1 finds every channel closed on the window; G2 and G3 are then moot.
- **GDK1-DECAY-HARMFUL**: G2 fails (Γ/ω ≥ 1e-3 somewhere in the stated range) or G4 fails. The channel or frame is named,
  with the η and Λ_HL range it excludes.
- **NOT EVALUABLE**: C5, SPC1 or LVUV1 machinery cannot be run unedited, or route U itself cannot be evaluated; the
  reason is stated.

## Mutations (each writes `_MUTATE_` outputs and exits 1 when it bites)

- **M1** η = 1.25 γ_L (CONE1's subluminal candidate): G1 must report channels (a)–(c) **closed** (the modes are slower
  than gravitons).
- **M2** M_pl replaced by 1 TeV in the vertex normalisation: G2 must FAIL.
- **M3** the vector's Krein sign flipped by hand in the G4(iii) routine: G4 must FAIL.

## Lean (certificate and false twin)

`GravitonDecay.lean`, physics premises as explicit hypotheses, no axiom declarations:

- (a) **no graviton decay**: if q = k₁ + k₂ (vectors) and the modes have energies vᵢ|kᵢ| with vᵢ ≥ 1, then
  v₁|k₁| + v₂|k₂| ≥ |q|, with equality only if both are luminal and collinear. A luminal graviton cannot decay into two
  modes at or above c unless all three are luminal and collinear.
- (b) **an open channel**: for v > 1 there are k, q with q ≠ 0 and v|k| = v|k − q| + |q| (a superluminal quantum can emit
  a graviton).
- (c) **a subluminal quantum cannot**: for v ≤ 1, v|k| = v|k − q| + |q| forces q = 0.
- (d) **rate bound**: if Γ = A k³ with A ≥ 0 and ω = v k, then Γ/ω < ε ⟺ A k² < ε v (for k, v > 0).

Build exit 0, standard axioms only. False twin: three false claims, exactly three errors, exit 1. Built from
`fable_independent_2026/lean_2026` with the record's relative-path command.

## Addendum A1 (before any script or number)

Freezes:
- the k grids per channel;
- the window η list and backgrounds (y = 0, 1, 999, 1e8);
- the exact Moore–Nelson formula as read, with its equation number;
- the mode normalisation;
- the Route C file layout and the C0 control;
- the compute budget;
- the name rebinding of C5, SPC1 and LVUV1.

Committed alone.
