# 02 — Open doors, ranked

Each door: the hole it closes, the idea, why it might be new, the script
that tests it, and the kill condition. **All scripts are written; none are
run** (except where RUN_LOG says so). Doors are ordered by (cheapness ×
leverage), not by beauty.

## Tier 1 — The joining rule must become an equation (closes E2, E13)

### D1 — Belonging as a scalar field, not a label
**Hole:** charge must know which halo it belongs to. **Idea:** promote the
LTS3 rule to a field: each bit carries a *belonging scalar* β ∈ [0,1] obeying
∂_t β + v·∇β = −(β − β_eq)/τ, where β_eq is set by the local potential
depth of the *nearest* extremum of Φ (a watershed / Morse-theoretic
assignment), τ set by the meeting rate K·ρ. The push then acts with weight
β on the bit's own halo's flux. **Why new:** LTS3 assigns belonging by a
hand rule at a snapshot; a field makes it dynamical and derivable from Φ.
**Script:** `scripts/s01_belonging_field.py` (toy 1-D watershed + β ODE).
**Kill:** β_eq from Φ-extrema disagrees with LTS3's hand assignment on >10%
of bits in a cluster infall, or τ needed to match LTF1 is < one meeting time.

### D2 — Belonging as a phase: calm charge as a condensate
**Hole:** same. **Idea:** calm charge is a Bose condensate with order
parameter ψ; the push couples to |ψ|², and β is the local phase coherence.
Breaking = phase slip (vortex nucleation) when relative speed exceeds w_b —
a *topological* threshold, not a hand speed. **Script:**
`scripts/s02_phase_slip_threshold.py` (Gross–Pitaevskii toy: critical
velocity vs healing length). **Kill:** critical velocity depends on the
condensate density in a way that cannot give w_b = 900 km/s at both galaxy
and cluster densities.

### D3 — The push is a gradient flow on a graph (discrete geometry)
**Hole:** one flux P for all charge. **Idea:** charge lives on the *dual
graph* of the Voronoi tessellation of the charge distribution; P is a
discrete 1-form, y a 0-form, div P = ρ_c − ⟨ρ_c⟩ becomes a graph Laplacian
equation. Belonging = connected component of the superlevel set of −Φ at
the bit's density. **Why new:** this is exactly how the "closed surface"
switch (kappa_1000, weigh/smooth) worked — but as a *discrete Hodge* theory
it is local in the graph sense and the surface weight becomes a theorem.
**Script:** `scripts/s03_graph_push.py`. **Kill:** graph Laplacian solution
for y differs from continuum by >2% at the resolution of GWP14 runs.

## Tier 2 — The Milky Way's round halo (closes E3)

### D4 — Jelly as elasticity: the shape memory is a strain tensor
**Hole:** JLY1's jelly is a scalar squeeze with alpha = 1 chosen. **Idea:**
calm charge carries a deformation gradient F (9 components); energy =
push-energy × tr[(F Fᵀ)⁻¹] − 3 (neo-Hookean). This is *the* standard
elastic energy; the scalar S² in JLY1 is its trace. Stretching along the
push is free only if F is a pure dilation — which is exactly what the law
needs. **Script:** `scripts/s04_jelly_elastic.py` (neo-Hookean vs JLY1 S²
on a disc load). **Kill:** neo-Hookean gives way at a squeeze < 0.5 (JLY1's
(d) line) or needs alpha ≠ 1 to hold the disc.

### D5 — The cold part is a *shell*, not a fluid: surface tension
**Hole:** same. **Idea:** calm charge minimises area at fixed enclosed
charge (isoperimetric), so it stays round because a sphere minimises
surface for given volume — the push's energy is surface energy, not bulk.
**Script:** `scripts/s05_isoperimetric_halo.py` (energy of disc-hugging vs
round at fixed mass and push). **Kill:** disc-hugging wins by >10% energy
at the Milky Way's numbers.

## Tier 3 — kappa, 5.41, D0 from geometry (closes E8, E9)

### D6 — kappa = 1/2 from the horizon's *area* quantum, not its noise
**Hole:** every kappa route uses a memory kernel or a spin. **Idea:** the
de Sitter horizon area quantum is 4πℓ_P²; the push's ceiling a0 is the
acceleration at which a test mass's Compton wavelength equals the horizon
radius: a0 = c²/R_H × (1/2) from the *two* sides of the horizon (in/out).
**Script:** `scripts/s06_kappa_horizon_area.py`. **Kill:** the factor 1/2
requires choosing which side counts; if both sides count, kappa = 1.

### D7 — 5.41 from the *counting* of the two states
**Hole:** cold share fitted. **Idea:** calm vs free is a binary state; the
share is the ratio of the two Boltzmann weights at the meeting temperature
set by w_b: X = exp(ΔE/kT) with ΔE = the push energy per bit at D0.
**Script:** `scripts/s07_share_boltzmann.py`. **Kill:** X comes out ≠ 5.41
by >20% with no free parameter, or needs T set by hand.

### D8 — D0 = 0.0741 from the *edge* of the law's stretch (ERGO1's b=1)
**Hole:** threshold fitted. **Idea:** ERGO1 proves the ceiling holds iff
b = 1 in the free-energy family. If D0 is the value where the b-family's
minimiser crosses the ceiling, D0 is *derived*, not fitted.
**Script:** `scripts/s08_d0_from_b.py` (scan b, find D0(b), check 0.0741).
**Kill:** D0(b=1) ≠ 0.0741 by >10%, or D0(b) is flat in b.

## Tier 4 — The law's shape from a *different* field theory (closes E12)

### D9 — Q(s) from a *nonlinear electrodynamics* Lagrangian
**Hole:** `Equal` is the law in other words. **Idea:** take the cold fluid
as a nonlinear electrodynamics with L(F) = −F/4π + α·F²/(4π·a0²·F₀) +
β·F³…; the weak-field expansion of the *exact* solution gives Q(s) =
s − s²/a0 automatically if the F³ coefficient is tied to the F² one by
the requirement that the field's energy density be *positive* at all s.
**Script:** `scripts/s09_ned_q.py`. **Kill:** positivity forces β = 0
(no s² term) or the tie needs a free ratio.

### D10 — The push as a *Casimir* force between charge sheets
**Hole:** same. **Idea:** calm charge is a stack of sheets; the push is the
Casimir energy between them, ∝ 1/d⁴, and the law's s²/a0 term is the
first correction to the sheet spacing at the horizon scale.
**Script:** `scripts/s10_casimir_push.py`. **Kill:** Casimir scaling gives
s³ or s⁴, not s².

## Tier 5 — Synthesis: one action for all three failures

### D11 — The *two-fluid* action with a *single* meeting law
**Hole:** GRH6 needs own-push + calm-breaks-calm + wall + healing (4 rules).
**Idea:** write one action with two fields (calm ψ, free φ) and one
interaction term λ·ψ²φ²; the wall is λ, healing is the ψ→φ→ψ transition
rate from the same λ. **Script:** `scripts/s11_two_fluid_action.py`
(symbolic: vary, check the four GRH6 rules emerge). **Kill:** any rule
needs a second coupling.

### D12 — The *splash* action done right (SPS1–SPS6 were excluded)
**Hole:** SPS3/SPS5 excluded by shear. **Idea:** the splash switch must
act on the *lensing* mass too, not just dynamics: make the switch enter
the metric (a conformal factor), so shear sees the same switch.
**Script:** `scripts/s12_splash_conformal.py`. **Kill:** conformal switch
still bends too much light at 25 Mpc (SPS5's number).

### D13 — Form B + calm-charge: the *screening* length L* from the meeting rate
**Hole:** form B's L* = 24 pc is fitted. **Idea:** L* is the distance a
bit travels between meetings at Solar-System density: L* = v/Kρ.
**Script:** `scripts/s13_lstar_meeting.py`. **Kill:** L* comes out ≠ 24 pc
by >50% at the Sun's density.

## Tier 6 — Reframings (cheap, possibly decisive)

### D14 — The law as a *maximum principle*: g_N = g²/(a0+g) is the unique
monotone function with g_N ≤ g and g_N → g²/a0
**Idea:** prove in Lean that among all functions with (i) g_N(0)=0,
(ii) g_N ≤ g, (iii) g_N/g → 0 as g→0 with rate g/a0, the law is the
*maximal* one. Then the law is not a choice: it is the largest pull
compatible with a ceiling a0. **Script:** `scripts/s14_maximal_law.py`
(numeric scan over monotone families). **Lean:** `lean/MG1_Statement.lean`.

### D15 — The edge radius r_e ∝ √M_b as a *conformal* invariant
**Idea:** r_e is where g = a0·D0/(1−D0); under the rescaling
(r, M) → (λr, λ²M) the law is invariant, so r_e ∝ √M_b is forced by the
scaling symmetry of the action, not by D0. **Script:**
`scripts/s15_edge_scaling.py`. **Kill:** the action's threshold term
breaks the scaling (D0 depends on H(z)).

### D16 — Wide pairs: the boost is a *tidal* effect, not a law
**Idea:** WPD2's ≤1.21× Newton ceiling assumed a point-mass boost; a
*tidal* (quadrupole) boost from the Galaxy's field at the pair's
separation gives 1.15/1.18 with the Galaxy's pull (WPD1) — re-derive it
from the *exact* tidal tensor of the calm-charge halo, not the algebraic
law. **Script:** `scripts/s16_wide_pair_tidal.py`. **Kill:** exact tidal
boost differs from WPD1's integral by >5%.

### D17 — The gas-rich lag as a *formation-time* effect, not a law
**Idea:** EVP1 parts 2–4 fail for every theory; the lag may be that
gas-rich discs form later (GWP18: half the trend). Test: the lag should
correlate with *stellar age*, not gas fraction, once age is controlled.
**Script:** `scripts/s17_gas_lag_age.py` (needs SPARC ages — data door).
**Kill:** lag persists at fixed age.

### D18 — The far light (EVP1 part 7) is neighbours, quantified
**Idea:** ENV2 shows 81–85% of "isolated" lenses have a neighbour within
3 Mpc. Compute the *exact* neighbour contribution to ΔΣ at 0.5–2.7 Mpc
from the neighbour catalogue. **Script:** `scripts/s18_far_light_neighbours.py`.
**Kill:** neighbours add <20% of the excess (wall stands).

### D19 — The spine's S18: the clock clause is false at one corner — find it
**Idea:** A27 proved light-ray behaviour for all rays but one clause on
clocks is false at one corner. The corner is where the ray's impact
parameter = 3√3 M *and* the clock's rate = 1. **Script:**
`scripts/s19_s18_corner.py`. **Kill:** no such corner exists (then S18
closes by a new frozen statement).

### D20 — kappa from the *edge* of the law, not the centre
**Idea:** kappa is FITTED because it is read at g ≪ a0. Read it at the
edge: the edge radius r_e ∝ √M_b with coefficient set by kappa·D0.
If D0 is derived (D8), kappa follows from r_e alone. **Script:**
`scripts/s20_kappa_from_edge.py`. **Kill:** r_e's coefficient needs both
kappa and D0 free.

### D21 — The *second* push: a push on free charge too, weaker by the
meeting rate
**Idea:** free charge feels the push at strength ε_free = Kρ·t_dyn.
Satellites survive because their free charge is pushed *with* the host's
flux, not against it. **Script:** `scripts/s21_second_push.py`.
**Kill:** ε_free needed for satellites kills clusters (the E2 bound again).

### D22 — The theory is *form B with a meeting law*, and the calm-charge
form is its slow limit
**Idea:** form B's screen (L*) and the calm-charge meetings are the same
physics at different speeds: L* is where the meeting rate equals the
orbital frequency. Unify: one action, two limits. **Script:**
`scripts/s22_formB_calm_unify.py`. **Kill:** the two limits need
different kappa.

## What is *not* a door (do not re-propose)

kappa hunts by menu (E8); disc speeds and edge-on discs; lone pairs;
dwarf pairs; sinking star clusters; another gas simulation (FTC1);
Λ = ρ_Λ^{1/4} as UV cutoff (Lee, 12.25 meV); one-blind-variable state law
(A0S1, refuted 3.80σ); share–κ tie X = 16/3 (XKP1); G0b by formation
dynamics (TFD3).
