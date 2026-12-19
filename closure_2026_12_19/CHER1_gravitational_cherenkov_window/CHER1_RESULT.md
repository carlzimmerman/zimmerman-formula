# CHER1 result — Cherenkov radiation closes CONE1's subluminal window unless the new modes stop coupling above ~TeV

**Graded word (as frozen): `CHER1-WIDE-WINDOW-SURVIVES`, 5/6 checks (C4 premise fails, so C3 governs).**
**Post-run verification WITHDRAWS it in substance.** The graded run's two pre-registered simplifications both point the
wrong way, and the converged numbers say: **as an effective theory valid up to the cosmic ray's momentum, every
subluminal choice in CONE1's window is excluded by about ten orders of magnitude.** It survives only if the extra
modes' coupling to matter is cut off below ~0.3–1 TeV (100 Mpc paths) or ~30–110 TeV (10 kpc paths).
Information only. No gate word moves. Frozen v3s κ = 1/2 stays FITTED; footings computed separately, never pooled.

## The graded run (`cher1_cherenkov.py`, charter + addenda A1–A3, `cher1_cherenkov.out`)

| check | result |
|---|---|
| C1 reproduction | L33 control 1.0675e22 m (rel 4.3e-4); Moore–Nelson (4.1) recomputed 1.88e-15; reference v²sin⁴θ law to 1e-120 |
| C2 vertex | the theory's tensors couple exactly as GR's (rel 2e-121); every strength finite |
| C3 linear | strength at zero field falls as 1/k² (6.4e-24 at kL★ = 1e12); D ~ 1e80 m |
| C4 Milgrom premise | **FAILS**: the strength does not fall faster than 1/y in the cosmic ray's own field |
| C5/C6 | every η row "survives" under C3, word WIDE-WINDOW-SURVIVES |

Mutations bite as registered: M1 (no coupling) and M2 (no channel) give D = ∞ everywhere; M3 (coupling ×1e3) moves the
governing D by exactly 1e6. Lean `SurvivalBound.lean` (survival ⟺ I ≤ 2ℓ_M/path; D antitone in the strength; coupling
scaling 1/c²; linear form antitone): 4 theorems, standard axioms, exit 0; flipped twin fails all 4.

## Why the graded word is wrong (`cher1_converged.py` → `cher1_converged.out`, written after the run)

1. **The k-extrapolation was not converged.** A1 step 6 fitted a power law to kL★ = 1e10 and 1e12 whenever they differed
   by more than 1e-3. They differ by 16 % because the strength is still settling. Computed directly, it is **flat from
   kL★ = 1e14 to 1e30** (y = 1: 3.2718e-19 at every k). The power law had pushed it down by orders of magnitude.
2. **C3 ignored the cosmic ray's own field.** At zero field the new modes barely couple (∝ 1/k²). In any field they
   couple through the background P̄. The converged strength rises with the field and **saturates at
   S∞ = (8/3)(a₀L★/c²)²** for y ≳ 100: 1.586e-18 (canonical) and 2.317e-18 (alt). It is the same for every η from
   1 + 1e-6 to 4. Like Elliott–Moore–Stoica's longitudinal aether mode, **the emission does not vanish as the mode speed
   approaches c.**
3. **Milgrom's screening does not happen here.** The action screens strong fields through W″, a mass-like stiffness.
   Radiation at wavelengths far below L★ is governed by the gradient terms γ_L k², so the mass-like screening never
   reaches it (C4's fail, now explained).

With S∞ from the cosmic ray's near field up to k = p (coherent emission):

| footing | 1e19 eV | 1e20 eV | cutoff needed, 10 kpc | cutoff needed, 100 Mpc |
|---|---|---|---|---|
| canonical | D = 3.7e10 m | D = 3.7e7 m | ≤ 1.1e5 / 3.5e4 GeV | ≤ 1.1e3 / 347 GeV |
| alt | D = 2.5e10 m | D = 2.5e7 m | ≤ 9.1e4 / 2.9e4 GeV | ≤ 907 / 287 GeV |

(cutoffs for 1e19 / 1e20 eV). A 10 kpc path is 3.1e20 m.

## What this means for making it work

- **Subluminal needs new physics near the TeV scale.** The P sector's coupling to matter must switch off (form factor,
  EFT cutoff, or a UV completion) above roughly 0.3–100 TeV. That is a real, sharp requirement, not a closure of the law.
- **The other door is mildly superluminal and causal.** For η slightly below γ_L the scalar and vector fronts are faster
  than light, Cherenkov emission is kinematically forbidden (Moore & Nelson; Elliott, Moore & Stoica; the record's L33
  E2), and a preferred-frame theory keeps causality through its foliation (L33; Bruneton & Esposito-Farèse). That is
  CONE1's HEALTHY-CAUSAL-NOT-SUBLUMINAL branch. It brings back the superluminality CNG1 discussed, but in the form that
  khronometric theory already accepts.
- Either way the galaxy law, a₀ and κ are untouched (CONE1 C6).

## Limits

- The near field of a point particle is treated classically down to k ~ p, and the background P̄ is the static
  saturated value. Both are idealisations; a Lorentz-contracted field and quantum near-field effects were not modelled.
- The strength is computed at one background angle for the k and y scans and angle-averaged for S∞; the 8/3 ratio is
  reached at y = 1e8 (2.6666666).
- The graded C3 parton factor (0.0052) and Elliott–Moore–Stoica's fragmentation treatment change D by ~100, not the
  conclusion.
- Khronon PPN and BBN bounds on β, and the strong-coupling scale of the k⁴ scalar (C5 H8), were not combined with the
  TeV cutoff here. Whether the record's own EFT cutoff sits below ~TeV is the natural next question.

Footings computed separately and never pooled. Frozen v3s κ = 1/2 FITTED.
