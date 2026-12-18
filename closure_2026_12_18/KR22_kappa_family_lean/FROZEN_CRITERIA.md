# KR22 — one-parameter kappa family, crisp and Lean-certified

Lane `closure_2026_12_18/KR22_kappa_family_lean`. Charter committed **alone**, before this lane's
Lean file, script, outputs or numbers (a scratch algebra check was done pre-charter; no lane file
existed before this commit). Information only; adopts nothing; changes no gate word; **frozen
v3s κ = 1/2 FITTED unchanged; footings never pooled.**

## Question

Red-team KR21 showed that K18's "two routes" are one fixed number in two normalisation dresses.
Replace that with the actual one-parameter theorem and certify it in Lean:

- Let \(H^2=8\pi G\rho/3\), \(a_T=\alpha\,cH/(2\pi)\), \(a_0=a_T\sqrt{3\pi/8}\), and
  \(\kappa=a_0/(c\sqrt{G\rho})\). Then **\(\kappa=\alpha/2\)**.
- Hence **\(\kappa=1/2\iff\alpha=1\)** (TVP-T); Unruh matching \(\alpha=2\pi\) gives
  \(\kappa=\pi\).
- For the critical-sphere construction \(a_0=(cH/2)/f\), **
  \(\kappa_{\rm sph}=Z/(2f)\)**, \(Z=\sqrt{8\pi/3}\); its own value is \(Z/2=1.4472\ne1/2\);
  it equals \(1/2\) only at \(f=Z\).
- The two normalisations agree (\(\alpha/2=Z/(2f)\)) iff \(f=Z/\alpha\): the agreement is a
  choice of normalisation, not independent support.

## Frozen checks (F0–F7)

- **F0** Lean library `KappaFamily` proves the seven statements: `kappa_alpha_family`,
  `alpha_half_iff`, `unruh_kappa_pi`, `sphere_kappa_footing`, `sphere_own_kappa`,
  `sphere_own_kappa_ne_half`, `tvp_sphere_match_iff`.
- **F1** `lake build KappaFamily` exit 0; `lake env lean KappaFamily.lean` exit 0; all
  `#print axioms` lines `[propext, Classical.choice, Quot.sound]`; `sorryAx` 0.
- **F2** Captures record the seven names; total becomes **94 captured theorems / 15 libraries**
  (87 + 7).
- **F3** Python `kr22_kappa_family.py` normal **8/8 PASS** exit 0; check α=1→1/2,
  α=2π→π, α/2=1/2 iff α=1, sphere own κ=Z/2=1.4472, f=Z→1/2, f=1→not half, match iff f=Z/α,
  and Lean capture names.
- **F4** MUTATE (`KAPPA_KR22_MUTATE=1`) sets the thermal normalisation to Unruh α=2π and the
  sphere footing to f=Z/α; declared result **4/8**, exit 1 (the α=1 half, α/2 iff α=1,
  sphere f=Z half? and capture? choose exact in script; no hand flips).
- **F5** Wording unchanged on frozen v3s and gate words; no number in K9–K21 changes.
- **F6** The new Lean library is installed in `fable_independent_2026/lean_2026` with its own
  `[[lean_lib]]` entry, defaultTargets unchanged.

Verdict: `KAPPA-FAMILY-LEAN-CERTIFIED`; the residual physical input is stated as α (TVP-T) and
the footing f, not hidden in a tautology.
