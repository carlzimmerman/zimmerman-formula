# KR22 — one-parameter κ family, crisp and Lean-certified

Lane `closure_2026_12_18/KR22_kappa_family_lean`. Charter `FROZEN_CRITERIA.md` committed alone
(`e2804e89ae`) before this lane's Lean file/script/output. Information only; adopts nothing;
changes no gate word; **frozen v3s κ = 1/2 FITTED unchanged; footings never pooled.**

**Verdict: `KAPPA-FAMILY-LEAN-CERTIFIED`.**

## What is crisp

Assume only standard Friedmann and the TVP dictionary:

\[
H^2=\frac{8\pi G\rho}{3},\qquad
a_T=\alpha\,\frac{cH}{2\pi},\qquad
a_0=a_T\sqrt{\frac{3\pi}{8}},\qquad
\kappa=\frac{a_0}{c\sqrt{G\rho}} .
\]

Then exactly

\[
\boxed{\kappa=\frac{\alpha}{2}},\qquad
\boxed{\kappa=\frac12\iff\alpha=1}.
\]

TVP-T is the choice \(\alpha=1\); Unruh–KMS matching is \(\alpha=2\pi\), giving
\(\kappa=\pi\) — not 1/2. The residual physical input is therefore a single number \(\alpha\),
displayed rather than hidden in a tautology.

The critical-sphere construction with footing \(a_0=(cH/2)/f\) has the parallel exact family

\[
\kappa_{\rm sph}=\frac{Z}{2f},\qquad Z=\sqrt{\frac{8\pi}{3}},\qquad
\kappa_{\rm sph}=\frac12\iff f=Z.
\]

Its own value is \(\kappa_{\rm sph}=Z/2=1.447202509\ne1/2\) (at \(f=1\)); it reaches 1/2 only
through the definitional footing \(f=Z\), i.e. \(a_0:=g(R_H)/\sqrt{8\pi/3}\). The two
normalisations agree iff

\[
\frac{\alpha}{2}=\frac{Z}{2f}\iff f=\frac{Z}{\alpha}.
\]

So the K18 "two routes" are one coefficient in two normalisation dresses; the one-parameter
family makes that explicit.

## Lean certificate: new 15th library `KappaFamily`

`KappaFamily.lean` (lane and `fable_independent_2026/lean_2026` copies identical) proves:

| theorem | statement |
|---|---|
| `kappa_alpha_family` | \(H^2=8\pi G\rho/3,\ a_T=\alpha cH/(2\pi),\ a_0=a_T\sqrt{3\pi/8}\implies\kappa=\alpha/2\) |
| `alpha_half_iff` | \(\alpha/2=1/2\iff\alpha=1\) |
| `unruh_kappa_pi` | \(\alpha=2\pi\implies\kappa=\pi\) |
| `sphere_kappa_footing` | \(a_0=(cH/2)/f\implies\kappa=Z/(2f)\) |
| `sphere_own_kappa` | \(f=1\implies\kappa=Z/2\) |
| `sphere_own_kappa_ne_half` | \(Z/2\ne1/2\) |
| `tvp_sphere_match_iff` | \(\alpha/2=Z/(2f)\iff f=Z/\alpha\) |

`lake build KappaFamily` exit 0 (3149 jobs); `lake env lean KappaFamily.lean` exit 0; all seven
`#print axioms` lines are `[propext, Classical.choice, Quot.sound]`; `sorryAx` 0. With the
existing 14 Kappa libraries the total is **94 captured theorems / 15 libraries**.

## Python checks

`kr22_kappa_family.py`: normal **8/8 PASS** exit 0; MUTATE (`KAPPA_KR22_MUTATE=1`, sets
\(\alpha=2\pi\) Unruh and \(f=Z/\alpha\)) **4/8** exit 1 (C0, C1, C4, C6 fail; C2, C3, C5, C7
survive). No check is flipped by hand.

## Scope

- The algebra is exact and machine-checked; it does **not** derive \(\alpha=1\) from a deeper
  principle. That is the honest remaining physical input (and its stiffness is
  \(K=16\hbar/(c^2H_\Lambda)\) for \(E=\tfrac12K|A|^2\)).
- K9–K21 numbers, gate words and frozen v3s \(\kappa=1/2\) FITTED are unchanged.
- Files: `FROZEN_CRITERIA.md`, `KappaFamily.lean`, `KappaFamily_build.out`,
  `KappaFamily_axioms.out`, `kr22_kappa_family.py`, `.out`, `_MUTATE.out`,
  `kr22_results.json`, `kr22_results_MUTATE.json`, this note; installed copy and 15th
  `[[lean_lib]]` in `fable_independent_2026/lean_2026/lakefile.toml`.
