# ERGO1 wave 2 — full-record static reduction and the covariant gate

2026-12-30. Parent synthesis of two independently rebuilt lanes. Information only; adopts
nothing; moves no gate word. `kappa = 1/2`, `5.41`, and `L*` are FITTED; canonical and
alternative footings are computed separately and never pooled. Cold dark energy is a field
component, never a particle.

Sources: `wave2/static_reduction/RESULT.md` (34 Lean targets, 12 false twins) and
`wave2/covariant_gate/RESULT.md` (9 Lean targets plus `all`, 5 false twins). The parent
re-ran both builds, the W2-A numeric suite (11/11), and the W2-B symbolic suite (16/16).

## 1. The full-record spherical law is piecewise, not the wave-1 truncation

The record's static relation is

```
D = g_c/a0,   g = a0 E(D),   g = g_N + g_c
D = max(D0, E/(1+E)) + eps E,   D0 = 0.0741, eps = 0.003 .
```

Define

```
Ec    = D0/(1-D0)                    = 0.0800302408467437
Dthr  = D0 + eps Ec                   = 0.07434009072254023
gNthr = a0 D0 (D0-eps)/(1-D0)         = 0.005690150124203478 a0 .
```

Then, exactly:

- **Outer branch** (`g_N >= gNthr`, equivalently `E >= Ec`):
  `g_N = g^2/(a0+g) - eps g`. This is the familiar law; at `eps=0` it is form B.
- **Threshold branch** (`0 < g_N < gNthr`):
  `E = (g_N/a0 + D0)/(1-eps)`, `g = a0 E`, `D = D0 + eps E`. The outer formula is false
  here, with exact defect `a0 (D0 - E/(1+E)) > 0`.
- At `g_N = 0` there are two algebraic solutions: the active threshold solution
  `E = D0/(1-eps)` and the dead one `(D,E)=(0,0)`.
- A calm static algebraic solution exists iff `g_N >= -a0 D0`; it is unique for `g_N > 0`.
  For `-a0 D0 < g_N <= 0` there are two, and below `-a0 D0` there are none.

Two consequences are physically important:

1. The full relation has a floor `g -> a0 D0/(1-eps)` as `g_N -> 0+`; it does **not** reach
   the deep-MOND limit `g = sqrt(a0 g_N)`. Wave 1's exact BTFR correction is the `eps=0,
   D0=0` truncation, not the full record.
2. Applying the outer formula below `gNthr` is a real error, not a convention. At
   `g_N = 0.003 a0`, it infers `g = 0.05795 a0` instead of `0.07733 a0`, a 77% error in
   `g_N`.

## 2. The pointwise law is not the static disc equation

For a general body the record writes
`div[mu(|g|/a0) g] = -4 pi G rho_ordinary`, `mu(x)=x/(1+x)-eps`. W2-A proves the algebraic
reduction for a regular spherical radial flux. Off spheres, an exact counterexample shows
why the pointwise prescription is not enough:

```
s = sqrt(x^2+y^2),  g_N = (-y,x)/s,  g = 2 g_N,
a0 = 994/503,  eps = 3/1000.
```

Then `|g_N|=1`, `|g|=2`, `mu(|g|/a0)=1/2`, so `mu g = g_N` and `div g_N=0`; yet
`curl g = 2/5 != 0` at `(3,4)`. The algebraic field satisfies the divergence equation but is
not a gradient, hence is not the static AQUAL field. No pointwise variational principle for
discs is claimed. The W2-C empirical lane is therefore explicitly a test of the record's
algebraic RAR prescription, not of the exact disc field equation.

## 3. The covariant gate is a scoped obstruction, not a fake completion

Inside the recorded HFA1 class (one vector, one invariant `F^2`, `Q=L_E`, HFA1 T2 stress
structure, algebraic helper), Lean proves:

```
c_extra^2 = Q/(s Q')
Equal(Q,a0)  =>  Q(0)=0, Q'(0)=1, Q''(0)=-2/a0
             =>  c_extra^2 = 1 + s/a0 + O(s^2) > 1  at weak field
Qlaw = a0 s/(a0+s)  =>  c_extra^2 = 1 + s/a0  exactly
```

The helper energy's law-branch curvature is `-a0 D < 0`; the mirror has `+a0 D > 0`, so the
sign test has teeth. `Equal(k Qlaw a0) a0` forces `k=1`, but no action term derives the
charge/mass ratio: **the match is inserted, not explained**.

Escapes outside the proved class: a second invariant, derivative terms, a constraint or
preferred-frame field, different stress structure/field content, or a non-smooth action.
The record's constraint push removes the propagating vector sector and is foliation-based,
not Lorentz covariant. No universal no-go, covariant completion, global existence, black-hole,
PPN, or nonlinear-stability claim is made.

## 4. The footing identity is now explicit

With `Z = sqrt(32 pi/3) = 5.788810036466141` and the flat-Friedmann premise:

```
canonical:   a0 = sqrt(Omega_Lambda) c H0 / Z
alternative: a0 = c H0 / Z
ratio:       a0_canonical = sqrt(Omega_Lambda) a0_alternative .
```

Numerically `c H0/Z = 1.1312035414e-10 m/s^2` and
`sqrt(Omega_Lambda) c H0/Z = 9.3603293e-11 m/s^2`, reproducing the quoted footings to their
4-5 digit rounding (`3.1e-6` relative). This is an identity under the stated density
premise, not a derivation of `kappa`, `Omega_Lambda`, or `H0`.

## 5. What remains open

- The graded W2-C full-branch RAR/SPARC comparison with distance, inclination, gas, stellar,
  and noise nuisances. It is running under a protocol committed before outcomes; no result is
  adopted here.
- A mechanism deriving charge/mass = 1 and the potential's `a0` coefficient.
- A completion outside the HFA1 class, or an honest preferred-frame theory with its failures
  repaired. The record's satellite, Milky Way, and cluster-galaxy failures stand.
- A derivation of `D0`, `eps`, the exterior cold charge, and a real edge observable. The
  sharp shell ratio `12.4953` remains below the record's required `X >= 14` and is not a
  lensing success.
- Well-posedness, stability, black holes, PPN, and cosmological perturbations.

Termination: wave-2 theory synthesis; no adoption; no gate movement; footings never pooled.
