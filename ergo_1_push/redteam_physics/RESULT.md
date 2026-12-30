# redteam_physics result — ERGO1's static principle is not a covariant theory: it is the record's b=1 law with the record's threshold and eps removed, and the selection theorem is a normalization inside a chosen family

2026-12-30. **Word: RED-TEAM REPORT, not a candidate theory.** Information only; adopts
nothing; moves no gate word. No data were read. Footings canonical / alt are kept separate.
Verdicts are by the letter of [FROZEN.md](FROZEN.md), written before any check here.

**Answer in one sentence.** P1–P4 are not four independent laws: P2 is a property of P1's
own root whose selection is the normalization `lim g_c = a0 = a0/b|b=1`, P3 is a definition,
P4 is a renamed fitted `kappa = 1/2`; P1 already carries the deep-MOND law and the BTFR for
every `b`; P1/P2 reproduce the record's static sector only at `D0 = 0, eps = 0` in spherical
one-body reduction; and an exact covariant embedding of the b=1 law is impossible in the
recorded Lorentz-covariant field class (HFA1 T4/T5 + D04 N1), the only surviving route being
the record's own preferred-frame, non-propagating push — which is itself the theory on
record that fails satellites, the Milky Way and cluster galaxies.

## Citation keys (exact paths)

| key | file |
|---|---|
| FP | `ergo_1_push/FIRST_PRINCIPLES.md` |
| RD | `ergo_1_push/README.md` |
| FALS | `ergo_1_push/FALSIFIERS.md` |
| PJ | `ergo_1_push/premises.json` |
| LL | `ergo_1_push/lean/GravityFirstPrinciples.lean` |
| BL | `ergo_1_push/lean/build.py` |
| AP | `ergo_1_push/audit_premises.py` |
| CG | `ergo_1_push/lean/CeilingGeneral.lean` (in tree, not in BL capture list) |
| FTC2 | `closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md` |
| HFA1 | `closure_2026_12_28/HFA1_a_smooth_action_with_a_helper_field/RESULT.md` |
| D04 | `hy_41_flash_push/waves/w1_d04/RESULT.md` |
| NCC1 | `closure_2026_12_25/NCC1_what_the_law_of_galaxies_takes/RESULT.md` |
| WPW1 | `closure_2026_12_26/WPW1_why_the_push_matches_the_weight/RESULT.md` |
| QW7D | `qwen_4_push/AGENTS_2026_12_12/QW7D_G16_SHAPE/FROZEN_CRITERIA.md` |
| TID3 | `closure_2026_12_26/TID3_does_the_outside_pull_stretch_star_clusters/FROZEN_CRITERIA.md` |
| VER | `prep_2026/equation_book/VERIFY.md` |

## Verdicts

| criterion | verdict |
|---|---|
| C1 independence of P1–P4 | **FAIL as claimed.** Weak non-entailment only; P2 formulation-dependent on P1; no Lean independence theorem |
| C2 record match | **NO-MATCH.** P1/P2 = record only at `D0=0, eps=0`, spherical one-body; record's `eps` breaks the ceiling at `g/a0 = 17.764`; `D0>0` deletes P1's minimiser below threshold |
| C3 covariant embedding | **ONLY-CONSTRAINT-PREFERRED-FRAME.** No Lorentz-covariant local-field completion in the recorded class; the surviving route is FTC2's push, not a covariant field |
| C4 b-family host | **HOSTS-b1-ONLY.** `E_b(D) != E_1(D)` for every `b != 1`; b≠1 needs a new action |
| C5 prior art | **NOVELTY-NOT-ESTABLISHED.** b=1, a0-line, cubic term, family structure all on record; only the exact `F_b` parametrization is unmatched |

Reproduction: `python3 -B redteam_physics.py` (all 59 checks true; `results.json`).
No number below is quoted from another wave-1 lane.

---

## 1. C1 — independence of P1–P4

**The claim.** FP:10-13 names P1–P4 "new laws or readings"; PJ:4-7 gives all four
`"depends_on": []`; FP:182 says "Lean proves their consequences and mutual independence";
FP:109-110 says `family_without_ceiling` "proves the independence statement".

**What is actually true.**

1. **P2 is not a statement independent of P1.** `CalmCeiling a0 b` is defined over
   `calmRoot a0 b gN` (LL:49-52), and statement (2) quantifies over `g_c,b` (FP:39-45).
   Remove P1 and P2 has no referent. PJ:5 nevertheless records P2 as `depends_on: []`.
   The sentence "no ... value of `b` ... occurs in P2" (FP:47) is literally false: `b`
   occurs in the definition and is the parameter P2 selects.
2. **The selection is a normalization.** The script shows that for every `b > 0`,
   `lim_{g_N -> oo} g_c = a0/b` (check `limit g_c as gN -> oo from below, general b`), and the
   companion file CG:21-51 proves exactly this (`CeilingValue (a0/b) a0 b` for every `b`).
   P2 says the ceiling value is `a0`; hence `b = 1`. That is the content of
   `ceiling_iff_b_eq_one` (LL:236). So the theorem selects the member whose asymptotic excess is
   the same number `a0` that already appears in the linear term of `F_b` — a relation between two
   parameters of the ansatz, not a law about nature. `exists_unique_calm_minimizer` (LL:319)
   holds for every `b`, as PJ:13 says.
3. **P1 already contains the leading galaxy law.** `F_b` is built so that the Euler–Lagrange
   equation is `x^2 + b g_N x = a0 g_N` (FP:29-31); at small `x` this is `g_c^2 = a0 g_N`,
   independent of `b`. The script verifies `v^4/(G M a0) = g^2/(a0 g_N) -> 1` as `g_N -> 0`
   for every `b` (`v4/(G M a0) -> 1 as gN -> 0 (every b)`). With P3 and P5 this is the BTFR
   `v^4 = G M a0`. Therefore FP:33 ("It does **not** contain the galaxy law") is true only for
   the finite-acceleration correction `1 + g/a0`, not for the law at leading order. What P2
   selects is the interpolation shape, not the presence of the law.
4. **P3 is a reading, not a law.** PJ:6 types it "reading"; FP:49-53 is a definition
   `g = g_N + g_c`. It requires P1 for `g_c` and carries no independent constraint.
5. **P4 is `kappa = 1/2` in other words.** FP:64-65 proves equivalence in both directions, and
   FP:159 admits "P4 is not an extra independent number hidden beside `kappa`". `kappa = 1/2`
   is FITTED on record (FTC2:13, FTC2:58, FTC2:170). Moreover `1/r_s^2 = G rho/c^2` (FP:60)
   is a definition of `r_s`, so the only content of P4 is `a0 = c^2/(2 r_s)`. As a "new law"
   (FP:55) it has zero content beyond a fitted number.
6. **No Lean independence theorem exists.** BL:26-40 lists the 33 captured theorems; none is an
   independence statement. AP:18-52 checks DAG acyclicity and premises-cite-no-proof; it does
   not test entailment between premises. So FP:182's "mutual independence" is not a captured
   theorem of the certificate.

**Verdict C1: FAIL as claimed.** The only surviving independence is the weak logical one:
no premise *entails* another (LL:308 `family_without_ceiling` is the honest core). P2 is
formulation-dependent on P1 and is a normalization; P3 is a definition; P4 is a restatement
of a fitted number. "Four named principles" overstates the structure.

## 2. C2 — P1/P2 against the record's static sector

The record's `W` (FTC2:51-54): with `D = 4 pi G |P| / a0` and `dW/d|P| = a0 E(D)`,

```
E = 0                                  for D below D0
max(D0, E/(1+E)) + eps E = D           above it;  D0 = 0.0741 H(z)/H0,  eps = 0.003
```

and `a0 = c²/(2 r_s)` is not in the action with a separate `r_s`; `a0 = kappa c sqrt(G rho)`,
`kappa = 1/2` (FTC2:58). Above threshold with `eps = 0`, solving `E/(1+E) = D` gives
`E = D/(1-D)`; with `D = g_c/a0` and `g = a0 E` this is `g_c = a0 g/(a0+g)` and
`g_N = g^2/(a0+g)` — P1 at `b=1` with P3 (FP:115-117). So the match is exact **only** in the
double limit `D0 = 0, eps = 0`. Three exact mismatches at the record's own parameters:

* **Threshold.** The record has `E = 0` for `D < D0`, so a calm charge at rest must have
  `g = 0`; there is no calm minimiser where `g > 0` (FTC2:53-54, FTC2:76). P1's calm root is
  strictly positive for every `g_N > 0` and every `b` (LL:146-156, LL:319; script check
  `P1 g_c at g_N -> 0+ (every b) = 0`). NCC1:30 states the same: the record's `Q` "goes to
  `a0 D0` at weak field, not to 0", so NCC1's two-way theorem says nothing about it. P1 is
  therefore *not* the record's static principle where the record's threshold is active — which
  is the whole edge region (FTC2:76, FTC2:130).
* **eps breaks the ceiling.** With `eps > 0`, `D = E/(1+E) + eps E`; `g_c = a0` is reached at
  `E = (-1 + sqrt(1+4/eps))/2 = 17.764263832232245` for `eps = 0.003` (script; canonical
  `1.6628e-9 m/s^2`, alt `2.0095e-9 m/s^2`). P2 asserts "strictly below `a0` for all
  `g_N`" (FP:39-44). False for the record at high acceleration. `eps` is in the action on
  record at all times (FTC2:54) and appears in the law as `-eps g` (FTC2:70); it is not
  quotiented out in ERGO1's F1 either (see §5).
* **Nonlocal static equation.** For a general body the record's static equation is AQUAL:
  `div[mu(g/a0) g] = -4 pi G rho_ordinary` with `mu(x) = x/(1+x) - eps` (FTC2:74), a nonlocal
  elliptic PDE. P1 is an algebraic *pointwise* minimisation at fixed `g_N`; the two coincide
  in spherical symmetry only (the field equation reduces to `mu g = g_N` then). P1 is not the
  record's static variational principle for discs, which is where the record's own Milky Way
  failure lives (FTC2:182).

**Verdict C2: NO-MATCH.** P1/P2 are the static sector of a *threshold-less, eps-free,
spherical one-body* truncation, not of the action on record. That truncation is a different
model in the edge region and at `g > 17.8 a0`, and it is not a field equation.

## 3. C3 — covariant embedding against HFA1 and D04

**What would count as an embedding.** An action in the recorded class that (i) gives the
`b=1` static law at rest, (ii) has a stable state (energy minimum at fixed own pull), (iii)
has no faster-than-light mode, (iv) does not put the charge/mass match in by hand and (v)
retains the exact law without a tuned derivative term. None is in the tree.

**The smooth route (HFA1)** gives (i) but violates (ii)–(v) exactly:

* (i) at rest: `Q(s) = a0 s/(a0+s)`, `g - Q(g) = g^2/(a0+g)` (HFA1:17-23).
* (ii) **NOT HELD BY ENERGY**: `d^2 f/d eta^2 |_law = -a0 D < 0`, a local maximum at fixed own
  pull (HFA1:29; D04:78-96 gives the exact number, `2.6x` the field energy at `s = a0`,
  `200x` at `s = a0/100`). HFA1:46 also keeps the word: "NOT HELD BY ENERGY is not touched".
* (iii) **OUTRUNS LIGHT**: `c^2 = 1 + s/a0 = e^eta > 1` for every `s > 0` (HFA1:31;
  D04:100-131, independent symbol routes).
* (iv) **THE MATCH STILL GOES IN**: scaling the fluid charge gives residual
  `a0 s(1-kappa_c)/(a0+s)`, zero only at `kappa_c = 1` (HFA1:32; D04:184-186); WPW1:1-3
  "NO REASON FOUND".
* (v) **NO ORDINARY DERIVATIVE TERM**: an ordinary `(grad eta)^2` term would have to be
  `< 4e-14` of an ordinary one (HFA1:33); D04:196-218 shows the tachyonic band is
  super-horizon only (crossover 200-650 Gpc), so the operative price is the tuning, not a
  fast instability.
* Also: mirror branch where fluid rests gives `Q = a0 s/(a0-s)` and the wrong sign (HFA1:30);
  no solution at all for magnetic-dominated fields (HFA1:34); the potential and charge are
  put in (HFA1:35).

**The even clock does not reach any of this.** D04:61-68: the clock adds exactly zero `eta`
terms and zero `eta` on `K_ij`, `Lam^m`, `N`, `N^i`; C1 is vacuous. C2 and C3 fail exactly
(D04:76-131). The clock's only effect is the trace-free metric kinetic term, i.e. removing
GR's conformal mode (D04:45-55); it lives in the metric sector, HFA1's prices in the
`eta/F` sector. **N1** (D04:146-157): inside HFA1's class, `Equal` at weak field forces
`c^2 = Q/(s Q') = 1 + s/a0 + O(s^2)` for *any* `Q` and *any* clock; preserving `Q` forbids a
subluminal cone. So the door "clock removes the prices while keeping `Q`" is a contradiction,
not a gap. A clock-shaped cure of C2 would flip `eta`'s curvature only at a weight that
destroys `Q` (D04:214-218). C4 gap: for a pure electric field `rho + p_parallel = 0`
identically, so the positivity premise behind the even clock's uniqueness is not covered in
vacuum (D04:163-179).

**NCC1 closes the remaining analytic door.** A local action smooth in `F^2` cannot give the
law: `Equal` requires a `|field|^3` term, and `odd_push` proves no such smooth action works
(NCC1:29). So the exact law needs either the non-analytic `|P|^3` or a helper field like
HFA1's `eta`, which brings the prices back.

**The only surviving route is the record's own push.** D04:220-228: restrict to
`A_i = 0, A_0 = phi`; then the field has no momentum, is elliptic/constraint, has no
transverse sector and `c_max = 1` vacuously with `Q` and the law untouched. That is exactly
FTC2's structure: the push `P^m` is constrained to the slice (FTC2:43), its potential `y`
is algebraic, and the clock's `n` supplies the slices (FTC2:31-33, 37-47). D04:220-228 names
it: "the record's own push structure ... not the clock". That action is foliation-preserving,
not Lorentz-covariant, and it is the only covariant *home* in the tree.

**Therefore:** an embedding of the static principle in a covariant action **is not available
without contradicting the recorded no-gos**. It would have to be either (a) HFA1's smooth
vector, which contradicts HFA1 T4/T5 and D04 N1, or (b) the record's constraint push, which
is a preferred-frame theory and already fails three tests (§5). A third route (second
invariant, boundary terms, different field content) is outside D04:254-255 and would be new
physics, not an embedding.

## 4. C4 — the b family has no home in any recorded action

Write the general `b` balance as `g_N = x^2/(a0 - b x)`, `x = g_c`, `g = g_N + x`. Then
`w = g/a0 = y(1 - (1-b) y)/(1 - b y)` with `y = x/a0`; the script verifies
`E_b(D) = D(1-(1-b)D)/(1-bD)`. For `b = 1` this is `D/(1-D)`, the record's `E` with
`eps = 0` (FTC2:54, 67-70). For `b = 2, D = 0.1` it is `0.1125` against `0.1111...`; the
difference is exact, not a branch choice (`E_b(D) differs from E_1 for b != 1 = True`).
So any `b != 1` member needs a different `W(|P|)`, i.e. a new action. FALS:66-74 already
rules that "a claimed rescue that changes `b` ... is a new theory". There is no
b-family in the covariant theory; the record's `W` hosts `b = 1` only, and hosts it because
it was chosen to (`W` "was chosen so that the law comes out", FTC2:62).

Also, `E_b` is what a covariant completion of `b != 1` would have to have; its asymptotic
`D -> 1/b` means the asymptotic `g_c` is `a0/b`. The record's `a0` is fixed by
`a0 = kappa c sqrt(G rho)` (FTC2:58), so a `b != 1` action would have *two* acceleration
scales, `a0` in `D = g_c/a0` and `a0/b` as the ceiling. The "one-scale" condition is the
statement that these coincide — again a normalization of the constitutive function.

## 5. C5 — prior art for the b=1 law, the a0-line, the cubic, and the family

The record itself already knows most of this; ERGO1 cites none of it.

1. **b = 1 is the standard "simple" MOND interpolation** `mu(x) = x/(1+x)`, equivalently
   `mu(x) g = g_N` with `g_N = g^2/(a0+g)`: FTC2:74 calls it "AQUAL's equation with the
   simple function"; TID3:5 calls it "the one of this programme"; QW7D:29
   states the identity `mu(x) = x/(1+x)`. Outside the repo this is the "simple" function of
   Famaey & Binney 2005 / Zhao & Famaey 2006 (e.g. arXiv:0804.1314, eq. 5), member `n = 1` of
   the standard family `mu_n = x(1+x^n)^(-1/n)` (arXiv:1605.03192, eq. 3).
2. **The rival a0-line is Milgrom 1999.** `g^2 = g_N^2 + a0 g_N` is Milgrom 1999's `mu_hat`
   (VER:36-45, sympy-verified there); its AQUAL interpolation is
   `mu(x) = (sqrt(1+4x^2)-1)/(2x)` (QW7D:31-32). So F1 is a comparison of two published
   interpolation functions — "simple" versus Milgrom 1999 — not a new-theory discriminator.
3. **The cubic free energy is prior art.** NCC1:29: the law "asks for a term `|field|^3` in
   the action"; `odd_push` proves no smooth-in-`F^2` action gives it. NCC1:5: Blanchet & Le
   Tiec 2008 eq. 4.22 already has the weak-field uniqueness of the first two coefficients;
   NCC1:66: "Nothing here is new physics. The law is Milgrom's (1983). A push with these two
   terms is Blanchet and Le Tiec's (2008, 2009)". NCC1:9: the "whole curve of the push in
   their action was chosen so that the law comes out"; FTC2:62 says the same for the record.
4. **One-parameter interpolation families are standard.** `mu_n` above is the textbook family.
   The `F_b` family is a *different* one-parameter quasilinear family
   (`w = mu/((1-mu)(1-(1-b)mu))`); no published match was found, and no novelty claim should be
   made without a search.
5. **The ceiling selection.** No prior art was found for "ceiling selects `b=1`". But it is a
   normalization: every `b` has natural ceiling `a0/b` (CG:21-51) and the deep-MOND limit is
   common to all `b`, so the selection fixes only the asymptotic excess, which is a convention
   on the ansatz. It is not an empirical or covariant selection.

**Verdict C5:** the b=1 law, the a0-line, the cubic term and the family idea are prior art;
the exact `F_b` parametrization and the "ceiling selects b=1" theorem are not found
elsewhere, but they are a normalization statement inside a chosen one-parameter family. No
new physics is established by the selection theorem.

## 6. Claims that must remain excluded

| # | claim | status | deciding citation |
|---|---|---|---|
| X1 | ERGO1 is a first-principles derivation of the galaxy law / a theory of gravity | EXCLUDED | FP:10-13, FP:182-183; P1 is chosen so the BTFR follows for all b (script) |
| X2 | "P1 does not contain the galaxy law" | EXCLUDED (false at leading order) | FP:33 vs `v4/(GMa0) -> 1` for every b, script; P1 x² term is `g_c^2 = a0 g_N` |
| X3 | "P1–P4 are mutually independent, proved in Lean" | EXCLUDED | FP:182; LL:49-52; PJ:5; BL:26-40 has no such theorem |
| X4 | "no value of b occurs in P2" | EXCLUDED | FP:47 vs LL:49-52 and FP:43 |
| X5 | P1 minimiser for every `g_N`, P2 strict ceiling for all `g_N`, as the record's static sector | EXCLUDED | FTC2:51-54, FTC2:76; eps crossing at `g/a0 = 17.764` (script); NCC1:30 |
| X6 | edge/shell (12)-(14) are consequences of P1–P4 | EXCLUDED as consequences; conditional on P8 | PJ:11 (P8 separate reading), PJ:18 (D7 depends on P8); FP:136-149; 12.4953 < 14 (FTC2:130) |
| X7 | F1's exact BTFR correction is the record's exact prediction | EXCLUDED | FALS:6-29 is `eps=0, D0=0`; record `eps=0.003` shifts v⁴ at `g_N=a0` by +0.706% (script); both kernels published |
| X8 | P4 a new independent law; `a0 = cH/Z` on both footings | EXCLUDED | FP:64-65 restates `kappa=1/2` (FTC2:170); FTC2:58; canonical ratio `0.827466 = sqrt(0.684701)` (script) |
| X9 | any covariant claim: field equations, GW speed, PPN, perturbations, black holes, nonlinear stability | EXCLUDED | FP:184-186; FTC2:229; D04:250-257 |
| X10 | the three failures are addressed or bypassed | EXCLUDED | FTC2:3-7, FTC2:11, FTC2:182-183, FTC2:203; FTC2:199 |
| X11 | P2 is a covariant one-scale principle | EXCLUDED | FTC2:31-33, 51-54, 67; CG:21-51 |

## 7. Missing theorems / observables, ranked by leverage

Leverage = number of ERGO1 or record claims the item gates, divided by the length of the
known route. All ten are needed before any "airtight physical theory" language is earned.

| rank | id | type | item | gates | current status |
|---:|---|---|---|---|---|
| 1 | R1 | theorem | **Covariant completion dichotomy**: in the recorded class (one invariant `F^2`, one propagating vector) no action gives b=1 with both an energy minimum and a subluminal cone; the only completion is the preferred-frame constraint push | all "theory" language; closes HFA1 | pieces: HFA1:29-33, D04:146-157, NCC1:29, D04:220-228; scope limit D04:254-255 |
| 2 | R2 | theorem | **Match theorem**: derive charge/mass = 1 and `Equal` `Q = s - s²/a0` from the action | P1's `a0` coefficient, the whole b=1 law, cluster/satellite dynamics | WPW1:1-3 NO REASON FOUND; HFA1:32; D04:184-186; NCC1:29 |
| 3 | R3 | theorem | **Static reduction theorem**: what FTC2's covariant static sector (with `D0`, `eps`, AQUAL PDE FTC2:74) reduces to; relation of P1/P8 to it; the free boundary as a variational inequality | P1, P2, P8, F2, "static variational principle" wording | P1 = `D0=eps=0`; record's `Q` fails Equal (NCC1:30); discs nonlocal (FTC2:74, FTC2:182) |
| 4 | R4 | theorem + observable | **Threshold/edge theorem and exterior charge**: derive `D0 = 0.0741 H(z)/H0`; compute the exterior free cold charge so total cold/ordinary `X` can be compared with lensing (`14-34 / 14-42`, FTC2:130) | F2, "every galaxy has an edge" | `D0` fitted (FTC2:172); P8 assumed; 12.4953 < 14 (script) |
| 5 | R5 | theorem | **kappa = 1/2 from the action**: reconcile 900+ failed tries (FTC2:170), KNP1 non-selection `0.09-0.6`; state canonical `a0 = sqrt(Omega_Lambda) cH/Z` separately | P4, F3, vacuum chain | FTC2:13, 58, 170; FP:63-65; script ratio 0.827466 |
| 6 | R6 | theorem | **Well-posedness / stability** of the constraint-push system: global existence/uniqueness, vacuum, black holes, G8 | whether the only covariant home is consistent | OWH15 at-most-one in a box `<= 1.9 c/H` (FTC2:230); G8 NOT DECIDED (FTC2:155); FTC2:229; D04:163-179; D04:250-257 |
| 7 | R7 | theorem | **Frame/foliation theorem**: "calm at rest" and the ceiling are slice statements; covariant definition or no-go | any covariant use of P2 | FTC2:31-33, 51-54, 67 |
| 8 | R8 | theorem | **Non-spherical static theorem**: is the pointwise `F_b` minimiser the static limit for discs, or must the nonlocal `div[mu_b g] = 4 pi G rho` be used | selection theorem for real discs; MW failure | FTC2:74, FTC2:182; ERGO1 is spherical (FP:126-134) |
| 9 | R9 | observable | **Pre-registered discriminators**: (a) BTFR transition form B vs a0-line with `eps=0.003`; (b) edge/lensing with exterior charge; (c) footing-specific independent `kappa` | F1-F3, empirical adequacy | FALS:6-65; FTC2:207-213; no data read here |
| 10 | R10 | theorem | **Inheritance theorem**: any completion keeping one shared push inherits the record's three failures; prove or find an escape | viability of P1–P4 in any completion | FTC2:3-7, 182-183, 203; FTC2:11 |

## 8. Departures / surprises

1. The record's ceiling is **not strict**: `eps = 0.003` crosses `g_c = a0` at
   `g/a0 = 17.764263832232245` (`1.6628e-9` canonical, `2.0095e-9` alt, script). P2's
   "for all `g_N`" is exact only at `eps = 0`.
2. `a0 = cH/Z` with `H² = 8 pi G rho/3` is the **alt** footing (`rho = rho_crit`, FTC2:58).
   On canonical (`rho = rho_Lambda`) the factor is `sqrt(Omega_Lambda)`:
   `a0_can/(cH/Z) = 0.8274664073550212 = sqrt(0.6847006553010259)` (script). FP:160-165
   presents the flat Friedmann premise with `rho_Lambda` and omits this factor; the Lean
   theorem `a0_eq_cH_div_Z` (LL:619-655) is algebraically correct for one `rho` and does not
   distinguish footings.
3. At `g_N = a0`, the `eps` term shifts `v^4/(G M a0)` from `2.618033988750` to
   `2.636515932698` (+0.706%, script). F1's exact table (FALS:8-23) is `eps = 0`.
4. `M_shell/M_b = 12.49527665317139` fits ERGO1's arithmetic (FP:212) but is below `14`, the
   low end of the record's own required `X` (FTC2:130: lensing asks `14-34` canonical,
   `14-42` alt). No comparison is made anywhere in ERGO1.
5. CG:21-51, written after the frozen build and outside BL:26-40, itself proves every `b` has
   natural ceiling `a0/b`; that turns P2 into a normalization and should be acknowledged in
   FP:37-47 rather than left as "no value of `b` occurs".
6. The certificate's own checks are sound for what they are: `exists_unique_calm_minimizer`
   for every `b` (LL:319), `ceiling_iff_b_eq_one` (LL:236), the exact gap identity
   (FP:74), the SdS negative control (FP:167-169), and the arithmetic in FP:207-226 all
   reproduce (script, 59/59 checks true). The red team does not dispute the Lean.

## 9. Limits

* Desk audit only; no data; no gate word; nothing adopted; no file outside
  `ergo_1_push/redteam_physics/` written or committed.
* D04:254-255's scope is honored: N1 is proved for HFA1's class (one invariant `F^2`, a
  single field, the T2 stress structure). R1 is a conjecture-to-be-proved, not a theorem.
* The prior-art statement for `F_b` is "no published match found", not "new"; no systematic
  literature search was done for this lane beyond the record's own prior-art notes and two
  web queries.
* C2's "spherical one-body reduction" of P1 is read from the equations; no new theorem is
  proved here about it (that is R3).

Termination: redteam_physics; information only; adopts nothing; moves no gate word;
`kappa = 1/2` and `5.41` FITTED; footings never pooled.
