# OPR3 result: the health row S14b

**The energy of small waves on form B's galaxy medium is now proved nonnegative and exactly conserved, with no growing mode, on all of R^3 with the centre included and no smoothness asked of the medium. The row still cannot honestly be called closed, because the wave equation itself is not derived in Lean from the action.**

Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* are FITTED. The row's word belongs to the
spine's owner lane; proposed text is in `OPR3_SPINE_PATCH.md`. Criteria: `FROZEN_CRITERIA.md`, committed alone before
any proof (64285ce2c3). Frozen word reached: **DONE** (A1 to A6, B1 to B5, W, X, and the stretch twin).

## In plain words

- **What was missing.** ELV1 A6 proved "no growing mode" for the galaxy only if the energy is conserved, and could not
  prove that at the centre, where the medium is continuous but not known to be smooth.
- **Why smoothness is not needed.** Average the wave over a short time h. The average is a wave again, and its velocity
  is a difference of two allowed functions, so it may be put into the equation as a test function. Its energy is then
  constant, and h -> 0 gives the energy of the wave itself. No derivative of the medium is ever taken.
- **What follows.** The total int K psi_t^2 can never exceed twice the starting energy, so the L^2 size of a wave grows
  at most linearly in time. An exponentially growing mode is impossible.
- **Such waves exist.** For every start with finite energy there is exactly one wave, for all times. ELV1 A6 had no
  galaxy wave at all. So the theorem is not about an empty class.
- **The sign matters.** If the medium is negative the statement is false. Two explicit growing solutions are proved.

## What Lean proves here

All on [propext, Classical.choice, Quot.sound]. Exit codes are in `compile.txt`.

| frozen id | theorem (namespace OPR3) | statement |
|---|---|---|
| A1 | `energy_conserved` | every finite-energy weak wave conserves its energy; nothing asked of the medium, not even its sign |
| A2 | `energy_nonneg` | medium >= 0 gives energy >= 0 |
| A3 | `growth_linear` | L^2 size at time t <= size at 0 + sqrt(2 E) abs(t) |
| A4 | `no_exponential_growth`, `mode_oscillates` | no exponential growth; a mode exp(zt) f has Re z = 0 |
| A5 | `wave_unique` | the data fix the wave |
| A6 | `wave_exists` | a wave exists for all finite-energy data |
| B1 | `Medium.inner_core` | the form domain's inner product is int K conj(f) g + int sum G_ij conj(d_i f) d_j g on smooth functions |
| B2 | `Medium.weakPDE_iff` | testing with smooth compactly supported functions is enough; they need not vanish at the centre |
| B3 | `Medium.health` | A1 to A5 for every measurable, locally bounded, symmetric G >= 0 and 0 < k0 <= K <= k1 |
| B4 | `Medium.inclusion_injective` | the form domain is a space of functions if G is continuous and positive definite off a closed null set |
| B5 | `galaxy_health` | all of it for the record's `ELV1.D3.galG`, exceptional set = the centre |
| W | `galaxy_witness` | a galaxy wave starting from a smooth function that is not zero at the centre, energy > 0 at all times |
| X | `twin_negative_medium` | without medium >= 0 the bound A3 is false |
| stretch | `Twin.negative_medium_grows` | on R^3, in the record's notation: K = 1, G = -((1+r^2)^2/15) I, psi = e^t (1+r^2)^(-5/2) solves the equation everywhere and int psi^2 grows like e^(2t) |

Added after freezing, on the shell a < abs(x) < b (outer face held at zero, inner face free):

| theorem (namespace OPR3.Shell) | statement |
|---|---|
| `inclusion_injective`, `inclusion_dense` | the record's shell domain W sits in L^2 one to one, with dense range |
| `shell_chain` | the record's chain `chain_of_dense_form_domain` on W, with no hypothesis left on the domain: both operators are self-adjoint, are given by their weak forms, and obey the order comparison |

## The A22 checklist for S14b

Every record module named here was compiled from source in this lane (`compile_record.txt`, all exit 0), and its axioms were
printed by `OPR3_RecordAxioms.lean` (`compile.txt`): 54 record modules and 7 lane files, none failed.

| item | state | by which theorem | scope, and what is left |
|---|---|---|---|
| 1. shell form domain with Poincare-Friedrichs | **settled** | record: `QW5.S14bT.hasBoundedInclusion`; here: `Shell.inclusion_injective`, `Shell.inclusion_dense` | shell a < abs(x) < b, zero at the outer face. QW5's residual R1 (is this space a space of functions, and is it dense in L^2?) is closed here |
| 2. representation theorem, Neumann inner face | operator part **settled**; face part OPEN | record: `SPINE4.S14b.operator_selfAdjoint`; here: `Shell.shell_chain`; trace: `QW8.S14bTr.trA_bound`, `trA_ne_zero` | left: Gauss's flux formula on the ball, needed to read the free inner face as a Neumann condition on the whole domain (QW9) |
| 3. the medium's pointwise-to-operator bound | settled by the record | `SPINE4.S14b.medium_bounds` | bounded measurable operator fields with pointwise bounds |
| 4. the quadratic action | **OPEN** | none in Lean | computer algebra (KM1); off Minkowski numerics. Not attacked here |
| 5. R^3 local energy decay | settled for the constant medium; galaxy: item 7 | `ELV1.D3.morawetzIntegrationW_proved`, `witness_ne_zero` | smooth waves with compact support on a time window. A4's first version was about the zero wave only and stays withdrawn |
| 6. weighted Hardy, galaxy | settled: globally FALSE, true outside any ball | `ELV1.D3.galaxy_hardy_fails`, `galaxy_exterior`, `psiX_ne_zero` | not needed for health as proved here |
| 7. Morawetz, uniform host and galaxy | host settled; galaxy **OPEN** | `ELV1.D3.host_morawetz`, `host_factor`, `host_witness_ne_zero` | see the two readings below |
| 8. finite propagation speed | not proved; no longer needed for energy or growth | here: no theorem assumes compact support | **OPEN** as a statement about causality |
| 9. beyond post-Newtonian order, nonlinear stability | **OPEN** | none | HLT1 covers post-Newtonian order by computer algebra |

A6's own leftover, conservation at the centre, is **settled** (`galaxy_health`). ELV1's `growth_bound_galaxy` assumed it.

**Is any class empty?** Read off the statements: window waves (`shift_mem`, `shift_ne_zero`), Morawetz window class
(`witness_ne_zero`), host (`host_witness_ne_zero`), exterior Hardy (`psiX_ne_zero`), this lane's galaxy class
(`galaxy_witness`): each holds a nonzero element. A4's `MorawetzIntegration` class is {0} (NVA1) and is not used.

## Does the row need local energy decay?

**Reading 1: no.** The row's text (SPINE.md) is about signs: "K'' = 2 mu^2 >= 0", A > 0 "(no ghost)", B > 0
"(no gradient instability)". For R^3 it says the missing gap "is replaced by gapless health" and lists what
that is: the energy identity, conservation, E >= 0. Gate G8 asks for "no ghost, no gradient instability, causal". None
of these speaks of waves leaving. ELV1 A6's frozen criteria say
in words that no growing mode "is the meaning of 'healthy' used for S14b". A stable system need not disperse: a wave in
a closed box keeps its energy for ever and is healthy, and the row's own torus statement (T^3) has no decay in it. On this reading
decay is an extra.

**Reading 2: yes.** The residual list in the row's final-table entry names "the integrated local energy decay" as OPEN on
R^3, A22 lists it as item 5, and ELV1 patch 7 keeps the row OPEN partly for it. By A9 a residual named in the row
blocks it until it is proved or the owner lane removes it.

**Verdict.** Reading 1 is the better one: decay entered as the replacement for a spectral gap that R^3 does not have, and
what the gap was for (no growth) is now proved without it. The owner lane can drop item 7's galaxy part from the blocking list. That
alone does not close the row: item 4 blocks it on both readings, since A9 counts a computer-algebra step with no named
postulate as OPEN.

## Weak points

1. **The equation is assumed.** Everything here is about K psi_tt = div(G grad psi) with G = `galG`. Off Minkowski the
   step from the action to this equation is numerics in the record. HLT1's own post-Newtonian result has a different
   shape: Omega^2 = rho_tau (k^2/chi - K). There the coefficient rho_tau is negative in lobes around bodies in a host
   field, and there is a slow Jeans-type term. The hypothesis G >= 0 does not cover those regions; HLT1 finds a bounded
   rate there, by algebra.
2. **K is not defined for the galaxy** anywhere in the Lean record. The theorem holds for every measurable K between two positive
   constants. If the true K touches zero or is unbounded, it does not apply.
3. **Linear growth is allowed** by the bound. Whether it ever happens for the galaxy was not examined.
4. `galG` is one isolated round background with a softened centre. Existence for other backgrounds needs B4's hypothesis:
   field zeros in a closed set of zero volume. Conservation and no growth need nothing.
5. This lane's own author wrote and checked the proofs. No second person has read the statements.

## Departures from the frozen text

- A5 is proved without asking that J be injective (stronger than frozen).
- The shell theorems (`OPR3_Shell.lean`, items 1 and 2) were **added after the criteria were frozen**.
- The stretch twin's medium is not bounded on R^3, so it solves the equation pointwise (the record's own notion); it is not
  a member of the class `Medium` with a sign flipped. X is the twin inside the abstract class.

## Files

`OPR3_Abstract.lean`, `OPR3_Exists.lean`, `OPR3_Medium.lean`, `OPR3_Galaxy.lean`, `OPR3_Twin.lean`, `OPR3_Shell.lean`,
`OPR3_RecordAxioms.lean`; `build.sh` (one full build from an empty folder), `recompile_record.py`, `finish_build.py`;
outputs `compile.txt`, `compile_record.txt`.

How the build was done: `build.sh` was stopped by a reboot after 20 record modules. `finish_build.py` did the rest and all
lane files. There, modules of the shared Lean project were imported from that project's existing build, not from the fresh
copies. One module with no existing build there (`HLT1`) was copied by hand into the build folder. So each file has been compiled from source, but **one uninterrupted `build.sh` run has not been done**. The
shared build of `DRV1/PNDerive` is ten minutes older than its source, so `DRV1/PNDerive`, `Scalar` and `G8bChain` were compiled once more
in order, on top of each other (`compile_chain.txt`). A proof in Lean is not evidence about nature.
