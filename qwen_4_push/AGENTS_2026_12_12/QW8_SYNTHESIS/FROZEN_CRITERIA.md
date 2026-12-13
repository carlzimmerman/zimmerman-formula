# QW8_SYNTHESIS — FROZEN CRITERIA

Lane `qwen_4_push/AGENTS_2026_12_12/QW8_SYNTHESIS`. qwen_4_push wave 2026-12-12. This file is
committed ALONE, pathspec-only, with a private `GIT_INDEX_FILE` seeded from `HEAD`, before the lane
contains any script, number, `.out`, result JSON, twin or control.

Information only: **this lane adopts nothing and changes no gate word.** kappa = 1/2, the share 5.41
and L* are FITTED. Footings are never pooled; every footing-bearing number is printed per footing and
never averaged. No network. No fabricated number: every number in the report is either produced by a
committed script in this lane or read from a committed record file named inline with its commit.

## §1 The frozen question

Assemble the theory's **derivation chain** end to end, from the record's own objects, as eight links
L1-L8. For each link the deliverable is exactly:

1. **statement** — one sentence, in the record's own symbols, of what the link asserts;
2. **symbolic derivation** — the exact algebra (sympy literal identities where the record has them),
   reproduced by a committed script, with the check number that carries it;
3. **provenance** — the committed record file(s) the object is taken from, with the commit pin;
4. **check number** — `S<n>` from §4, or `—` where the link's content is a data reading;
5. **status** — exactly one of `DERIVED` / `POSTULATE` / `BROKEN` (§3), plus the break IDs (§5)
   carried by the link.

The lane's word is computed by `scripts/qw8syn_assemble.py` from the per-link statuses and the break
register, and printed by `scripts/qw8syn_check.py`; it is one of:

- `SYNTHESIZED (N breaks)` — all eight links assemble, each with a status, and every cited number
  reproduces at its printed precision (or is reported as a departure with both values);
- `INCOMPLETE (missing link: Lk)` — some link's statement, symbolic derivation or provenance cannot
  be pinned to the record (the missing link is named exactly, and everything that does assemble is
  still reported).

`N` is the number of **CONFIRMED** entries of the frozen break register (§5), computed in code. A
candidate shown by the checks to be repaired, or not to be a break, is recorded `NOT-A-BREAK` and is
excluded from `N`; it is still printed, with its evidence.

## §2 The eight links, frozen (what counts as each link's statement)

The link boundaries are frozen here, before any check is written.

**L1 — the action and its Euler-Lagrange equation.** The record's action
(`astra_63_push/THEORY.md`, read in QW5_ACTION_TERM with the disclosed attractive-potential reading):

    S = ∫ dτ { F[C,Q] + ∫₀^Λ dλ [ Xdot²/2 + (1+λ)/X ] }
    F[C,Q] = ∫ dx [ C_x²/(2 η² x²) + x² W(p) ],   W(p) = −|p| − log(1−|p|)
    W′(p) = p/(1−|p|),  W″(p) = 1/(1−|p|)²,  |p| < 1,  p = (Q−C)/x²

The link's statement: the C-slot EL is `(C_x/(η²x²))_x = −W′(p)`, equivalently
`C_xx − 2C_x/x = −η²(Q−C)/(1−|p|)`; and the Q-slot force is `∂L/∂Q = +W′(p)`.

**L2 — the carrier field equation.** The record's exact flux form and the non-local 3D statement:
`(N5)` = `C_ss/(η²s²) − 2C_s/(η²s³) = −W′(p)`; the exact flux `F_s = −(1/s²)∫₀^s s′² W′(p) ds′`;
the carrier-first inverse `u²p/(1−|p|) = B ⟹ p = B/(u²+|B|)`; strict convexity of `F[C,Q]` at fixed
`Q` (U1).

**L3 — the law.** The rest state of the frozen S2 action (`argon_push/AG4_law_from_action`, commit
`f111b2d8d6`): `K W_rem′(u) = u²/(a0 − n u)` gives `u² + n ḡ u = a0 ḡ`, i.e.
`g² = ḡ² + a0 ḡ + (2−n) ḡ u` with `g = ḡ + u`; at `n = 1` this is the canonical Form B law
`ḡ = g²/(g + a0)`, at `n = 2` the quadratic a0-line `g² − ḡ² = a0 ḡ`.

**L4 — a0: the scaling and the coefficient.** `a0 = kappa c sqrt(G rho_Lambda)`; the scaling theorem
(the one-dimensional exponent nullspace over `{G, rho_Lambda, c, a0}`, generator
`(1/2, 1/2, 1, −1)`); the coefficient census and the dS-Unruh balance
`g_eff(a) = sqrt(a² + c²H²) − cH`.

**L5 — the lensing / EFE saturated tensor.** The linearized operator
`μ_e[∇² + L0 ∂_e²]` with `L0 = dlnμ/dlnx`, the record's eigenvalues
`B_par = ν_e`, `B_perp = ν_e/sqrt(1+L0)`, `ν_e = 1/μ(x_e)`, `L0 = 1/(1+x_e)`, and the composition
`R_avg = (5/9)R(39.23°) + (4/9)R(90°)`, `γ_v = sqrt(1+R_avg)`.

**L6 — the empirical map.** The record's five empirical arms: RAR/SPARC (law arm
`0.05408747413646312` canonical / `0.05371797229149055` alt), SLACS (`f_DM(<R_E)` and the G10c
Salpeter ceiling), clusters (`G13a` `Z`), the MW (`K_z(R0, 1.1 kpc)`), and the footing bookkeeping
(canonical `9.3603e-11` / alt `1.1312e-10`, never pooled).

**L7 — the certificate.** `TheoryOfGravity.certified` (`QW6_MASTER_CERT/MasterGravityCert.lean`):
25 conjuncts, 9 premises, 0 sorry, axioms `[propext, Classical.choice, Quot.sound]`; the K12 discharge
of `SymmetriserExists` at the record's own magnitudes (`QW7D_K12_QSLOT/QW7D_K12.lean`).

**L8 — the breaks.** The frozen break register (§5): every link element whose record status is not
`DERIVED` is named there, with its exact statement, number and provenance.

## §3 The status vocabulary (exactly three words, defined)

- **DERIVED** — the link's central statement is an exact identity or a theorem of the record,
  reproduced by this lane's symbolic check (sympy literal zero) or by a committed Lean theorem at
  standard axioms. A `DERIVED` link may still carry `scope` (a named hypothesis set) and may still
  carry breaks; the breaks are named in L8.
- **POSTULATE** — the link's central *content* is an inserted number or form: it is not deduced from
  the record's objects, it is fitted or assumed, and the record says so.
- **BROKEN** — the record's own object for the link does not exist, fails on the record's own class,
  or two certified objects of the record contradict each other at that link. A `BROKEN` link is a
  result, not a failure of the lane.

A link gets exactly one status. Where a link is `DERIVED` in a stated scope and `BROKEN` outside it,
the status is `DERIVED` with the scope printed and the break registered in §5 (e.g. L1: the C-slot EL
is exact; the Q-slot is not imposed).

## §4 The frozen checks (S1-S15)

Each check has an exact assertion and a pass line frozen here. A check that fails its line is
reported as `FAIL` with both values; no threshold moves after the run.

| id | link | assertion | pass line |
|---|---|---|---|
| S1 | L1 | sympy: `d/dp[−|p| − log(1−|p|)] = p/(1−|p|)` and `d²/dp² = 1/(1−|p|)²`, on **both** branches (p > 0, p < 0) | residual exactly 0, 4/4 |
| S2 | L1 | sympy: the Euler-Lagrange expression of `F[C,Q]` at fixed Q equals `(C_x/(η²x²))_x + W′(p)` and vanishes iff `C_xx − 2C_x/x + η²(Q−C)/(1−|p|) = 0` | residual exactly 0 |
| S3 | L1 | the Q-slot: `∂L/∂Q = +W′(p)`, and `a_c/a0 := W′(p) − (1+Q)/u²` reproduces the record's six-cell table (QW7D_K12_QSLOT §2.2) from its own printed columns | max relative deviation ≤ 1e-4 on 6/6 cells |
| S4 | L2 | sympy: `B = u²p/(1−|p|) ⟹ p = B/(u²+\|B\|)` on both branches; and for arbitrary `C(u)`, `B := −(C_uu − 2C_u/u)/η²`, `p := B/(u²+\|B\|)`, `Q := C + u²p` gives `R4 ≡ 0` | residual exactly 0, both branches |
| S5 | L2 | sympy: the second variation of `F[C,Q]` is `∫[k_u²/(η²u²) + W″k²/u²]du`, and `W″ ≥ 1 > 0` on the record's domain | coefficient identity exact; positivity exact |
| S6 | L2 | U3: `(1/s²)(s²·C_s/(η²s²))_s = C_ss/(η²s²)`; the deficit to (N5) is `−2C_s/(η²s³)`; the exact non-local flux `F_s = −(1/s²)∫₀^s s′²W′ds′` satisfies (N5) identically | residual exactly 0, 3/3 |
| S7 | L3 | the rest-state chain: `u²+nḡu = a0ḡ ⟺ g² = ḡ² + a0ḡ + (2−n)ḡu`; `n=1 ⟺ g² = ḡ(g+a0) ⟺ ḡ = g²/(g+a0)`; `n=2 ⟺ g²−ḡ² = a0ḡ`; the n=2 root does **not** satisfy the n=1 law | residuals exactly 0; n=2-not-canonical nonzero |
| S8 | L3 | PAPER49 anchors: `ν(ḡ = 1e-4 a0) = 100.50125`; tether capacity `Σ_max = a0/(πG)` = 213.8 (n=1) / 106.9 (n=2) at AG4's own a0 register `9.3619e-11` | round to the printed 5 / 3 significant figures |
| S9 | L3 | the record carries **three distinct laws**: Form B `ν_1 = (1+sqrt(1+4/y))/2`, the n=2 line `ν_2 = sqrt(1+1/y)`, the balance `μ_bal(x) = sqrt(1+1/x)`; and the SPARC fit formula `0.5B + sqrt(0.25B² + a0B)` **is** Form B | three values distinct at y = 1; Form-B residual exactly 0 |
| S10 | L4 | the exponent nullspace of `{G, rho, c, a0}` in (m, kg, s) has dimension 1 and generator proportional to `(1/2, 1/2, 1, −1)` | dim = 1; generator match |
| S11 | L4 | `kappa = qZ/2` exact; the five-construction census; count of entries equal to 1/2; closest relative distance; `q` required by 1/2 | count = 0; closest 7.868 %; q_req = 1/Z = 0.172747074736 |
| S12 | L4 | the dS-Unruh balance: `g_eff = sqrt(g²+c²H²) − cH`; deep limit `g²/(2cH)`; `q = 2` exactly; the identity `g_obs² − g_bar² = a0 g_bar` at `(g_obs, g_bar) = (g, g_eff)`; `μ_du = ν_2` | residuals exactly 0; q = 2 |
| S13 | L5 | sympy: `L0 = dlnμ/dlnx = 1/(1+x)` for `μ = x/(1+x)`; the operator `A_ij = μ_e[δ_ij + L0 ĝ_iĝ_j]`; the six tensor numbers; `R_avg`; `γ_v`; band membership | exact identities 0; numbers match to 1e-6; γ_v inside the band both footings |
| S14 | L6 | the empirical map: the SPARC law arm rerun from `real_research/data/sparc_data` (175 galaxies, QX8 convention) reproduces `0.05408747413646312`; the SLACS identity `60.5 % = 1−(1−0.310)/1.75`; the row arithmetic (`G13a` Z, MW `K_z`, the carrier `K_z`) | \|Δ\| ≤ 1e-6 on the rms; identity to 1e-3; arithmetic to 1e-6 |
| S15 | L7 | the certificate's own text: 25 numbered conjuncts in `certified`, 9 premises (3 parameters + 6 binders), and the K12 numbers `k1Rec = 1`, `k2Rec = 1/8`, `Hrec = diag(1,8) ≠ 1` | 25/25 conjuncts; 9/9 premises; 3/3 K12 values |

S3, S8, S13, S14 and S15 are **reproductions** (controls in the sense of the brief): they re-derive a
record number from the record's own committed inputs. S1, S2, S4-S7, S9-S12 are exact symbolic
identities. S14's SPARC rerun is an independent implementation of the record's own convention (the
same convention as `QW7_RAR_EVIDENCE/scripts/rar_qx8_convention.py`, re-implemented in this lane; the
sibling script is read-only and is not run in place).

## §5 The frozen break register (10 candidates; N = confirmed count)

A candidate is **CONFIRMED** when its named object is absent, fails, or contradicts another certified
object *in a committed record file*, with the cited number or theorem; it is then typed `POSTULATE`
(the element is inserted) or `BROKEN` (the object does not exist / fails). A candidate is
**NOT-A-BREAK** when the checks show the record's own object satisfies the requirement, or the
apparent gap is a disclosed reading that changes no number. Candidates are frozen here; no candidate
may be added after the run without a departure.

| id | link | candidate break, as frozen | type if confirmed |
|---|---|---|---|
| K1 | L1/L2 | the Q-slot is one-sided: the record holds Q fixed, `V3 = ∂L/∂Q = W′(p) ≠ 0` on the member (`max\|W′\| = 1.27e-3..1.54e-3`, six orders above the record's `1e-9` gate), and the balance-enforced system has no member of the record's class (the only exact solution is the void `C = Q = −1`, `T = 0`) | BROKEN |
| K2 | L2 | no local 3D carrier equation exists: the volumetric lift differs from (N5) by `2C_s/(η²s³)`, the exact flux is the non-local radial integral, and the off-plane continuation is a choice (G16 OPEN) | BROKEN |
| K3 | L4 | kappa = 1/2 is not derivable: the record's own dS-Unruh balance fixes `q = 2`, i.e. `kappa = Z = 5.788810036`; the five-entry census has zero entries equal to 1/2 (closest 7.868 %); the GF1 bridge `kappa = 1/n` rests on one underived integer (`n = 2`, V4 OPEN) | POSTULATE |
| K4 | L3/L4 | the law-form fork: the certified canonical law is `n = 1` (Form B), the record's stated standing law `g_obs² − g_bar² = a0 g_bar` is `n = 2`, the coefficient mechanism produces `n = 2`, and the a2 positivity criterion excludes `n = 2` (QW8_LAMBDA_A0 B6 INCONSISTENT) | BROKEN |
| K5 | L5 | the wide-binary window is not converged: V4 grid doubling fails at 17.2 % / 16.9 % against a 1 % line, so `R(s)` at `s ≥ 15 kAU` carries an unquantified error and the finite-separation boost is NOT EVALUATED (only the deep asymptote is validated) | BROKEN |
| K6 | L6 | clusters: no in-model cure exists (`Action B` Landau split, STV1, RCM1, the isothermal minority fluid all dead); `G13a` needs `Z = 4.408/4.407` against the 2.0 line (2.2x) and the U-shape needs `alpha = 0.75/0.60 > alpha_hold = 0.15/0.30` | BROKEN |
| K7 | L6 | the MW: `K_z(R0, 1.1) = 86.75/90.18` against `66.4 ± 2.2` on every fluid (9.25/10.81 errors); the carrier that fixes `K_z` (68.68/69.63) breaks `G12` (`V_c(R0) = 196.5/199.1` against 217.6-234.7); and the record's own `F[C,Q]` is INADMISSIBLE on the MW (`\|p\| ≥ 1` inside 2.267 kpc, max 12.7) | BROKEN |
| K8 | L6 | SLACS: the direct map `f_DM(<R_E) = 1.096 %/1.142 %` against the data `60.5 %/31.0 %`; the extended-baryon ceiling is 19.932 %/22.365 % Salpeter and 27.606 %/30.478 % Chabrier; the G10c Salpeter ceiling 30.214/30.559 % sits 0.44-0.79 points below the 31.0 % line | BROKEN |
| K9 | L7 | the certificate is conditional with a dead premise: `hStationary : StationaryMember` has no witness in the record's class (K1), `hC1Slice` is OPEN, and `hSymmetriser` is discharged only at the record's numbers (9 → 8); no conjunct of the 25 is the law, the a0 chain or the EFE tensor | BROKEN |
| K10 | L1 | the printed action's shell bracket is the **energy** integrand, not the Lagrangian (`L = Xdot²/2 + (1+λ)/X` gives the printed inward law and the printed energy; the printed string `Xdot²/2 − (1+λ)/X` gives an outward law); the C-slot EL and every flux number are independent of that sign | NOT-A-BREAK if the checks show the C-slot/flux independence; else BROKEN |

`N` = the number of CONFIRMED candidates. The candidate list is fixed; the count is computed from the
evidence, not asserted.

## §6 The word rule

Printed by `scripts/qw8syn_check.py` from `QW8_SYNTHESIS_results.json`:

1. `INCOMPLETE (missing link: Lk)` if any of L1-L7 lacks a statement, a provenance file with a commit
   pin, or its check failed in a way that leaves the link's object unpinned. L8 has no object of its
   own; it is the register.
2. `SYNTHESIZED (N breaks)` otherwise, with `N` from §5, and the breakdown
   `(POSTULATE: a, BROKEN: b)` printed beside it.
3. A number that does not reproduce is **not** a reason for `INCOMPLETE`; it is a departure, reported
   with both values. A link whose *object* is missing is the only reason for `INCOMPLETE`.

## §7 Twins and controls

Twins (each must fail on content — the assertion must be false in the record, and the twin script must
exit non-zero):

| id | twin asserts | must fail because |
|---|---|---|
| T1 | the canonical Form B law and the n=2 quadratic line are the same law | they are distinct: at `ḡ = a0`, `g/a0 = 1.618034` vs `1.414214`; AG4 T7_n2_not_canonical |
| T2 | the coefficient census contains an entry equal to kappa = 1/2 | 0 of 5 entries equal 1/2 (QW8_LAMBDA_A0 A3) |
| T3 | the dS-Unruh balance gives kappa = 1/2 | it gives `q = 2` and `kappa = Z = 5.788810036` |
| T4 | the carrier equation is local in 3D (the volumetric lift equals (N5)) | the deficit is `−2C_s/(η²s³)`, nonzero for every non-constant carrier |
| T5 | the record's member satisfies `MemberBalance` | the residual is exactly `−1.000000` on the Q-enforced member; the only exact solution is the void |
| T6 | the certificate's `hStationary` has a witness in the record's class | no member of the class satisfies the balance to any tolerance (QW7D_QSLOT) |

Controls (each must pass and reproduce a record number or an exact identity):

| id | control |
|---|---|
| C1 | the six-cell `W′/a_c` table of QW7D_K12_QSLOT §2.2 is reproduced from its own columns (S3) |
| C2 | PAPER49's `ν = 100.50125` and `Σ_max = 214 / 107` are reproduced (S8) |
| C3 | `γ_v = 1.174696 / 1.209105` inside `[1.1614, 1.1814] / [1.1917, 1.2267]` (S13) |
| C4 | `Z = 5.788810036466141` and the canonical `cH_f/Z = 9.362375e-11` (S11) |
| C5 | the certificate's 25 conjuncts and 9 premises parsed from the committed Lean text (S15) |

A twin that passes means the criteria were wrong: it is reported in `DEPARTURES.md` and the word is
not issued until the criteria are corrected by a departure (never by editing this file).

## §8 Failure rules

- **A twin that passes** = the criteria were wrong → `DEPARTURES.md`, and the affected check is not
  used for the word.
- **A cited number that does not reproduce** → departure with both values; nothing is adjusted.
- **A record contradiction found by a check** → reported as a break candidate's evidence, or as a new
  departure if it is not one of K1-K10; it is never silently resolved.
- **No new physics.** No new term, field, parameter or fit enters. If a link cannot be assembled from
  the record's own objects, the word is `INCOMPLETE` and the missing link is named — that is the
  deliverable.
- **No number without a script.** Every number in `SYNTHESIS.md` and `REPORT.md` carries its source
  (this lane's script + check id, or a committed record file + commit).
- **Never delete a file; never edit a sibling lane, a record file or a lakefile.** Pathspec commits
  only; private `GIT_INDEX_FILE` seeded from `HEAD`; never delete `index.lock`.

## §9 What this lane does not claim

- It does not claim that the chain is a single formal implication: the certificate (L7) is a
  conditional whose premises are printed, and no conjunct of it is L3's law or L4's coefficient.
- It does not re-derive the EFE tensor's `sqrt(1+L0)` symbolically; that entry is the record's own
  analytic eigenvalue, validated by V3 against the full nonlinear PDE at 0.46-0.80 %. The check
  establishes the exact linearized operator and the numbers; the scope is printed in L5.
- It does not re-run a single record lane. It reads their committed files and reproduces their
  numbers from the record's own inputs where a script exists (S3, S8, S11-S15).
- No gate word is moved, nothing is adopted, no footing is pooled.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
