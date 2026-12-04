# GTL2 RESULT: G5 CERTIFIED (record's scope), G9 alpha1 CERTIFIED, G14 PARTLY CERTIFIED, G7 NOT A MATHEMATICAL ROW; 7 of form B's 9 PASSES gates now carry a certificate with a biting twin

> kappa = 1/2 and the share 5.41 are FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a
> gravitating field component, never a particle. This lane computes no new physics, relabels nothing and adopts
> nothing. The gate table still reads 9 PASSES / 6 FAILS / 1 NOT DECIDED.

**Record.** Criteria `FROZEN_CRITERIA.md` committed alone first (34034edda0). Sources read at origin 38e43279fa with
sha256 (`gtl2_facts.json`, 63 facts, 17 files). Departure D1 (`DEPARTURES.md`): a claim tag for the counted number.
No web look-up was made: the record quotes a sourced alpha1 bound, so the look-up condition never arose.

## Per item

| item | lane word | what is certified (under the stated hypotheses) | what is not, and what is missing |
|---|---|---|---|
| G5 | **CERTIFIED** (record's scope: static, spherical, O(GM), vacuum, Lambda = 0) | Psi'-, Phi'-, P- and P'-variations of the quadratic Lagrangian L2; zero slip Phi1 - Psi1 = 0 for all r > 0; the no-source hypothesis is needed (D = 1/r); the record's hedgehog solves the three linearised equations; QX19's blend slip 3.65e-15 (canonical) / 5.87e-15 (alt) < its frozen line 1e-6 | The mass ratio 1 to 6.5e-5 has no frozen line (V3W's criteria: "the predicted ratio is 1 up to that bound"), so it is reported, not certified. 3D, beyond O(GM) and the Galactic-background cross terms rest on the record's sympy and analytic bounds, not on Lean |
| G9 alpha1 | **CERTIFIED** (alpha1 clause) | alpha1 = 0 widened by the quoted residual 3.6e-10 lies strictly inside (-3.5e-5, 3.3e-5) and inside the LLR one-sigma interval [-2.5e-4, 1.1e-4], on both footings (one source value) | Hypotheses, stated: the derived value as the record gives it (TABLE.md:51 notes the beta = 0 value rests on A22 and C8); the bound is on the strong-field alpha-hat1, so alpha-hat1 = alpha1 for form B is a hypothesis; provenance flag below |
| G14 | **PARTLY CERTIFIED**; the row stays PASSES BY CONSTRUCTION | CSA1's frozen rules on its quoted numbers: H0-free fits SHARED (6 = 6 free numbers, Delta chi2 0.0008 <= 0.5); footing-tied fits Delta AIC 5.4021 (canonical) / 5.4671 (alt) > 4, CSA1's word LCDM STRONGER (without the post hoc tau prior); omega_c = X omega_b to rounding in all three fits; 5.41 is the tied fit's 5.4096 to two decimals and not the H0-free 5.2137 | The record froze no PASSES line for G14 (ARA3's line: "the record's CMB rows for the family's content", no number). CSA1's words are SHARED / STRONGER, not PASSES |
| G7 | **NOT A MATHEMATICAL ROW** | nothing in Lean (none forced) | The record writes the matter action as `S_m` without listing its content. A certificate would be a reading of a frozen field list, not a theorem |

## G5 in detail

- **H1, the linearised equations (sympy, `gtl2_sympy_h1.out`).** The script executes the record's own expression lines
  of `rebuild_2026_10_22/V3W_v3s_weak_spots/w1_ppn.py` (lines 27-50 at the pin) and expands (Phi, Psi, P) to second
  order in epsilon.
  - The epsilon^0 and epsilon^1 parts vanish.
  - The epsilon^2 part equals the lane's L2 exactly (difference 0), with no undifferentiated Psi in it. This holds for
    the raw stiffness and for any F with F(0) = F'(0) = 0. The adopted Pi^6 blend is in that class (QX19 C5: "f(0) =
    f'(0) = 0 exactly").
  - The record's Euler-Lagrange operator on it gives the Psi equation -(r^2 (psi' - phi'))'/K = 0, residual 0.
  - The mu_K term is Psi-free at second order. The Lambda term is a background Psi source at first order; the record
    sets Lambda = 0 in this expansion and bounds it separately (2.4e-28).
  - Twin: a planted r^2 P Psi' coupling gives difference P psid r^2, and the comparison fails.
- **Lean.** L2 = r^2 (Psi'^2 - 2 Phi' Psi')/2K + r^2 (P Phi' - K P^2/2) - s r^2 (P' + 2P/r)^2 / 2, written from the
  same string the sympy check uses (the audit checks equality).
  - `G5_psi_momentum`: the Psi'-momentum is r^2 (Psi' - Phi')/K, for every s.
  - `G5_slip_zero`. It assumes (r^2 D')' = 0 on r > 0, H2 and H3:
    - H2, no point source: the flux r^2 D' -> 0 as r -> 0+ (V3W README:32 "with no source"; w1_ppn.py:116);
    - H3, normalisation: D -> 0 at large r.
    - Then D = Phi1 - Psi1 = 0 for every r > 0.
  - `G5_source_needed`: without H2, D = 1/r satisfies the equation and vanishes at infinity.
  - `G5_hedgehog`: Phi1 = Psi1 = -m/r + p0 r, K P = p0 = m/L*^2, s = K L*^2/2 give zero residual in all three
    equations. Twin: p0 = m/2L*^2.
  - The zero-slip theorem holds for any s, so for the blend too. The hedgehog's amplitude uses the raw s = gamma_L, as
    the record's derivation does.
- **What is hypothesis, what is certified.**
  - Hypotheses: H1 (sympy against the record's lines; the Taylor truncation of exp and log is not done in Lean); H2;
    H3; static spherical symmetry; the vacuum region; Lambda = 0.
  - Certified from them: zero slip at O(GM).
  - Numbers: the slip is certified against QX19's frozen "< 1e-6" for the blend's change, per footing. The mass ratio
    is not certified: no line was frozen for it.

## G9 alpha1 in detail

- **The derived value.** "α1 = α2 = 0 at β = 0" (AX1 v3s README:12). The residual is "≤ 3.6e-10"
  (V3S_FINAL_VERDICT:60).
- **The bound in the record.** `campaign_fresh_gravity/CFG291_khronon_binary_pulsar/FROZEN_CRITERIA.md:153`:
  "-3.5e-5 < alpha-hat1 < 3.3e-5 (Shao & Wex 2012)". Line 154: "alpha1 = (-0.7 +/- 1.8)e-4 (LLR, secondary)".
- **Provenance flag.** These numbers come from the record's DOOR11 table. DOOR11:22 says the data chat was to verify
  them against their sources before scoring, and no file found here records that verification.
  `citations/works/shao-2012-...md` verifies the reference itself (Crossref, 2026-09-28), not the number.
- **What would remove the flag.** A sourced check of the Shao & Wex interval: a committed read of the paper, or an owner
  go for the brief's web look-up, which this lane's rules did not allow because the record quotes a bound.
- **Margin.** The interval's nearer edge (3.3e-5) is about 9e4 times the residual.

## G14 in detail

- **The PASSES reading.** TABLE.md:68 reads PASSES "by construction: the share 5.41 is fitted to the CMB".
- **CSA1's frozen rules** (`closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/FROZEN_CRITERIA.md:87-88`) are rules
  for comparing the two accounts, not a pass line. On them:
  - With H0 free, form B and LCDM read SHARED. B6P 3732.7558 vs L6P 3732.7550 (the TABLE's pair, BCS1:123).
  - With h tied to a0 by kappa = 1/2 (B5c / B5a), CSA1's rule reads LCDM STRONGER on both footings: Delta AIC 5.40 /
    5.47 against the line 4.
  - With the post hoc tau prior (CSA1 A5) the tied rows read NOT SEPARATED (Delta AIC 1.40). That is not certified
    here: it is post hoc.
- **NOTE.** CSA1 RESULT:21 quotes Delta +0.0007 (unrounded values). The four-decimal table gives 0.0008. Both are under
  0.5.
- **What a certificate of the pass would need, from the owner.** A frozen G14 line that names:
  - which fit is form B's G14 row: H0-free, footing-tied, or both per footing;
  - which word on which likelihood counts as PASSES.
- Until then the row stays PASSES BY CONSTRUCTION. No line is invented here.

## G7 in detail

- **The fields of form B's action as written.**
  - The metric, with R, Lambda and the clock's K(Q) term.
  - The khronon / clock field tau.
  - The spatial covector P, with W and the stiffness. The stiffness is the Pi^6 blend
    (`OWNER_DECISION_2026-11-07_ADOPT_PI6_BLEND.md:11`).
  - `S_m`.
  - Sources: V3W FROZEN_CRITERIA:16-19.
- **The cold component.** CSA1 describes it as "the falling-clock state of form B's field" (RESULT:3-4). It is a state of
  the clock field, not an added species.
- **Why it is not a mathematical row.** "No particle species" then says that `S_m` holds only ordinary matter. The record
  never writes `S_m`'s content.
- **What the owner would have to supply.** A frozen field list for form B's action, including `S_m`'s content. Checking
  it is a reading, not a Lean theorem.

## Count (per footing; canonical and alt identical, never pooled)

| | canonical | alt |
|---|---|---|
| PASSES gates (TABLE.md:149) | 9 | 9 |
| with a certificate and a biting twin, after GTL1 + GTL2 | 7: G1, G3, G4, G5, G6, G9 (both clauses), G12 | 7, same |
| without | G7 (content; needs a frozen field list incl. `S_m`), G14 (needs a frozen G14 PASSES line) | same |

`count_certified_canonical` / `_alt` check this list (twins claiming 8 fail).

## Lean, sympy and audit

- `GTL2.lean`: 19 theorems:
  - 8 for G5;
  - 2 for G9 alpha1;
  - 7 for G14;
  - 2 counts.
- Compiles with exit 0. Every theorem uses only standard axioms, and none uses sorryAx.
- `GTL2_MUTATE.lean`: 19 twins, each its own declaration. **19 of 19 fail**, each error inside its own twin, no stray
  error (`gtl2_twins.out`).
- Sympy H1 holds, and its planted twin bites.
- Run log: `lean_run.txt` (commands, sha256, full output).
- `gtl2_audit.out`: AUDIT PASSES.
  - 127 tagged literals checked, and every fact holds at its pinned line.
  - The Lean L2 equals the sympy string.
  - Untagged numerals are structural only.
- `gtl2_audit_MUTATE.out`: a wrong literal and a wrong source line are both caught.

## Limits

- A theorem here is certified under its stated hypotheses. It does not certify the record's inputs, data or code, or
  that form B describes nature.
- G5's certificate is the record's own scope. The step from the exact action to L2 is sympy, not Lean.
- G9's bound carries the provenance flag above.

## Files

`FROZEN_CRITERIA.md`, `DEPARTURES.md`, `gtl2_sources.py` -> `gtl2_facts.json`, `gtl2_sympy_h1.py` -> `gtl2_sympy_h1{,_MUTATE}.{out,json}`,
`gtl2_build_lean.py` -> `GTL2.lean` / `GTL2_MUTATE.lean` / `gtl2_theorems.json`, `gtl2_lean_run.py` -> `lean_run.txt` /
`gtl2_twins.{out,json}`, `gtl2_audit.py` -> `gtl2_audit.out` / `gtl2_audit_MUTATE.out`, `RESULT.md`.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
