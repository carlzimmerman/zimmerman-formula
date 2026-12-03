# AZT1 FROZEN CRITERIA: does form B's a0 follow the dark energy, and who said it does?

Committed alone, before any script, search output or number of this lane.

The request came from the coordinating session on 2026-12-03, after KAV1's side note. KAV1 (origin 8bb0e12d49) noted:
"a0 is a constant of the action, so the action cannot make a0 follow an evolving rho_DE(z) under any reading."

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED, and nothing else is adopted.
Extensions named here are candidates. No dark-matter particle. Adopts nothing.

**Not blind.** Before freezing I had already read:
- KAV1;
- L189Z1's RESULT, which says "With DESI DR2's evolving dark energy, a0(z) = kappa c sqrt(G rho_DE(z)) falls, so form B's
  zero point moves down". It is deposited at DOI 10.5281/zenodo.24766965.
- DOORS.md's row for the earlier lane A0Z1 (`fable52_push/A0Z1_chi_sector_grade/`), whose label is
  "EOM CERTIFIED; a0(chi) FAILS / a0(chi) FAILS". It concerns a0 = kappa sqrt(G V(chi)) in DT1's action.

## 1. The inventory (question 1)

**Scope.** Tracked text files only (`git grep`; md, tex, txt, tsx, py docstrings), excluding project_apeiron, the
quarantined LCDM_FRIED_CHICKEN and REDTEAM_LCDM_PRIEST folders, and binaries. The search patterns, fixed now:
- `a0(z)`, `a₀(z)`, `a0 tracks`, `tracks evolving dark energy`, `tracks the dark energy`;
- `rho_DE(z)`, `ρ_DE(z)`, `sqrt X(z)`, `√X(z)`, `a0(z)/a0(0)`;
- `DESI` within three lines of `a0` or `a₀`;
- `evolving dark energy` within three lines of `a0` or `a₀`.

The search covers the deposited items' sources: deposit kits (`*.zenodo.json`, `deposit/` folders), the papers in the
published-papers list, the README, STANDING.md, the scorecards, closure notes and the website source.

**Classification of each hit** (one class each, with a verbatim excerpt of at most 20 words):
- **LAW:** stated as a prediction of the law a0 = kappa c sqrt(G rho_DE) alone, or with "the law predicts".
- **FORM B:** presented as a consequence of form B, its action or "the theory". Examples: "form B's zero point",
  "the action predicts", "the theory predicts".
- **AMBIGUOUS:** "the framework", "we predict" or similar, with no subject that settles it.
- **NOT A CLAIM:** a measurement, a test design, or a quotation of someone else.
- **DEPOSITED:** marked yes when the text is inside a deposited item, with its DOI.

Done by one subagent (Opus, medium) with the patterns above. I spot-check 10 hits, chosen by a fixed rule: every 10th
hit in path order, from the first. Any spot-check disagreement is reported, and the class is decided by me with the
reason stated.

## 2. Is a0 constant in form B at P9 for every dark-energy history? (question 2)

The action is QX17 eq. (A), with the Pi^6 blend b = rho_DE, mu_K = 1e9 per Mpc and rule 6.

**Claims to be checked:**
- **(P1)** a0, Lambda, b, mu_K, gamma_L and L* are constant coefficients of the Lagrangian density. None is a field, so
  the Euler-Lagrange set has no equation for any of them. Shown with sympy by varying a toy reduction of (A) with
  each coefficient promoted to a function: the field equations then acquire terms proportional to its gradient, which
  vanish identically for the action as written.
- **(P2)** The dark energy of form B is the Lambda term: T = -rho_Lambda g. Covariant conservation, which is the
  Bianchi identity of the metric equation with every other sector conserved on its own, holds iff the gradient of
  rho_Lambda vanishes. On FRW this is d rho_Lambda / dt + 3H(rho + p) = 0 with p = -rho, which gives d rho / dt = 0.
  Shown with sympy.
- **(P3)** On FRW the clock sector carries no other dark-energy-like part: W(0) = F(0) = 0, and the dust's quadratic
  term is w = +1 (KAV1 R0, reused, not recomputed).

**Words:**
- **PROVED:** P1-P3 hold. Then form B admits no evolving dark energy, and a0 is the same at every z for every solution.
- **REFUTED:** any of P1-P3 fails.
- If PROVED, form B's high-z prediction is the Lambda case: L189Z1's own Lambda rows, Delta = 0.00 dex. The DESI-envelope
  rows are then the LAW's rows with an evolving rho_DE(z) put in by hand. They are not form B's.

## 3. The minimal extension in which a0 follows rho_DE (question 3)

**Definition of minimal:** one added scalar phi, canonical (X = -(1/2)(d phi)^2), with potential V(phi), as the dark
energy. a0 is promoted to a function of phi's own energy density, and nothing else is added. Two members:

- **E1:** a0^2 = kappa^2 c^2 G V(phi), potential tracking. This is the record's A0Z1 / DT1 form, carried as graded
  there; it is not regraded here.
- **E2:** a0^2 = kappa^2 c^2 G (X + V), total-density tracking.
  - It reproduces a0(z) = kappa c sqrt(G rho_DE(z)) exactly on FRW.
  - The khronon term J(|A|; a0) vanishes at A = 0, so the background is pure quintessence.

**Computed for E2 with sympy, all symbolic:**
- **(i)** phi's kinetic coefficient P_X = 1 + (dJ/da0)(da0/dX), and its sign for every u >= 0.
- **(ii)** the force bracket on V'.
- **(iii)** the background: J = 0 and dJ/da0 = 0 at u = 0.
- **(iv)** the sign of S(u) = 2(u - ln(1+u)) - u^2/(1+u) for u >= 0.

The gates E2 would have to be regraded on are listed by name, with the reason each is touched: G1, G3, G4, G8 and G9 at
least, plus the forest row (FRZ2's frozen gate), G14 and the DESI background rows. They are not graded here.

**Words:**
- **CANDIDATE EXISTS (NOT GRADED):** E2 has P_X > 0 everywhere and a pure-quintessence background.
- **NO HEALTHY EXTENSION IN THE SEARCHED FAMILIES:** P_X <= 0 somewhere, or the background fails.

Each word is said with the record's earlier families listed (A0Z1, AZC1's cuscuton, and any the inventory finds).

## 4. One page for the owner (question 4)

`OWNER_PAGE.md` covers three things:
- which statements stand as they are;
- which need "the law predicts" in place of "form B / the theory predicts";
- which deposited items might need an erratum.

The page proposes and does not decide. Wording changes and errata are the owner's call, each by a dated decision.

## 5. Checks and conduct

- **Independent second path:** a subagent (Opus, medium) re-derives P2 and E2 (i)-(iv) without seeing my outputs.
  It must agree, or the disagreement is reported and the word waits.
- **Mutation:** E2 with J -> -J turns P_X into 1 - kappa^2 S/(8 pi), which must go negative for large u. The mutation
  must bite.
- **Footings:** both are reported where a number depends on them (P_X's sign does not).
- **Commits:** explicit paths. No frozen file of another lane is edited. Pushed by replay.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
