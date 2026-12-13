# QW9_G16P_SHAPE · DEPARTURES (D1..D12; append-only, recorded as found)

Every departure below is a reading or a frozen-criteria defect disclosed with its number. None changes a gate
word; none is repaired silently.

**D1 — F4 (the law form) is counted as the fourth free structure.** QW7D_G16_SHAPE's REPORT §1 names three free
functions (Q, the 3D extension, the direction); this lane counts the law-form fork (`LC` vs `LQ`) as F4 because a
shape cannot be called unique while the form that produces it is undecided. The four are sourced from QW7D FROZEN
§2a (both forms graded separately, never mixed) and `QW8_SYNTHESIS/SYNTHESIS.md` K4. No number is affected: F1-F3
are exactly QW7D's, and F4 is the fork QW7D's own tables grade.

**D2 — R2/R3 are READINGS, not equations of the record.** The round conditions use the law's algebraic enclosed
excess `M_c(s) = (nu - 1) M_b(s)` (QW7D's S3-SPH construction) and therefore bypass the record's fixed-Q carrier EL.
The collapse table labels every slot READING; no sentence of this lane calls R1/R2/R3 an equation of the record.

**D3 — K4 as frozen is unsatisfiable.** The control asked S1 to lie within 2 % of both the record's printed CFG514
`K_z = 90.0 / 94.8` and QW6's recomputation `92.39 / 96.98`. Those targets differ by **2.66 % / 2.30 %**, more than
the 2 % line, so no value can satisfy K4 as written. The lane reads it in the coherent split form: **K4a** reproduce
the instrument in use (QW6's exact field) — **PASS at +0.005 % / -0.003 %**; **K4b** the CFG514 print — **MISS at
+2.66 % / +2.30 %**, which is exactly the record's own documented instrument gap (QW7D REPORT §4: "QW6's own
recomputation is 2.6 % / 2.3 % above CFG514's print"). The control tally is 7/8 as frozen; the word is a negative
(G16-OPEN) and no claimed pass rests on any control.

**D4 — q_rho is the frozen grid-sampled proxy, and it is grid-sensitive.** The grid ladder (f = 1.5 vs 2.0) moves
R1's q_rho by 0.772 % / 0.782 % (K_z and V_c by <= 0.15 %); the round shapes' analytic q_rho = 1 is printed beside
their grid-sampled 0.99688 / 0.99668 / 0.99839 / 0.99819. The proxy's own sample cells are the source (QW6 D15 /
QW7D D4); no word rests on a q_rho PASS.

**D5 — the source quadrupole differs from QW6's printed base M1 value.** This lane's phantom source quadrupole at
R_sun is **0.85841 / 0.86194**; QW6's T1 control prints a base M1 quadrupole of **0.9238**; QW7D's T3 prints
**0.85832**, which matches this lane. The difference is QW6's quad definition/pipeline, not this lane's: the T3
content line (base >= 0.50, twin <= 0.10) is met by either value and the twin is 0.00000. No number in the grade
depends on it.

**D6 — T1's twin is the carrier length removed, not a literal mass-term drop.** The `mu -> 0` limit of
`mu^2 (-lap + mu^2)^{-1}` is **zero**, not the phantom (the k = 0 gain vanishes with the Dirichlet data), so a
literal `mu -> 0` twin would be the void. The honest degeneration is `mu -> 100x` (lambda = 50 pc), which sends the
response to the phantom; the frozen content check (`q_rho > 0.30`) is unchanged and catches it (0.100348 /
0.097702 vs the base 0.668248 / 0.664038).

**D7 — each row uses one field instrument, and they are never mixed.** R1's total field = baryon Newton field +
Newton field of `rho_c` via PSR1's `solve` (total-mass monopole boundary condition) — QW6's M1 construction. R2/R3
= baryon Newton field + the spherical enclosed-mass force `G M_c(s)/s^2` — QW7D's S3 construction. S1 = PSR1's
AQUAL solve directly. No row mixes two instruments.

**D8 — S1 is a comparator, not a registered condition.** Its q_rho uses the phantom density (the density whose
Newton field closes the exact field), the same construction as QW6 C1 / QW7D S1: q_rho **0.076188 / 0.074147**,
matching QW6's **0.0762 / 0.0741**.

**D9 — K1's law-off uses `a0 x 1e-8`, not exactly 0.** PSR1's `mu_law` divides by `a0`; exactly 0 is not a legal
call. The phantom is linear in `a0` at small `a0`, and the measured 1.07e-8 / 1.08e-8 (phantom) and 1.49e-8 /
1.56e-8 (response) are the expected size against the 1e-6 line.

**D10 — `A*` is the one-amplitude fit of `R V_c^2/G` to the 13 DESI DR2 III points** (QW6's / QW7D's G3c), not
DW1's own `A*(profile)` quantity. Every A\\* number here is that fit; the anchors are DW1's `1.325 +- 0.035` /
`1.145 +- 0.033`.

**D11 — QW7D's printed AQUAL-vs-LQ residual is verified, not an erratum.** `(g^2 - g_N^2 - a0 g_N)/a0^2 =
x^3/(1+x)^2` with `x = g/a0` is reproduced exactly (sympy residual 0). Under the other convention `y = g_N/a0` the
same statement reads differently, as it must. No correction is offered.

**D12 — QW7D's S3-SPH numbers are a control target, not an independent derivation.** R2/R3 reproduce them to
<= 0.022 % (K_z, V_c, A\\*), i.e. this lane implements the same round instrument. That is what K8 is for; it is not
a second derivation of the round shape.

**D13 — shared-index display artifact for this lane's folder after the result commit.** After `b62b0efe21`,
`git status --short` on the folder lists the 17 committed files as staged deletions (`D `) plus the directory as
untracked, while `HEAD` contains every deliverable and each blob is **byte-identical** to the worktree file (sha256
check: 17/17 equal). This is the shared index being rewritten by a concurrent sibling's pathspec commit — the same
artifact QW8_BAND_TOP recorded in its D2 — not a content change. Display/index artifact only; no number, word or
gate changed. The deliverables are in `HEAD`: criteria `5498a0cd31`, result `b62b0efe21` (+ this note).

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
