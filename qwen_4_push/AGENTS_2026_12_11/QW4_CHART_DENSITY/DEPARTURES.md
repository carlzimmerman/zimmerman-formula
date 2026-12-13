# QW4_CHART_DENSITY — DEPARTURES

Lane QW4_CHART_DENSITY, qwen_4_push wave 2026-12-11. Carl's decision (2026-12-11). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Every deviation from the frozen criteria, and every place where the delivered form is narrower or wider than
the frozen text. Nothing here weakens a claim silently; the words in REPORT.md are attached to the scope
actually established.

- **D1. `ident3` carries nonzero hypotheses.** The frozen text said "for all real slots, no hypotheses". Lean's
  division is total, and the uncleared identity is false at n = 0 (at n = 0 the left side is 0 by Lean's
  x/0 = 0 while the right side keeps the term `R^2 n2 / a`). The delivered statement adds `hn : n ≠ 0`,
  `ha : a ≠ 0`, `hr : rr ≠ 0`; the mathematical content is unchanged. This is the only statement whose
  hypotheses differ from the frozen text.

- **D2. C9 and C14 are SLP1's theorems reused, not re-proved.** `a_slot3` is `SLP1.dbulk_dA` and `E1_weak` is
  `SLP1.weak_first_order`, applied to this lane's definition `Db3`, which is *by definition* `SLP1.Dbulk`. The
  lane's contribution is the chart derivation that makes `Db3` the chart density; duplicating SLP1's calculus
  proof would not add content. The statements are identical to the frozen ones.

- **D3. Two table entries in sin/cos form.** The sympy emitter writes `Gamma^theta_phi_phi = -sin(2 theta)/2`
  and `Gamma^phi_theta_phi = 1/tan theta`; the Lean tables write `-(sin theta * cos theta)` and
  `cos theta / sin theta` (equal by the double-angle identity). The equality to the record's object is what is
  proved, so nothing is weakened. Likewise the derivative tables use `2 sin theta cos theta` in place of
  `sin (2 theta)`.

- **D4. The layer stress is formalized as a smooth stratified density, not as a shell.** A layer localized at
  one radius is distributional (a delta in the density and its derivative); it is outside the smooth class this
  lane's calculus lives in. The delivered statements use (i) a conserved radial compression
  `m_r = M/(A R^2)`, (ii) a tangential-only compression `m_t = M_t/R^2`, and (iii) the A-slot split between
  them. A distributional shell layer is named OPEN.

- **D5. The gamma first-order statement is at O(gam).** `E1src`'s gamma coefficient uses `F'(0)` and the
  unperturbed Legendre point `p*`: the P-elimination with `gam != 0` shifts `p*` by O(gam), and the induced
  change of the density is O(gam^2) by the envelope theorem. The coupled re-elimination is not carried out;
  it is named OPEN. The exact A-slot identity (`gamma_src`) carries no such approximation.

- **D6. C10 is delivered as two theorems.** (a) `elA_chart`: the A-slot derivative of the whole chart density
  equals `N Erad - fluxDa`; (b) `fluxDa_total`: `fluxDa` is exactly `d/dr[-(R^2 N1 + 2 N R R1)/A^2]`, so the
  divergence's A-slot contribution is a total r-derivative. The step from "a total derivative" to "drops from
  the equation" needs an admissible radial variation (compactly supported in r, or a boundary argument); that is
  SLP1's named open step 1 and is NOT claimed here. The two theorems are what SLP1's open step 2 asked for.

- **D7. Twin T1's control is an inequality, not a positive restatement.** The frozen text asked for "the twin
  with its mutation undone"; for T1 the mutation (the general `RsU` equals the gauge-fixed `RsIso` off the
  slice) has no true positive form off the slice, so the control states the honest facts: the two values differ
  at the G1 jet (`-2894/39375` against `20276/30625`) and they agree on the slice (`Rs_iso_link`, `rfl`).

- **D8. The run of record is the second invocation into the same empty folder.** Invocation 1 of
  `build_chart_density.py` started from an empty folder outside the repository and compiled the 69 record
  modules from source, all exit 0, total wall 703 s; its log is kept verbatim as
  `qw4cd_build_invocation1.out`. It then failed on the lane's `QW4CD_Defs` (a `theta`/`θ` binder mismatch in
  the emitted tables) while the lane files were still being written. Invocation 2 — the run of record,
  `qw4cd_build.out` — reuses the 69 record objects compiled from source by invocation 1 (their sources are
  byte-identical, as the anchors show) and compiles and audits everything of the lane freshly. No record object
  comes from the record's own lake build folder, which stays off `LEAN_PATH`.

- **D9. `Picf`, `PiAcf`, `fluxDa` are sympy-emitted closed forms** (`cd_sympy_check.py` K6/K9) and are proved
  equal to the corresponding slot expressions only where used: `Picf`/`PiAcf` via the derivative theorems
  `gamma_src` (`hP`), `gamma_Aprime`, and the planted values. `Picf` itself is a *definition* of the record's
  Pi in slots; that its slot form equals the record's `BHS1.A6.Jet.Pi` on the static configuration is checked by
  computer algebra (K6) and not proved in Lean — this is the residual "P domain" part of SLP1's open step 2,
  named OPEN in REPORT.md.

- **D10. The contradiction between the second-order `RsU` table and `RicG` off the diagonal is not proved
  zero-by-definition.** `cd_RsG` contracts only the diagonal entries: `scf3` is diagonal, so the off-diagonal
  `RicG b c` (b != c) never enters `RsG`. No statement is made about the off-diagonal Ricci entries.

- **D11. Three theorem names differ from the frozen ids.** The frozen table called C2 `low3`, C3 `Gam3`, C4
  `Ric3`; the delivered names are `cd_low`, `cd_Gam`, `cd_Ric` (the `cd_` prefix of the lane's other lemmas).
  The statements are those of the criteria, word for word, with `low3`'s "all 16 entries" delivered as the
  pointwise equality `cd_low` for every `a b : Fin 4`. Everything else keeps its frozen name (`sq3`, `ident3`,
  `leh3`, `chart_is_bulk`, `a_slot3`, `elA_chart`, `planted_*`, `E1_weak`, `baryon_src`, `layer_*`,
  `gamma_src`, `gamma_Aprime`, `E1src_*`).

- **D12. The result commit swept in a sibling lane's staged files.** The shared index carried 22 staged files of
  `QW4_ELV1_CENTER` when the result commit was made, and `git commit` took the whole index: 189b35c0c3 contains
  44 added files, 22 of this lane and 22 of `QW4_ELV1_CENTER` (14 + 4 + 4). None of their file contents was
  modified by this lane, and that lane had no commit of its own at the time, so its work is not lost — it is
  committed, under this lane's message. This lane's own accounting is the 22 files listed in `REPORT.md` §5 and
  in `QW4_CHART_DENSITY_results.json`. Subsequent commits of this lane are made with an explicit pathspec
  (`git commit -- <path>`) so the index cannot be swept again. Reported here so the parent can re-attribute the
  22 foreign files if it wants to.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
