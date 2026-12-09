# Wave 7 addendum (2026-12-09): the no-free-parameters bar, and the three-way comparison

Direction received: the wide-binary/dwarf question has three possible answers — (1) external-field
screening, (2) environmental/structural screening (potential depth, tidal curvature, density), (3)
no physical screening (the systems are not equivalent dynamical laboratories, or an inference is
wrong). A screening function that fits two observations is easy; a consistent action that derives
it without ghosts, conservation violations or Solar System contradictions is the hard part. The
bar is a **no-free-parameters comparison** before any new field or coupling.

## What this changes in the running lanes

1. **The band-pass edges are not free constants.** `q1`, `q2`, `n` must be derived from the
   modulus mass, the 5.41 share and the action's own scales — or the lane must label the band-pass
   a **phenomenological diagnostic**, not a theory. A three-parameter fit to four words is not a
   resolution. PUZZLE must state which it is.
2. **G2's target is not a single 14 %.** DR4's velocity excess is 14-16 % with ~5 pp uncertainty;
   the companion correction takes it to 8-10 % before propagating that correction's own error. The
   lane must use the **0.08-0.16** range and report both ends. The theory's current Newtonian limit
   (gamma-1 ~ 8e-6) is *too* Newtonian; the question is whether the field equations can produce
   8-16 % without the template.
3. **The sharp question must be answered explicitly:** does the Zimmerman law's Newtonian
   wide-binary limit follow from the **field equations**, or is it **imposed** through the
   interpolation/screen? In form B the screen S(T) and the law's high-field limit are imposed by
   construction; the action's EFE has not been shown to produce the limit. If the action does not
   produce it, the Newtonian limit is compatibility, not an independent prediction.
4. **`q` must be defined covariantly.** The absolute Newtonian potential is not a local invariant.
   Define `q` from local, covariant quantities — e.g. the ratio of the internal to the external
   tidal/curvature tensor (Weyl or Ricci) at the measurement radius, or the ratio of the internal to
   external `grad Phi` — with stated boundary conditions. A ratio of local fields is acceptable; an
   absolute potential is not.
5. **The decisive comparison is three-way and matched in internal acceleration:** isolated dwarfs
   (the 105 field galaxies), satellite dwarfs (MW/Andromeda satellites on record), and wide binaries
   (DR4). Explicit predictions:
   - anomaly tracks `g_ext` -> external-field screening;
   - anomaly tracks potential depth / structural scale after controlling for `g_ext` -> structural
     screen;
   - tracks neither -> a screening explanation is hard to defend (observational/systematic).
   No new fit; the lane computes the matched residuals and the partial correlations.

## New lane — EFE_MATCH

Write in `deepseek_push/AGENTS_2026_12_09_WAVE7/EFE_MATCH/`. Read the addendum, `WAVE7_BRIEF.md`,
`G10C_KEY/keydata.py`, `G10C_BIAS`, the SPARC chain and the MW-satellite rows on record. Classify
each system's environment (isolated field / satellite / host) from committed data; at matched
`g_bar`, compute `Delta = log10(g_obs) - log10(g_bar nu(g_bar/a0))` for the three classes; report the
class medians, the partial correlation of `Delta` with `g_ext` at fixed `g_bar`, the partial
correlation with the potential depth at fixed `g_ext`, and the matched-bin table. The first kill:
if no class separation survives the matched bins, the screening explanation dies; if the separation
tracks `g_ext`, the EFE is supported; if it tracks depth, the structural screen is supported. Scripts
and numbers; no network; no gate word; footings never pooled.
