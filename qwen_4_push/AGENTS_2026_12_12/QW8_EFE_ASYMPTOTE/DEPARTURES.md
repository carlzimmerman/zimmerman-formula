# QW8_EFE_ASYMPTOTE — DEPARTURES (D1..D9)

Every departure is stated with its number. None of them is folded into a result; none changes the
word rule frozen in `FROZEN_CRITERIA.md`.

## D1 — Not blind: exploratory arithmetic preceded the freeze

Disclosed rather than claimed away. The record's own `prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py`
already prints an orientation-average line (A4) and the Amendment-10 band, and **exploratory
arithmetic was done in a scratch directory outside this lane** (`~/.hermes/cache/scratch/probe1.py`,
`probe2.py`) before `FROZEN_CRITERIA.md` was written. No claim of blindness is made. What the freeze
fixes is the *decision rule*: which readings count (W1 primary; W2/W3 companions; rejected readings
printed and never used), which kernel carries the word (K-AQUAL), and the band test (inside on both
footings). Those were fixed before the lane's script existed.

## D2 — The kernel fork: the band belongs to a kernel the word does not use

The band (`[1.1614, 1.1814]` / `[1.1917, 1.2267]`, Amendment 10) was computed in the DR4 pipeline's
in-force kernel **K-ROUTEA** `nu = 1/(1-e^-sqrt(y))` (`wide_binary_pipeline.py`; `aqual_efe_full_solve_2026.py`
PART B-E). The entries this lane was sent to use are the ones **K-AQUAL** `mu = x/(1+x)` produces and
`QW7D_EFE_BINARY` V3 validates. The same formula and the same derived weight give

| | K-AQUAL (word) | K-ROUTEA (band's kernel) | difference |
|---|---|---|---|
| canonical | 1.177377 | 1.153674 | `+0.023703` |
| alt | 1.212800 | 1.191018 | `+0.021782` |

K-ROUTEA sits **below both floors** (`0.007726` canonical, `0.000682` alt), and the canonical kernel
spread (`0.0237`) **exceeds the canonical band width** (`0.0200`). So the band claim confirmed in §1
is **not kernel-independent** and must not be reported as one. This is the load-bearing caveat of the
lane; it is why `REPORT.md` §5 and §6 name the kernel attribution as open step 1.

## D3 — The QW7D printed number is not the output of its own recipe; S13c's 0.535-0.546 is a parametrization artifact

`QW7D_EFE_BINARY` prints `gamma_v = 1.174696 / 1.209105` (`REPORT.md` §5 table). Its stated recipe
(`R_avg = (5/9) R(39.23 deg) + (4/9) R(90 deg)`, `R(psi) = R_perp + (R_par - R_perp) cos^2 psi`)
evaluates to `1.177378 / 1.212802`. Deltas: `2.682e-3 / 3.697e-3` in `gamma_v`. S13c's "single
angular weight `w ~ 0.535-0.546`" is the weight in **that** recipe's parametrization
(`0.545986 / 0.534981`); in the tensor's own parametrization (a weight on `B_par`) the printed number
needs only `0.303326 / 0.297212`, which is the derived dielectric reading's effective weight
(`0.304264 / 0.301181`) to `0.000939 / 0.003969`. Nothing in this lane adopts, corrects or restates
the printed number; the lane's reproducible numbers are W1 `1.177377 / 1.212800` and W3
`1.174780 / 1.209512`. The record is read-only here — the erratum is a note (open step 2).

## D4 — K-ROUTEA alt uses the wave footing, not the pipeline's rounded `a0`

`X_EXT` for K-ROUTEA is `1.9 a0_can / a0_foot` with the wave footings (`9.360324825e-11`,
`1.1312035414e-10`), whereas `wide_binary_pipeline.py` carries `A0_ALT = 1.13e-10` (rounded). Effect:
`y_extN` moves from `0.992719` (pipeline rounding) to `0.991277` (wave footing), `nu_e` from
`1.585348` to `1.586020`, and the K-ROUTEA alt composite from `1.190798` to `1.191018` — `2.2e-4`,
three orders below the band width and irrelevant to the word (the word does not use K-ROUTEA). No
number is pooled across the two conventions. The record's own caveat ("residual ~5e-4 is the
pipeline's a0 rounding") is the same effect.

## D5 — The V3 anchor is quoted, not re-run

K5 reads `QW7D_EFE_BINARY_results.json` (committed `1c6365a08e`, read-only) for the solver's
`b_par`/`b_perp` and the committed predictions. The V3 solve itself is not re-executed in this lane
(it is a 3-D nonlinear PDE solve of another lane, wall 598 s). The check that matters here is exact
and cheap: this lane's entries equal the committed `b_par_pred`/`b_perp_pred` to `0.0e+00`, and the
committed errors are the printed `0.62/0.46 %` and `0.80/0.49 %`. If V3 were ever revised, the
anchor would have to be re-read; the lane word depends on the entries, which are formula-level and
would remain.

## D6 — One derived reading sits *outside* the canonical band by 6.6e-5, and is excluded by V3 at its endpoint

The exact linear-response eigenvalues of `A^{-1} = nu_e (delta - (L0/(1+L0)) ee)` are `nu_e` and
`nu_e/(1+L0)`. Feeding those into the same quadratic form gives
`sqrt(nu_e(1 - k/3)) = 1.181466` canonical — **6.6e-5 above the band top** — and `1.217945` alt
(inside). This reading is not admissible: its `psi = 0` endpoint `nu_e/(1+L0) = 1.134953` is
**35.3 %** (canonical) / **40.0 %** (alt) away from the V3 solver's `B_par` against a 2 % bar. The
same applies to the unscaled dielectric shape, whose `psi = 0` endpoint `nu_e sqrt(1+L0) = 1.770018`
is `13.2 %` / `14.5 %` off. So V3 — not a preference of this lane — is what selects the record's two
entries as the anchor, and with them the W1/W3 shapes. It is printed because it is the one reading
that would flip the canonical verdict, and readers should see it.

## D7 — The band is not a sharp interval

Amendment 10's band edges carry their own grade rms (`1.1614 +- 0.0175` floor, `1.1814 +- 0.0150` top
canonical; `1.1917 +- 0.0175`, `1.2267 +- 0.0200` alt; `aqual_efe_full_solve_2026.py` header). The
canonical margin to the band top is `0.004023` — a quarter of the top's own rms. The word is
therefore a statement about the **frozen interval**, with the margins printed, not a measurement of
the band's centre. No uncertainty is propagated into the composite, whose inputs are exact given
`x_e`.

## D8 — `q = 0.5` and mass-ratio dependence are not computed

The saturated entries are mass-independent by construction (`B_par`, `B_perp` depend only on `x_e`),
so a mass-ratio run would not move the composite. But the band's own pipeline does carry mass draws,
and a `q = 0.5` line would test that part of the pipeline. Not run; named as open step 4.

## D9 — K5's exclusion bars are weaker than the V3 bars

`FROZEN_CRITERIA.md` §6 wrote the exclusion requirement as `>= 2 %` (and `>= 3 %`) rather than V3's
own 2 %/3 % per-entry bars. In the event the exclusions are `13.2-40.0 %` — an order of magnitude
beyond either bar — so the weaker phrasing changes nothing. Recorded so the criteria are not
retro-edited.

## D10 — Commit mechanism: a private index, and the shared index left stale (disclosed)

Both commits were built with a private `GIT_INDEX_FILE` (`read-tree HEAD` → `git add` of the ten
explicit paths → `write-tree` → `commit-tree` → `update-ref` with a compare-and-swap on the old HEAD)
because plain `git commit` deadlocks on this checkout's LFS process filter (the same finding
`QW8_SYNTHESIS` D12 recorded). The shared `.git/index` was **not** written and **no** `index.lock` was
created or deleted (its timestamp is unchanged at `08:52`). Consequence, stated so the parent is not
surprised: the shared index does not contain this lane's files, so `git status` reports them as
staged deletions (`D `) against `HEAD` when the lane is named as a pathspec, and the lane directory
itself shows as untracked (`??`) at repo level. That is the same state ~169 other already-committed
record files are in (179 `D ` entries repo-wide, 10 of them this lane's, including `QW7D_EFE_BINARY`'s
own files, `CARLS_DECISION_PROPOSED_2026_12_13.md` and `LANDING_PAPER_2026_12_13.md`). Sibling lanes
commit pathspec-only and are unaffected; a `git add -A` sweep would revert this lane and those 169,
and the brief forbids one.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
