# DEPARTURES — QW9_G15_DR4_LANDING

Numbered departures from the lane's frozen criteria or from the record's stated objects. Nothing here is
repaired silently; nothing here moves a number, a word or a gate.

## D1 · Control C7's rung set (a control defect, found by run 1; both runs kept)

`FROZEN_CRITERIA.md` §6 C7 says "`sigma_sys(b)` rebuilt from the record's ladder shifts by the O12 rule,
bar `1e-12` on `0.04125 / 0.03000`". Run 1 (`qw9_land_RUN1_C7FAIL.out`) read "the ladder shifts" literally
as **all four** rows of `sigma_sys_dr4.json`'s `shifts` block plus the seed-mean entry, and returned
`0.05750 / 0.04500` — **C7 FAIL**, by `1.625e-2 / 1.5e-2`.

The cause is the rung set, not the record: `sigma_sys_dr4.json`'s own note for the `(b)` entry says
*"the NSS-off entry of (b) and (e) is … (gamma_hat(V0 base) + Delta_bar …), `OWNER_DECISION_2026-11-05c`;
the single-seed values beside it are information"*. The single-seed **V3** row is therefore not a rung of
`(b)`. Rebuilt from the record's own rungs (V0 base, the V1 and V2 ladder shifts, the seed-mean NSS-off entry)
the value is **`0.041250000000` / `0.030000000000`, exact to 0.0**.

Both readings are printed in the final `qw9_land.out` (C7 PASS on the record's rung set; the literal five-row
value printed beside with this departure named). No number used by the label changed: `sigma_sys(b)` enters
as the **filed** value, and C1 reproduces the filed label from it to 0.0. Run-1 and run-2/3 outputs are both
committed (`qw9_land_RUN1_C7FAIL.out`, `qw9_land.out`, `_scratch/` stays out of the record).

## D2 · The arrival check: there is no D15, and the DR4 catalogue is not D15

PREREG §0.1 asks a lane to state, before reading numbers, that a named dataset meets the row's description or
to list where it departs. No D15 exists on the record (PREREG §2(a): a post-DR4, DR5-built sample, selection
frozen before its astrometry). The 7,416-pair catalogue this lane reads is the record's **own registered DR4
sample**, already labelled, and PREREG §2 says it "is frozen and … not re-read". So this lane's read of it is
a **reproduction and a reachability analysis** — information only. It cannot move G15's word, and it does not
claim to: the row stays `CANNOT BE DECIDED WITH DATA IN HAND`. This departure is disclosed rather than
avoided because the lane's task is precisely to compute the registered label on the record's own catalogue.

## D3 · `8.1e-6` is a 24-pc evaluation of a FITTED-`L*` object; at the fitted `L* = 25 pc` it is `7.5213e-6`

The record's Newton-side number re-derives exactly as the CFG740 isolated hedgehog
`gamma_v - 1 = (1/2)(s/L*)^2` at `s = 20 kAU`: `8.161142016417e-06` at `L* = 24 pc` (four committed C6 cells
reproduced to 0.0 relative), and **`7.521308482330e-06` at the record's FITTED `L* = 25 pc`** — 7.840 % lower.
The record quotes the 24-pc evaluation to 2 s.f. ("8.1e-6"). This lane prints both, and leaves the choice to
the record: it fits no `L*` and adopts no evaluation point. The difference is `6.4e-7`, i.e. `1.3e-5 sigma_fit`
— immaterial to every number in this lane, and recorded because it is a factor-1.09 on a quoted 2-s.f. number.

## D4 · The two footings' PASS edges sit on opposite sides of Newton — a printed consequence, not a repair

`A - 3 sigma_b = 0.9726665570` canonical (0.434477 `sigma_b` **below** Newton) and `1.0201039336` alt
(0.351475 `sigma_b` **above** Newton). So a datum sitting exactly on form B's Newton-side prediction
(`gamma = 1 + 8.161142e-6`) reads **`UNDECIDED` on the canonical footing and `LAW_FIRST_EXCLUDED` (PASSES) on
the alt footing**. This is the frozen criterion's own arithmetic (different anchors, different `sigma_b`), not
a defect of this lane; it is reported because it means "the data land on Newton" would not read the same word
on the two footings, and no record file states that asymmetry.

## D5 · The two `gamma_hat` objects in `sigma_sys_dr4.json` are not the same fit

`sigma_sys_dr4.json`'s ladder block carries `base_gamma 1.1400` canonical / `1.1525` alt with
`sigma_fit 0.04875 / 0.04625`; the filed label fit (and this lane's rerun) is `1.1375 ± 0.0475` /
`1.1575 ± 0.0487`. The two differ by `0.0025` (one grid step) and `0.0050` respectively — different DP3 runs
with different seed counts. The `(b)` spread is computed on the **ladder base**, the label on the **pipeline
fit**. This lane prints both objects and uses the filed label fit for the label and the ladder for `(b)`
control C7; it never substitutes one for the other and never averages them.

## D6 · C9's "about" bars

PREREG §2(b) prints `0.0269 / 0.0320`, `0.0538 / 0.0639`, `0.0458 / 0.0525`, `0.0345`, `0.0564`, `0.0200`,
`0.0431`, and the pair factors "about 1.9 x" / "about 5.7 x" / "about 1.3 x" / "about 19.6 x". This lane's
algebra gives `0.026900 / 0.031950`, `0.053800 / 0.063900`, `0.045833 / 0.052500`, `0.034538`, `0.056420`,
`0.019978`, `0.043084`, and `1.891x / 5.653x / 1.278x / 19.633x`. C9's bar is `5e-4` on the `sigma` rows and
`0.1` on the pair factors, chosen by this lane as a reading of "about"; the PREREG cell `0.0320` is a 4-d.p.
rounding of `0.031950`. No disagreement beyond rounding.

## D7 · "Unreachable at any N" is a statement at the frozen `sigma_sys(b)` floor of `0.020`

The bound `z_A <= (A - g)/0.020` assumes `sigma_fit -> 0` (arbitrarily many pairs, `sigma_fit ~ N^(-1/2)`, the
PREREG's own scaling assumption) and `sigma_sys(b)` at its **frozen** floor `0.020` (A3(b)/O12
`max(0.020, ...)`). It is therefore a statement about the **frozen criteria**, not about nature: if the record
lowered the `0.020` floor, the bound would move. The lane states the bound with that hypothesis printed, as the
house rule requires, and does not claim any sample can or cannot be built.

## D8 · Environment

Run on `/usr/bin/python3` 3.9.6 with numpy 1.26.2 (the QW8 lane used 3.13.9 / 1.26.4). The pipeline reproduced
the filed fits to **0.00e+00** anyway (C2), so the estimator's RNG stream is unchanged across these versions;
the environment is printed in the results JSON.

## D9 · What `8.1e-6` is, and is not

It is the record's **printed** Newton-side number, re-derived from the record's own C6/CFG740 object. It is
**not** a derivation from form B's action by this lane: the record's claim that this screened number is form B's
wide-binary prediction (PREREG §2(c), §3; CQ2 `95303af61c`) is **quoted**, and CQ2's own seal notes it is
`gamma_v = sqrt(gamma_r)` of the Route F monopole, computed for v3 and never pushed through the DR4 pipeline.
This lane neither confirms nor refutes that identification; it re-derives the arithmetic and prints the label
the prediction would read. The K4 law-form fork in `QW8_SYNTHESIS` (n = 1 vs n = 2) stands untouched.

## D10 · The shared-index display artifact after this lane's result commit

After `1d81ca21df`, `git status --porcelain -- qwen_4_push/AGENTS_2026_12_12/QW9_G15_DR4_LANDING/` in the shared
worktree showed this lane's committed files as **staged deletions** plus the folder as untracked, and
`git diff HEAD --stat` showed them as deletions. That is the known shared-index artifact of this wave (a
sibling's index sweep; recorded the same way in `QW8_DR4_KERNEL`'s D2), **not** a content difference: every
deliverable exists on disk and in `HEAD`, and `git cat-file -p HEAD:<path> | shasum -a 256` equals
`shasum -a 256 <path>` for all seventeen files (`DEPARTURES.md`, `FROZEN_CRITERIA.md`, the results JSON,
`REPORT.md`, `SOURCES.md`, `qw9_land.py`, `qw9_land.out`, `qw9_land_RUN1_C7FAIL.out`, `qw9_pipeline.out`,
`twins/T1-T7.out`, `twins/exit_codes.txt`). No number, word or gate changed.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
