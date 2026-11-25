# DR4BR1: an outcome-complete branch registry for Gaia DR4 wide binaries (pre-data)

Owner's go 2026-11-25 ("yes"). Criteria committed alone first (30024796f4); amendments A1 (0bca579941), A2 (with the A1
run, 09f7274a4e), A3 (701125f90a). Offline. kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here
says the data favour the framework. No frozen scoring is changed; form B stays the only headline; a branch name is never a
verdict and never a success.

## What it registers

Every label the release-day scorer can print maps to one theory (criteria section 1, A2, A3 (c)); the branch is named by the
separation-resolved profile (Amendment 14(c)) against three templates, with gamma-hat's frozen label required compatible:

| branch | theory | gamma-hat it predicts (canonical / alt) | dead if |
|---|---|---|---|
| BN | form B (screened): Newtonian | 1.000 | its flat template is rejected |
| BS | the chain's filtered law at xi-hat | up to 1.0725 / 1.0900 (Amendment 14) | its template is rejected; xi-hat below the Solar-System floor |
| BM | none (the record's gap) | between the chain's ceiling and its falsification line, profile unresolved | — |
| BL | the bare a0 law with the Galactic field | 1.1875-1.1950 / 1.2375-1.2425 (QUMOND field solve, A3 (d)) | its template is rejected |

## Results (`dr4br1_console.txt`, `dr4br1_results.json`, templates pinned by sha256 in `TEMPLATES_SHA256.txt`)

- Controls pass: K1 population mirror bit-identical; K2 the chain's templates equal XR22's; K3 the bare law's limits; K6
  the record's QUMOND solver reproduces D2's 1.1751 / 1.2095 (1.1737 / 1.2079); K7 a Newtonian world with a +0.03 offset is
  named BN (180 / 198 of 200).
- **The bare law through the frozen estimator: 1.1925 canonical / 1.2375 alt** (kappa 0.9947 / 0.9957); variants 1.1925 /
  1.2325 (simple kernel) and 1.1725 / 1.2200 (algebraic). K5 (reported) fails: alt lies above the guard edge 1.23 (A2).
  An independent agent check reproduced 1.1925 / 1.2375 and the per-bin profile to 0.0005, and found the resolution
  (+0.0025 / +0.0050) and equal-mass (-0.005) systematics carried in A3 (d).
- **K4 FAILS as frozen under A3 on the canonical footing**: at N 30,000 the Newton template is named BN in 177 and the chain's
  floor BS in 179 of 200 draws (the bar is 180); the bare law 200. Alt passes (198, 200, 200). The cause is A3's free offset,
  which halves the Newton-chain separation (chi^2 36 -> 20). Not repaired; the bar is not moved.
- **At DR4's expected N (about 8,000), canonical:** the bare law is named BL in 172 of 200 draws; Newton is named BN in 50; the
  chain's floor BS in 20; the rest are unresolved. Noise-free separations with offsets fitted: Newton vs bare law 42.8,
  chain floor vs bare law 15.8, Newton vs chain floor 5.4. **So at DR4's size the profile can catch the bare law and mostly
  cannot separate form B from the chain.**
- The mass split (bare law: low-mass pairs +0.02 to +0.03 at 3-10 kAU; chain: none) is far below detection: per-bin z at most
  0.61 at N 8,000 and 1.19 at N 30,000 (canonical).
- A chain world at xi = 0.061 pc is named BS, BN and unresolved in comparable shares at N 30,000; half the bare law's amplitude
  is named BS (179 of 200): xi is free, so BS absorbs intermediate rises (A3 (e)).
- MUTATE (T_L <- T_S(floor)): the bare-law and chain-floor cases are named 0 of 200 times (from 200 and 179): DETECTED.
- Lean: `DR4BR1.lean`, 7 theorems, exit 0 (incl. `a1_overlap`, the flaw A3 (a) fixes); twin 7 of 7 fail.
- Release-day tool `dr4br1_name.py` (self-test PASS; refuses an unpinned template file). DR3 code path (NON-SCORING):
  canonical BM (gamma-hat 1.0750 above the chain's ceiling, profile unresolved), alt unresolved.

## On release day (after O15 / O16)

Run DP8's `dp8_sepbins.py` also on the NSS-off rung catalogue, then
`python3 -B dr4br1_name.py --outcome outcome_map_dr4.json --sepbins sepbins_dr4.json --sepbins-nssoff sepbins_nssoff_dr4.json --nssoff-gamma canonical=G,alt=G --tag "DR4 <date>"`.

## Run history (all kept)

Run 1 (`*_run1*`): the observed Galactic field fed in as Newtonian, the algebraic law; bare law 1.1050 / 1.1200; K4 could not
name Newton. Run 2 (A1, committed in 09f7274a4e): field solve; K4 passed with the BN-first rule A3 (a) removes. Run 3 (A3,
this README): the files without a run suffix.
