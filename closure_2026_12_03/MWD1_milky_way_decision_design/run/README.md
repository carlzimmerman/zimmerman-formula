# MWD1 design B: run code

`mwd1_run.py` is the run code of `../FROZEN_CRITERIA.md` (sha256 44fc61c4...afaf) and `../DEPARTURES.md` (C1-C9). It was
written and rehearsed before any row of design B's sample existed. The frozen SB1 script is imported for SB1's `load`,
`frame`, `to_cyl` and `slope` and is hashed (4b431be2...), never edited. LFL1 and MWB1 are run unchanged as subprocesses.

kappa = 1/2 and 5.41 FITTED; footings never pooled; not theory closed. Self-built only; not blind to SB1's curve; the
expected word is LEVEL (preference chance about 0.14-0.18). Adopts nothing.

## Where things go

- `.out` / `.json` of every step: this folder.
- Bulky tables: `--work-dir`, outside the repo. This holds `mwd1_xmatch.npz` (no velocity) and `mwd1_vel.npz` (written by
  `--curve`).
- Zhang index: next to the HDF5 files.
- External paths come from the CLI, or from `MWD1_EXT`. The default for `MWD1_EXT` is `_external_data` beside the repo.
- Only basenames and sha256 prefixes are printed.

## Command sequence

Run every step with `nice -n 10 python3 -I -B`. The `-I` flag is required because the Zhang files are untrusted
downloads. Run the steps from this folder, in the order of criteria section 9.

```sh
cd closure_2026_12_03/MWD1_milky_way_decision_design/run
R="nice -n 10 python3 -I -B mwd1_run.py"

# 0. Before data (done; outputs in this folder)
$R --r1                  # code-path rehearsal on SB1's input -> r1.out   (must reproduce sb1_dr4.json to 1e-6 km/s)
$R --g2-rehearsal        # G2 on a STAND-IN (SB1's Ou+24 positions) -> g2_rehearsal.out
$R --twins-rehearsal     # T1-T4 on synthetic samples on the stand-in -> twins.out

# 1. Zhang index. Resumable: it indexes every HDF5 whose OK line is in the download log.
#    --watch keeps polling every 60 s until all ten are indexed.
$R --zhang-index [--watch]      # -> zhang_index.out; *_idx_b16.npz beside the HDF5 files

# 2. After the release-day session's COUNT and chunks (DR4 chunk CSVs in --dr4-dir). No velocity is read here.
$R --xmatch [--colmap colmap.json]      # -> xmatch.out
$R --gate-g1 [--plx-bias-sign subtract] # -> g1_dr4.out
$R --gate-g2                            # -> g2_dr4.out   (20 realisations x 3 truths, on the real positions)
$R --twins                              # -> twins_dr4.out (T1 / T4 on the real positions)

# 3. Velocities. --curve refuses unless g1_dr4.json, g2_dr4.json and twins_dr4.json exist.
$R --curve [--colmap colmap.json]       # -> curve.out
$R --brackets                           # -> brackets.out (every bracket and FRAGILE variant, with bootstraps)
$R --build-file                         # -> mwd1_dr4_mwb1.json, mwd1_dr4_mwb1_random_only.json, fragile/*.json
$R --score                              # -> score.out (LFL1 + MWB1 once on each file; gates; post hoc odds)
```

### DR4 chunk files

- Format: CSV or ECSV (`.csv`, `.csv.gz`, `.ecsv`) in `--dr4-dir`. File names containing count, log or manifest are
  skipped.
- Each file needs a header row with the frozen column names of criteria 5(b).
- Renamed columns: if ESA publishes a column under another name, pass `--colmap` with a JSON object
  `{"frozen name": "published name"}`, for example `{"logg": "logg_gspphot"}`. The mapping is logged.
- Duplicate `source_id` rows are removed. These come from chunks split in halves for transport.
- `tentative_parallax_bias` is subtracted by default. ESA's gaia_source text, as read in `../products/PRODUCTS_SCAN.md`,
  says "to be subtracted from parallax". Use `--plx-bias-sign add` only if the data model says otherwise.

### Third-party curve

If a third-party DR4 curve appears before the result (criteria 8), score it directly:
`python3 -B ../../../closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py --score <its file>`. Label it
"published, independent".

## Choices the criteria leave open, made in the code (for the owner's review)

1. **Zhang index rows.** The index keeps every Zhang row with |b| < 16 deg. The quality cuts (`quality_flags < 8`,
   w > 0, w/err >= 5) are applied after the cross-match, because criteria 3 orders it "match nearest, then quality".
   An index cut on quality first could match a DR4 row to a second-nearest star.
2. **Monte Carlo seed.** The MC shares the generator with the bootstrap (seed 20261203), in SB1's draw order.
3. **Coherent pairs.** The R0 and distance pairs are star-tagged: each star stays in its primary bin, which is
   `map/BUDGET.md`'s primary choice. The norm_frac medians are taken over the scored bins (R <= 27.5).
4. **Bracket bins.** Every bracket and FRAGILE variant is run on the primary bin edges (edges held).
5. **FRAGILE file contents.** Each FRAGILE file carries:
   - its own R and V;
   - sigma_stat = its bootstrap half-width (+) the primary's bin-to-bin systematic;
   - the primary's norm_frac;
   - R0_kpc = the variant's R0 for the R0 pair.
6. **FRAGILE rule.** The word is FRAGILE if any FRAGILE file changes LFL1's vector word on that footing. MWB1's rows are
   printed for each FRAGILE file as information.
7. **Random-only variant.** sigma_stat = the bootstrap half-width; norm_frac is kept, as SB1's random-only variant did.
8. **gspphot error.** The `distance_gspphot` bracket uses Zhang's fractional parallax error, because no gspphot error
   column is fetched.
9. **G2 truths and pulls.**
   - True parallax = observed w_Z + err x N(0,1), redrawn while <= 0.
   - The form B and halo truths are read at R x 8.122 / 8.178, as the scorers read them.
   - The diagnostic-shape truth is SB1's diag file curve, interpolated and held flat outside 6.25-26.9 kpc.
   - "s = 0.895" is the sealed tabulated s- = 0.89503.
   - PASS needs every truth to pass.
   - Pull sd uses ddof = 1.
   - A zone with no bins is not evaluable and is not counted. The >27.5 zone counts when it has bins.
10. **T3.** The 5-star bin is forced into the edge list, because with NMIN 20 the 5 stars would form no bin. That case
    is printed as information.
11. **T4.** The test is read on the canonical footing, the footing whose curve is injected. The file's V is the model at
    R x 8.122 / 8.178, so it is noise-free in the scorer's frame.
12. **G1 nulls.** Rows with a null `tentative_parallax_bias` are left out of G1, and they are counted.

## Findings of the pre-data rehearsal (see the .out files)

- **R1 PASS.** Bit-for-bit: every bin's v_c, 16th and 84th percentiles, edges, h, n_disc and slopes differ from
  `sb1_dr4.json` by 0.
- **G2 on the stand-in FAILS by construction.**
  - The mock has no tilt, so its true cross term is 0. The frozen primary estimator subtracts T = <v_R^2> - <v_z^2>
    (spherical alignment).
  - That biases the inner bins by about -0.6 to -1.0 % of V, above the 0.5 % limit. With T = 0 the same code is unbiased
    (median +0.02 %).
  - The claimed sigma_stat includes the cross-term and HNU pairs. These are about twice the real scatter in the inner
    zones, so the pull sd is 0.43-0.54 there, below 0.8.
  - The frozen G2 on the real positions is expected to fail the same way: NO VERDICT (KNOWN ANSWER).
- **T2's 2.0 +- 0.2 % is the naive response.**
  - The estimator's response is 2.02 % x <v_phi^2>/V^2. That is 1.83-1.94 % on the stand-in, which passes.
  - In the synthetic end-to-end test, a 20-star outer bin gave 1.73 %, which fails.
- **T1 cannot bite on mocks that read LEVEL.** The T1 rule does bite on the decisive T4 file under `LFL1_MUTATE=1`.
