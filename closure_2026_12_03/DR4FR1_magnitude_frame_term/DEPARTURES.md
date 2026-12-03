# DR4FR1 departures (append-only)

Criteria: `FROZEN_CRITERIA.md`, committed alone first (20c996ee28). POST HOC, information only. kappa = 1/2 and 5.41 FITTED;
footings never pooled; Rule 6 stays ADOPTED; adopts nothing.

- **D-FR1-01 (details the criteria left open, fixed before the result was read).** The r_b Newton skies of section 7 use the earlier
  lanes' own main-sky seeds (DR4SX1's SEED0X + k for U, DR4UX1's SEED_MAIN + k for V, tag 77, H0 index 0), so that the 'all'
  reference reproduces theirs (check K2: max difference 7e-18 for U; the V check is printed in `fr1_rb_V.out`). The information-only
  fits (0.3-100 kAU, rotation + glide, the boundary scan) use 50 sign flips instead of 200; the word fits and every twin fit use 200.
- **D-FR1-02 (K2 for sample V).** The first run of `fr1_rb.py V` looked for the Newton reference under the wrong key of
  `ux1_results.json` and so printed no K2 line; the key was corrected (`Newton.mean`) and V was rerun. Nothing else changed (same
  seeds, same skies from the checkpoint).
- **D-FR1-03 (impact as information).** The frame word is not FRAME TERM PRESENT, so section 8 runs as information (section 6's last
  line): the combined X13 rotation is removed from the X13 pairs, and no EXCESS word is printed.
- **D-FR1-04 (sample V provenance).** Sample V was copied from DR4UX1's session work folder into this lane's git-ignored work folder;
  its sha256 equals the value DR4UX1 committed in `ux1_build.json` (f1e214a6aaa8221a1621f4629e2184fb207a02c422473bdb0d4349fa330060a3),
  asserted in code on every load, so no rebuild was needed. To rebuild it from the repository instead: `ux1_build.py --scr <dir>`
  (DR4UX1's builder, from the shell's stage F / stage A files) and check the same sha256.
