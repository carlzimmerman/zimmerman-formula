# GPN1 shared brief: many new ways at the gas-share puzzle, in parallel

2026-12-24. TEST lanes. Information only; adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* are FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2 = 2888.3 km^2/s^2/kpc) / alt (1.1312e-10 = 3490.5), never pooled. Say "cold dark energy" or "calm charge", never a particle.

## The puzzle
The galaxy law g = gN/2 + sqrt(gN^2/4 + a0 gN) on ordinary matter alone says: discs with equal stars + gas (M = Mstar + 1.33 M_HI) turn equally fast. They do not. Let x = log(gas/stars) less its middle value at that ordinary mass.
| what | slope of log speed on x | where |
|---|---|---|
| line widths, 8,523 discs (FASHI), the law's miss | -0.062 +- 0.019 | closure_2026_12_22/GSH1_gas_share_of_equal_discs (RESULT.md, RESULT_A2.md, gsh1_width.py) |
| edge minus inside, measured curves | -0.072 +- 0.021 fresh, -0.050 +- 0.014 SPARC | same, RESULT_A2.md |
| last rings with stars weighed inside by the law | law breaks at gas-rich edges | closure_2026_12_23/SWI2_star_discs_from_images |
| small companions 30 to 300 kpc out | -0.059 +- 0.017 (blind -0.051), a perfect law reads +0.015, halos by star mass -0.046 to -0.060 | closure_2026_12_24/CGS1_companions_by_gas_share (RESULT.md, cgs1_lib.py, cgs1.py) and CGS1B_blind_companions |
Halos whose mass goes with STAR mass fit all of it. Halos whose mass goes with ordinary mass miss as badly as the law.

**The theory on record** (closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md, sections 1 to 7 and 11): cold dark energy as a calm charge that pushes itself apart; at rest it gives exactly the law; it needs enough charge X = cold mass over ordinary mass (cosmic 5.41, supply written X = 5.41 (1 + eta x star share)). Short supply and late growth together explain at most about half of the trend (GWP17, GWP18).

**The doubts:** (1) the companions' trend shrinks for the loneliest discs; (2) star masses too heavy in step with gas share by 0.2 to 0.4 dex per unit of x would fake the companions' and the line widths' trend (but moving star mass makes "edge minus inside" worse on SPARC); CIG2 (closure_2026_12_24/CIG2_light_on_weighed_stars) found older catalogue masses too heavy for blue against red galaxies by 0.22 +- 0.06 dex when stars are weighed by motion.

## Data on disk (read only, no home paths in files)
- `_external_data/gsh1/fashi.npz`: FASHI hydrogen discs with stars (n, ra, dec, cz, D, W, W20, snr, mhi, emhi, Sb, Ss, sba, a50, d26, gr, msS, morph, seen, sga). `gsh1_width.json` "mid" = polynomial of log(1.33 HI/stars) in log ordinary mass. `_external_data/dsc2/discs.json`: ALFALFA.
- `closure_2026_12_24/CGS1_companions_by_gas_share/cgs1_lib.py`: hosts(), neighbours(), sample(), v2(model, ...) speeds of every model incl. the theory's own halo runs ("calm"), kernel(), sigma(), fit(). cgs1_simba.py: the Simba sky. Import with sys.path; do not change those files.
- `_external_data/lam1_dynpop_2026_11_03/SDSSDR17_MaNGA_JAM_v2.fits`: stars weighed by motion in MaNGA. `_external_data/kmp2/mangaHIall.fits`: hydrogen for MaNGA. `_external_data/gsp2/sdss_ra*.csv`: SDSS spectra (Dn4000, H-delta) near the discs. `_external_data/swi2`, `apf1`, `swi3`: measured curves; SPARC: grep "SPARC" in GSH1/SWI2 programs for its path.
- `_external_data/simba_m100n1024_s50_caesar`, `tng1`, `universemachine_dr1_bolshoip`: simulated skies. `_external_data/gwp16`, `gwp17`, `gwp18`: the theory's halo runs (program closure_2026_12_23/GWP14_drag_and_breaking/gwp14_lib.py).
- Bent light: CIG1, CIG2, LSP1 (`closure_2026_12_23/LSP1_light_against_spin`), stores in `_external_data/cig1`, `lsp1`, `wfi4`, `wfi10`, `clf5`.

## Rules for every lane
1. **Time: look at `date` first. Hard stop at 10:59 local time. Final message by 11:00.** A small finished test beats a big unfinished one. If your lane cannot be decided, say so plainly and why.
2. Work only in your own new folder `closure_2026_12_24/<ID>_<short_name>/` and `_external_data/<id>/`. Change no other file. Check first (ls, grep the record under closure_*) that the test has not been done; if it has, say so and take the untested part.
3. **Fix the rules before you look:** write FROZEN_CRITERIA.md (question, sample, the one number, the forecasts of the rivals with numbers, words and their lines, what would make it fragile, what you already knew), under 60 lines, and commit it ALONE with `git commit -F - -- <path>` after `git add -- <path>` (message in plain English, ending with the line `Co-Authored-By: Claude Opus 5.6 <noreply@anthropic.com>`). If index.lock is in the way wait and retry. No other git command that changes anything; never push. The main session commits the rest.
4. Test the method on made-up data with a known answer before the real reading: it must find a planted effect and must not find an absent one.
5. |miss| up to 2 errors HOLDS / FITS, 2 to 3 STRAINED, above 3 BREAKS. FRAGILE if a fair change of choices changes the word. Attack your own result, above all if it favours the theory. No claim of "solved" unless discs AND companions are met with no freedom left over.
6. The machine is busy: one process at a time, OMP_NUM_THREADS=OPENBLAS_NUM_THREADS=VECLIB_MAXIMUM_THREADS=1, each command under 90 seconds, `nice -n 5`. Stop only programs you started. No downloads of data. Web searches for published numbers are allowed (cite the link in RESULT.md); never send names, e-mail or project details.
7. Plain English, no em dashes, no home paths, no personal names of private people, never quote chat. Every page ends with: "<ID>; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."
8. RESULT.md (word first, a table of numbers, what it means for the puzzle, attack, what would settle it), under 80 lines.

**Final message to the main session, under 250 words:** the word; the one number with its error beside each rival's forecast; how much of the -0.06 your way explains for discs and for companions (in per cent, with error); is the idea new against this record; the worst doubt; whether the rules were committed before the reading.

GPN1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
