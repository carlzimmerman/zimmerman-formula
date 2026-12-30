# J3: the exact disc equation on the slow gas-rich discs

Read `00_SHARED_RULES.md` first. Suggested agent: HY. Not Ergo, because the claim is Ergo's.
Size: a day or two.

## The lead (Ergo's word, not checked by the writer of this brief)

`ergo_1_push/wave2/static_reduction/RESULT.md` says:

* for a source that is not spherical, the law does not hold point by point: an exact vortex
  field meets the algebraic relation without being the field of the source (near lines 23 and
  142 to 144; Lean names `vortex_norm`, `vortex_mu`, `vortex_div`, `vortex_curl`);
* the outer branch of the law holds only for `g_N >= 0.00569015 a0` (line 108, `gNthr`).

The gas-rich discs on the card were graded with the point-by-point recipe, and thin gas discs
are the least spherical bodies there. They come out slow: EVP1 parts `p1b` (gas-rich dwarfs
with curves), `p2`, `p3` (gas-rich ultra-diffuse galaxies) and `p4` (AGC 114905) in
`closure_2026_12_28/EVP1_every_part_at_once/evp1_lib.py`.

## A caution before starting

That the algebraic relation fails for non-spherical sources is old knowledge for equations of
this kind (Bekenstein and Milgrom 1984). Brada and Milgrom (1995) found the difference in
thin discs to be modest, of the order of ten per cent. Find both papers and check that figure
yourself; it is written here from memory. If it holds for our equation, this job is likely to
meet its kill line. That is a fair ending. Run it to know, not to rescue.

## Step 0: check the claim

1. Build Ergo's Lean in a copy (`W2A_*.lean`, `build.py`), without overwriting its saved
   outputs. Confirm no `sorry` and standard axioms only.
2. Say what the vortex proves and what it does not. A field with curl is not the gradient of a
   potential, so it shows the algebraic relation does not pin the field down; it does not by
   itself give the size of the effect in a real disc.
3. Take the exact static equation from the record, not from this page: Ergo's W2-A result and
   the action on record (STA1's push with the even clock, OWH13 and OWH14).

## Step 1: freeze the page

* Bodies: AGC 114905 and the gas-rich dwarfs with curves of part `p1b`, taken from
  `evp1_lib.py`. NGC 3741 and DDO 154 are named in EVP1's `RESULT.md`. Take the list from the
  record.
* Mass models: gas and stars as the record used them. Thickness and inclination held at the
  published values. A change of inclination is reported as a sensitivity, never as a cure.
* Both footings. Ordinary gravity with a counted halo through the same solver.
* The count of points below `gNthr` in each curve, and which branch of the record's law
  applies there.

## Step 2: solve

* A solver for the exact static equation in two dimensions (radius and height).
* Known answers: a sphere must return the algebraic law to the solver's tolerance; a Kuzmin
  disc, for which an exact solution of this kind of equation is in the literature, must be
  reproduced. Show convergence with grid size.
* For each body: speed from the exact equation, speed from the recipe, the measured speed, at
  each measured radius.
* At least three sabotage runs with their own output names.

## Kill line

For each body and footing, compare the shift (exact minus recipe) with the shortfall
(measured minus recipe) at the measured radii. If the shift is smaller than the shortfall, or
has the wrong sign, the exact equation is not the cure for that body. If that is so for AGC
114905 on both footings, stop: record "not the cure".

## Done looks like

One table per footing: body, mean shift, mean shortfall, the fraction of the shortfall
explained, the number of points below `gNthr`. Then EVP1's parts `p1b`, `p3` and `p4` regraded
with the exact speeds through EVP1's unchanged lines, and one verdict line.
