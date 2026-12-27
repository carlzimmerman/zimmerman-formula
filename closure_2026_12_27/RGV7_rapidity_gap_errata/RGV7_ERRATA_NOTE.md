# Version 7 (errata only) of "A causal variational worldline action for modified inertia: the rapidity gap"

Record: version 6 of 2026-08-08, 10.5281/zenodo.21853543 (concept 10.5281/zenodo.21845411). Written 2026-12-27,
AI-assisted, not peer reviewed. If `RGV7_record.json` is in this folder, version 7 is published and its DOI is there.

| File | What it is |
|---|---|
| `opus_48_extended_research/papers/RAPIDITY_GAP_MI_ACTION.md`, `pdf/RAPIDITY_GAP_MI_ACTION.pdf`, `.zenodo.json` | version 7: the errata on pages 1 to 4, then the text of version 6; the metadata of the record |
| `RGV7_BLOCK.md` | the errata block, the only copy of its text |
| `rgv7_build.py`, `.out` | puts the block into version 6 and builds the PDF; checks that nothing else changed |
| `rgv7_orbits.py`, `rgv7_stability.py`, `rgv7_moving_sun.py`, `.out` | the numbers of the notices; the three scripts go into the record |
| `RGV7_publish.py`, `rgv7_gate_twins.py`, `RGV7_previous_record_files.json` | the deposit kit, its false twins, the files of version 6 as Zenodo serves them |

## 1. The check by a second reader (an AI agent that had not written the draft, 2026-12-27)

It derived the main claims its own way before opening the scripts. The core of all notices held. It found 14 points; all
were checked and taken in. The four that changed something of weight:

- **The Sun was assumed at rest in the preferred frame.** If the frame rests in the Galaxy, the Sun moves through it at
  about 230 km/s and Saturn's perihelion drifts ten to fifteen times more than INPOP10a allows, at every memory time tried. This
  holds for the alpha = 2 function of the paper; a steeper one (alpha above about 2.2) would escape. New part of notice 5; `rgv7_moving_sun.py` confirms it by two methods, with the true direction of motion.
- **"Ostrogradsky-free" had been left standing.** It is withdrawn, in notice 3.
- **One number used a different normalisation of a0 from the rest** (short-memory drift of the Earth), and Mercury's drift
  was 2 per cent high because a mean speed stood where sqrt(GM/a) belongs. Both corrected; the limits of 47 and 39 years
  did not move.
- **The 21 sigma is this work's own estimate** and rests on an assumed error and on clusters holding no unseen mass. The
  notice now says so.

The same reader then looked at the rewritten block: the numbers hold, and six wordings were corrected (the planet conflict
tied to alpha = 2; the perihelion estimates assume that the runaway solutions can be discarded; four small ones). The
wording after those six corrections has not been read by it again.

## 2. A fault found while building: the version 6 PDF misprints equations

The converter `build_rapidity_gap_pdf.py` silently deleted characters it did not know: 62 in this paper, among them 23
primes and 19 integral signs, so eq. (12) is printed there as mu + (Y/2) mu. The text file of the record is right.
`rgv7_build.py` prints them and also mends root signs, lost carets and the overprinted table of scripts. Every word after
the block is that of version 6.

The same converter made other published PDFs. By a count of the source texts, `THE_COMPLETION.pdf` lost 68 characters,
`CLUSTER_RESIDUAL_DENSITY_NOGO.pdf` 15 (mostly the sun sign of solar masses) and
`WHY_SKORDIS_AND_ZLOSNIK_WERE_RIGHT.pdf` 5. Those three PDFs were not looked at page by page and nothing was done to them.

## 3. Paragraph for the Zenodo description

The paragraph is the first one of the description in `RAPIDITY_GAP_MI_ACTION.zenodo.json`; its text is kept there only.
The version 4, 5 and 6 paragraphs of the present description repeat the stability claim and the bound. They stay,
below this one. The record's "notes" field repeats them too; it now begins with a short pointer to the errata.

## 4. What else is touched (not part of this deposit)

- **The companion paper, 10.5281/zenodo.25452517.** It takes over lambda = 3.2 x 10^4 years and N >= 2.1 x 10^6 in the
  table of its Sec. 2; its relation a0 = (2/3) c m^2/g does not depend on them. Its matter action is the one of this
  paper, so notices 3 and 5 apply to it. Its checks of the khronon are not touched, but its words "ghost-free action" cover
  the matter part too and were not examined here. It still prints kappa = 0.551 +- 0.043; the value now in force is
  0.417 +- 0.095 (canonical), 0.345 +- 0.078 (alt). It would need a short pointer of its own.
- **The published script `mi_ghost_rotframe_verdict_2026.py`** still prints that the growing mode is genuine (check B1b).
- **Not examined here:** what the action says of a body made of many parts. Milgrom (1994) raises this for every such
  theory. The atoms of a star feel accelerations far above a0, and the paper treats a star as one point.
- **Limits of the check:** the planetary numbers are first-order estimates against published perihelion limits, not a fit;
  the search for an earlier version of the relativistic form was short.

Information only; adopts nothing; no gate word moves; kappa = 1/2 is FITTED.
