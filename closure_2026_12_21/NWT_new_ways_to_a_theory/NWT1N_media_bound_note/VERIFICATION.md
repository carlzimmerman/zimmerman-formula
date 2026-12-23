# NWT1N: what was checked for the note on the response bound

**Status.** A note written from lane `NWT1_response_bound` and its review `NWT1R_blind_review`. Version 1.0,
23 December 2026, prepared for Zenodo as a new record on Carl's decision of that day (`NWT1N_publish.py`; once published,
`NWT1N_record.json` holds the DOI). Information only: no gate word moves, nothing is adopted. kappa = 1/2 and 5.41 are FITTED. The canonical
and alt values of a0 are computed separately and never pooled.

**Bottom line.** The bound holds as stated, for its class of media. The proof in the note is new writing: it works at any finite
switch-on rate and needs no principal values, unlike the lane's. The method itself is known (see `PRIOR_ART.md`).

## Files

| File | What it is |
|---|---|
| `media_response_bound_2026.tex`, `.pdf`, `_tex_build.txt` | the note, 5 pages, and its build log (`tectonic media_response_bound_2026.tex`) |
| `nwt1n_check.py`, `.out`, `.json` | independent check of the proof and the numbers; shares no code with `nwt1.py`; about 6 s |
| `NWT1N.lean`, `compile.txt` | certificate: Theorem 1 from formula (3) on, integrals included, and the algebra after it |
| `NWT1N_MUTATE.lean`, `compile_MUTATE.txt` | the same file followed by seventeen altered statements, each of which must fail |
| `trace_numbers.py`, `.out` | ties every computed number in the note to the output it came from |
| `numbers_fixed.tsv` | every place in the note that prints a number, in reading order: what stands there, and its source or the reason why it needs none |
| `trace_every_digit.py`, `.out` | tests the trace, one change to the note at a time: every digit to each other digit, every number word, every trade of places between neighbours; about 5 s |
| `refcheck.py`, `.out` | compares every reference with Crossref, arXiv, Zenodo or DataCite (needs the network) |
| `PRIOR_ART.md` | what was known before, and the search log |

The three checking scripts and the certificate each have a deliberately broken run that must fail (`NWT1N_MUTATE=1`, or the
`_MUTATE` file). Those write separate `_MUTATE` outputs.

## Results

| Check | Result | Broken twin |
|---|---|---|
| Proof and numbers, second method (`nwt1n_check.py`) | 33 of 33, exit 0 | 19 of 33, exit 1 |
| Lean certificate (Lean 4.34.0-rc2, Mathlib) | exit 0; 17 listed theorems on `propext`, `Classical.choice`, `Quot.sound` only | 17 of 17 altered statements fail, no unaltered one does |
| Every number in the note, and the scalings it states in words (`trace_numbers.py`) | 129 of 129, exit 0 | 119 of 129, exit 1: the thirteen planted faults are caught |
| The trace itself (`trace_every_digit.py`) | 6,703 single changes to the note, 6,703 reported | the unchanged text passes |
| Every reference (`refcheck.py`): title, authors, volume, page, year, and that each arXiv number is the same paper | 42 of 42, exit 0 | 35 of 42, exit 1: the seven spoiled entries are caught |
| The lane's own script, rerun in a scratch folder | outputs identical to the committed ones | not rerun |
| PDF build | exit 0, 5 pages | |

## What version 1.0 changed (23 December 2026)

No statement, formula or computed number of the note changed.

- The author line gives the date and "version 1.0" instead of "draft for reading, not deposited". The flagship paper is cited in its
  current version, 1.22 (10.5281/zenodo.25525305), instead of 1.21.
- `numbers_fixed.tsv` and `refcheck.py` follow these two changes.
- Rerun the same day: the numbers (33 of 33, output identical), the trace and its test, the references, the Lean certificate and its
  altered twin (same theorems, same axioms, same failures), and the PDF build. The twins of the trace and the references fail as before.
- A short fourth literature search (see `PRIOR_ART.md`) found nothing earlier.
- The reviews below were made on the text of 21 December. No new review was made for these two changes.

## What differs from the lane, and why

- **The integral step is now in Lean.** The lane's certificate has the algebra only. `NWT1N.lean` proves, for any positive
  spectrum of finite weight, discrete or continuous: inequality (2) as printed (`band_average`), the bound that follows
  (`response_bound`), that no constant below 2 will do (`sharp`), and the constant 1 when nothing is absorbed below the band
  edge (`gap_bound`).
- **One step of the sharpness argument needed care.** The extremal response tends to its limit on every band narrower than the
  one its spectrum fills, but not at the edge itself, where it runs off to large negative values. The note says so.
- **A direct test of the form claimed as new.** Six lumpy media, each of 30 unequal masses held by springs and by their own
  gravity, were driven in time by a visible mass among them. The response in step was read off the motion, with no response
  formula. Own gravity raises the static response by up to 2.5 times. The bound holds in all 18 cases, and is reached to within
  5 to 7 per cent when the band covers every mode (at a switch-on rate of 5 per cent of the band edge).
- **The lane's needed densities are 0.8 to 2.2 per cent high**, because its grid smooths the kink of the potential at the shell.
  Table 1 and the satellite factors are printed from the new solution. The headline factors are the lower of the two solutions,
  rounded down. For the alt value that gives 3,200 and 1,790; the lane's own numbers are 3,265 and 1,814.
- **The headline is for quadrupole patterns only.** The lane looked at order l = 2. For the broadest pattern, a dipole (l = 1),
  the smallest shortfall at the mean density is about 785 (canonical) or 870 (alt), not 2,900 or 3,200. The recoil of the host is
  left out there. Higher orders need more, roughly as l squared. A third, finite-difference solver gives the same l = 1 and
  l = 2 values, and all 18 cells of Table 1 to 3 parts in a million. The note says so on its first page and in Section 4.
- **What has to survive matters.** The bound asks every frequency in the band to keep its share. If only the plain average over
  directions had to, 2 would be replaced by about ln(2 W0/eta)/2: 3.8 at eta = 0.001 W0, so 1.9 times less density would do. If
  the body has moved for less than about 27/W0, that constant is below 2 and the average alone asks for at least as much density
  as the bound. The note says so in Section 3.
- **Two forms of the law.** The lane used only the AQUAL form. The QUMOND form asks for 2 to 10 per cent more in every cell, so
  the quoted factors hold for both. It can never ask for less. With M the linearised coefficient, AQUAL gives
  `int grad f . grad Phi = max over u of int (2 grad f . grad u - grad u . M grad u)`. Taking the maximum point by point instead,
  over all vector fields, can only raise it, and gives `int grad f . M^-1 grad f`, which is the QUMOND value.
- **To pass the bound is not to keep the pull.** In the lane's direct solution of the programme's own medium, 2 of the 4 cells on
  each value of a0 that the bound allows at 100 km/s come out with the wrong sign (-0.56 and -1.56 canonical, -0.87 and -1.51 alt).
  The note says "allows", never "dense enough".
- **What the mean density compares with.** In the headline cell the halo that the law asks for itself averages about 3,700
  (canonical) or 4,100 (alt) times the mean. A medium that stays at the mean density therefore fails with nothing moving. The note
  leads with the halo comparison. Gravitational charges of both signs do not change this where charge and mass are equal in size,
  because the net charge cannot exceed the total mass.
- **Dipolar media.** The lane and its review looked at the 2009 model, which has growing modes by its authors' own account. The 2007
  and 2015 models are different: stable, with both signs of gravitational charge and positive inertia. The sum rule needs only the
  square of the charge-to-mass ratio, so their small disturbances obey a bound of the same form (section 13 of the check: a
  uniform two-species medium to 1e-14, and three lumpy media with random signs, at most 0.94 of the limit). The note says this and
  draws no conclusion about those theories, whose galaxies are not small disturbances.
- **Prior work.** The lane's short search found no gravity version. Gravity versions of the ingredients exist, and so do earlier
  statements that such a medium must respond fast enough. Two papers of December 2026 (Domiriganji; Procaccia) ask the question of
  moving bodies for khronon theories. The note says so, and claims only the general least density and the numbers.
- **P3 is needed.** One khronon version, with an expansion term, has a linear, passive fluid at rest whose gravity supplies the
  pull. At zero density it keeps the whole static pull below its wave speed (section 13 of the check). Its mass flux is not its
  momentum density, so P3 fails and the bound does not apply. The note says so in Section 5.

## What is not checked by machine

- Steps 1 and 2 of the proof (the sum rule from a kick; positive weights from passivity, by Nevanlinna's theorem), and the
  passage from the bound to a density with its frequency bands. By hand, with numerical tests.
- That any real medium meets the premises P1 to P8.

## First-run faults, kept on record

- `nwt1n_check.py`, first run 15 of 16: my own line for the approach to the limit was too tight (0.995 asked, 0.9949 found at a
  switch-on rate of 1e-3). Replaced by the exact kernel at smaller rates and a test that two ways of averaging agree. No
  statement of the note depended on it.
- `nwt1n_check.py`, section 12, first run: failed on my own lines. The quadrature step was too coarse (1e-6 asked, 1.0e-6 found)
  and the approximate formula is 1.1 per cent off at the largest switch-on rate, where I had asked for 1. Now an adaptive rule
  (5e-14) and a line of 2 per cent.
- `nwt1n_check.py`, section 13: my first test of the khronon fluid computed its frequency from the very relation that it then
  confirmed, so it could not fail. Replaced: the paper's response function must obey the sum rule of Step 1 and stay under the bound.
- `trace_numbers.py`, gaps found by the reviewer, twice. First it let whole classes of numbers through, such as anything between
  dollar signs: two inputs could be changed (the speed in the table's caption, the size of the satellite) and it still passed. The
  first repair, a fixed list without order, still let two formulas trade places (the powers of ten of the two values of a0), let
  3,000 become 0,000, and did not look at references. Now the fixed list holds everything that prints a number, in reading order, and
  the inputs are tied to the data. `trace_every_digit.py` was written to test this. Its first run missed 85 of 969 changes, most of
  them in citation keys; a later one missed 9 of 6,685, all last digits that a rounding rule let slip. That rule is exact now.
- The first two literature searches missed the two khronon papers, the closest prior work. Both are preprints outside arXiv from the
  days before the search; the DOI of one was registered on the day itself. A third search, in DataCite, found them.
- A sentence of mine had been turned round without redoing its number: "0.8 to 2.1 per cent below the lane's" became "the lane's are
  0.8 to 2.1 per cent higher", which is 0.8 to 2.2. Found on a last reading; the text and the trace now use one definition.
- `trace_numbers.py`, first run: it caught one table entry printed as 3.4 instead of 3.3, one percentage printed as 2.2 instead
  of 2.1, and one speed quoted more precisely than the two solutions agree. All three were corrected in the note.
- `refcheck.py`, first run: six of 35 lines were flagged through the matcher (leading zeros in article numbers, a Roman numeral
  before Kelvin's title, a nickname in an author record, JCAP's issue used as volume). No reference was wrong in those lines.
- `refcheck.py`, a gap found by the reviewer: where a journal record existed, the script did not compare the arXiv title. So a wrong
  arXiv number for Mistele 2022 passed (2208.14308, another paper by the same author; the right one is 2103.16954). The script now
  compares every arXiv title, or the DOI that arXiv itself gives where a journal changed the title, and its twin plants this fault.

## Reviews

Three separate AI reviewers. None is a human referee.

1. **Lane NWT1R** (`../NWT1R_blind_review/`), given the claim but not its proof, before this note existed. It re-derived the bound
   and asked that passivity, stability and linearity be kept apart. The note does that.
2. **A referee of this note.** Confirmed the theorem and both constants by its own derivation, all 18 cells of Table 1 with its own
   solver, the Lean files, the QUMOND comparison and five citations; 3,000 random mechanical media reached at most 0.987 of the
   limit. It asked for 19 changes. Those that mattered most:
   - the first page left out "at every speed up to w": a medium tuned to rest and one speed needs almost nothing;
   - the example of a stable but active medium was described wrongly (the probe acts on a mass on a small hill of its own, tied to
     the held mode);
   - "2,900 times too thin" misleads without saying that the halo itself is denser than the mean by more than that; the halo comparison now leads;
   - the bound is necessary, not sufficient, and the table caption had said "dense enough";
   - a wrong arXiv number (above), and a search log that did not list the reviewer's queries;
   - an earlier reviewer was said to have been "given the premises alone"; it had been given the claim.
3. **A checker of the references.** Read the sources of every attribution. Found no earlier least density for following a moving
   body, and called "appears to be new" fair for the inequality. Asked for corrections to three descriptions (Bernard and Blanchet;
   Gustafsson and Sjoberg; Skaar and Seip) and for Zhao and Li 2010. All were made after reading the passages again.

While making those changes, a further reading of the sources found three things no reviewer had raised: Bernard and Blanchet do give
their medium's response time (eq. 4.22); Marsen 2026 and Couchot et al. 2023 belong in the note; and the note's reason for leaving
out dipolar media was wrong for one kind of them.

**The referee's second look** at the revised note found the 19 changes made, and six new points. The one that was wrong: "the mean
matters for media whose gravitational charges cancel". Standing still already needs a charge about 3,400 (canonical) or 3,800 (alt)
times the mass there, more than motion does. The sentence is gone. The others: a comparison with Blanchet's formula that left out
that it refers to the total field; the gap in the trace (above); and three unclear wordings. It recompiled the certificate,
recomputed all 36 numbers of Table 1 and drove 112 more random media with charges of both signs, none above 0.946 of the limit.

**The referee's third look**, at the text added after the second and at the trace, found no error in Table 1, its caption or the
paragraph on accuracy, and no earlier statement of the bound in the two khronon papers. Five points were wrong or loose. All are
corrected, each after a new reading of the passage it rests on:

- The claim of novelty said "whatever the model". The khronon version with an expansion term (above) is a counterexample. The claim
  now names P2 to P5, and the first page says "falls and flows like ordinary matter".
- The sentence on AQUAL- and AeST-type theories left out the same exception.
- Four phrases about the two papers were loose: "single frequency" holds only without Domiriganji's relaxation term, and for each
  direction; the fluid has gravity but, in that paper's words for a halo, no weight in the host; Procaccia tests a halo that is already there, not
  whether one forms; and the law fixes the density only in equilibrium.
- "Cannot keep its extra pull" also covered a halo that a satellite brings along, which P8 leaves out. It now reads "cannot draw its
  extra pull from the host's medium".
- The trace could still be beaten (above).
