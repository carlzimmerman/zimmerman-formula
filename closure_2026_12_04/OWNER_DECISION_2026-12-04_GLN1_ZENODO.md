# Owner decision 2026-12-04: the quasar glide note (GLN1) goes to Zenodo as a new standalone record

Recorded by the coordinating session and committed by itself, after the kit's last commit. A change is a new dated file.

**What the owner was told** (coordinating chat, the evening of 2026-12-04 local time, shortly after 01:00 UTC on
2026-12-05). The revised kit `closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/` had been rechecked by the session and
pushed (origin eac440939e): "The Gaia DR4 Quasar Glide and the Circular-Orbit Acceleration at the Sun: a Quantified
Excess", 6 pages. Headline as printed: the glide toward the Galactic centre is 20.6 to 28.2 % larger than V_c^2/R0, 2.7 to
6.9 sigma depending on which stated errors are counted; on the same sources DR4 sits +0.286 +- 0.148 (in 1e-10 m/s^2)
above DR3, half of the difference, and the error treatments contain nothing for a systematic of that kind. Section 1
prints the record's own frozen labels (form B EXCLUDED on both footings by the glide taken at face value; the LCDM
predicted halo CONSISTENT) beside the red-team reading. Review: 4 of 4 MUST FIX, 13 of 13 SHOULD FIX and 9 of 10
OPTIONAL findings applied. Left for a person: six reference fields read once only; which of the record's two
circular-speed errors is the better one (both are printed); his own read of the sources, the author block and licence,
and whether to name the repository.

**The question put to him:** "Do you want the glide note published on Zenodo as a new standalone record?"

**The owner's answer, verbatim, about 01:20 UTC on 2026-12-05: "Yes, publish it"**

**What was done between his answer and this file.** Reading the metadata before the publish step, the session found that
the Zenodo description (a separate string in the build script) still carried pre-review wording that the review's MUST
FIX 1, 3 and 4 name; the first revision had corrected the note only. It was corrected under departure D2 (local
9e9f460f06, fd0d6800f6, 03c1d3d8e3; origin 39188a052d), metadata only:

- the PDF's text is identical to the reviewed copy on all 6 pages (the session's own comparison); the note's TeX body,
  the Lean files and the publish script are unchanged;
- BUILD: FINAL; AUDIT: PASS (18 of 18 checks, the session's own re-run; check A18 on the description is new); 21 of 21
  planted-error twins bite, two of them on the description.

The owner was told of the correction in the same chat, and that the session reads his answer as covering it, because the
correction makes the page say what was described to him and leaves the note as reviewed.

DECISION: publish the quasar glide note GLN1 on Zenodo

**What this covers.** One record: the kit `closure_2026_12_04/GLN1_quasar_glide_note_DRAFT/` as corrected under D2, as a
new standalone record related to 10.5281/zenodo.24808043 and 10.5281/zenodo.24798824, through `GLN1_publish.py` and every
one of its gates. The session reads no token; the script reads it where the owner keeps it. Any other record needs its
own word from him.

kappa = 1/2 and 5.41 FITTED. Footings stay separate. Rule 6 and P9 stay ADOPTED. Adopts nothing.
