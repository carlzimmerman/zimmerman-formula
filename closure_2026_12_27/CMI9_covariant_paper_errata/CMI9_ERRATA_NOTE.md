# Version 9 (errata only) of "A local, generally covariant field theory of modified inertia"

Record: version 8 of 2026-12-20, 10.5281/zenodo.25452517 (concept 10.5281/zenodo.21854914). Written 2026-12-27,
AI-assisted, not peer reviewed. If `CMI9_record.json` is in this folder, version 9 is published and its DOI is there.

| File | What it is |
|---|---|
| `opus_48_extended_research/papers/COVARIANT_MI_FIELD_THEORY.md`, `pdf/COVARIANT_MI_FIELD_THEORY.pdf`, `.zenodo.json` | version 9: the new notices on pages 1 to 3, then the text of version 8; the metadata of the record |
| `CMI9_BLOCK.md` | the new notices, the only copy of their text |
| `CMI9_DESCRIPTION.html`, `CMI9_NOTES_POINTER.txt` | the new first paragraph of the description, and the new start of the notes field |
| `cmi9_checks.py`, `.out` | the numbers of the notices; this script goes into the record |
| `cmi9_build.py`, `.out` | puts the notices into version 8 and builds the PDF (`--final`: in the papers folder); checks that nothing else changed |
| `CMI9_publish.py`, `cmi9_gate_twins.py`, `CMI9_previous_record_files.json` | the deposit kit, its false twins, the files of version 8 as Zenodo serves them |

## Why it was needed

The paper shares its matter action with the rapidity-gap paper, whose version 7 (10.5281/zenodo.25696000) withdrew
stability and the memory time earlier the same day. Checking what that touches here gave more than a pointer:

- the runaway is present in this paper's own localised equations, once the orbit is put in;
- the derivation in Sec. 6 leaves out the memory force that the value of a0 in Sec. 2 already contains;
- "exactly zero" in an outside field was asserted three times and never derived; it is wrong for this action.

## The check by a second reader (an AI agent that had not written the draft, 2026-12-27)

It derived the main claims with its own code before opening the script. All withdrawals held. In the first draft it found:

- **Two false statements.** "One mode grows": a tilt of the orbit grows as well, for any function that rises with chi. And the
  limits of 47 and 39 years on the memory time were carried over from the exact action of the rapidity-gap paper. This
  paper's theory is the local chi equation, which differs from that action when the memory is longer than the orbit; there,
  with the Sun at rest, the planets set no limit.
- **Two conventions mixed** (chi = g_obs/a0 and chi = (2/3) g_obs/a0). The rates at g_obs = a0 are 2.9 and 3.4 Omega, not 2.7
  and 3.2.
- **A number that hung on an unstated assumption** (the force left by an outside field). It is gone; the statement stays.
- Several sentences of the paper that the same faults overturn and the draft did not name.

All were checked by a separate calculation and taken in. In a second pass over the rewritten text the same reader found eight
smaller faults, the main one shared by its own first report: the planets had been treated as test bodies about a fixed Sun, so
"the planets allow this" and "only a memory time of 10.7 years would pass" said more than was computed. Its wordings were
taken over. It had said it would let the text go on record once they were; it did not read the final version again.

## For the rapidity-gap paper, version 7 (published, not changed here)

- Its notice 3 does not mention the tilt mode, Omega sqrt(1 + 2 mu/(chi mu')). Nothing it says becomes false; the case is
  stronger than printed.
- Its rate of 2.7 Omega at "Y = g_obs/a0 = 1" is in the convention of its eq. (12), where chi = Y. With M1 = (2/3) c/a0
  the same rate belongs to g_obs = 1.5 a0, and at g_obs = a0 it is 2.9 Omega.

## Not worked out

- Whether a galaxy can carry the preferred frame along with it. A star's action contains (1 - mu) times the frame's time, so
  matter pulls on the khronon directly; the T equation around a real source is not solved.
  **Worked out later the same day, after version 9 was published:** a body does carry the frame, but then it loses the law, and a galaxy made
  of stars carries it at no more than about a quarter of its speed. See `closure_2026_12_27/FCB1_the_frame_a_body_carries/RESULT.md`.
- The effect of an outside field on rotation speeds.
- A rule that would discard the growing solutions.
- The Sun's own motion. The planets pull the Sun at only about 1400 to 3100 a0, and the memory force cancels the effect on an
  exact circle only. The second reader's estimate, NOT checked here and orders of magnitude at best: with the Sun at rest in
  the frame the Earth-Mars distance would be off by about 100 m for the alpha = 2 function and by kilometres for the
  exponential law, where ranging allows about 1.5 m; with the exponential function inside the action it would be
  millimetres, but about 50 m or more for a Sun at 230 km/s. If this holds, no memory time passes for the first two.
  **Worked out later the same day, after version 9 was published: it holds.** See
  `closure_2026_12_27/SRM1_the_suns_own_motion/RESULT.md`. The published notices say that the Sun's own motion is not examined.
- For the alpha = 2 function and a Sun moving at 230 km/s, the perihelia of all four planets pass for a memory time of 9.4 to 13.4 years
  (canonical) or 9.8 to 12.3 years (alternative) in the local theory. The paper has retired that function, so the notices
  do not say so.

Adopts nothing; no gate word moves; kappa = 1/2 is FITTED; footings never pooled.
