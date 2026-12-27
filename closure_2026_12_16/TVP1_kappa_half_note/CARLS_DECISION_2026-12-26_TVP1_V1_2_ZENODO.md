# Carl's decision, 2026-12-26: publish version 1.2 of the short note TVP1 on Zenodo

Publish version 1.2 of the note "The one-half in a0 = (1/2) c sqrt(G rho_Lambda): a derivation in a thermal-vector completion"
(TVP1) on Zenodo, as a NEW VERSION of deposition 25329104 (v1.1; concept 10.5281/zenodo.25311997). Zenodo's versions list was
checked before this file: the latest version is 1.1 (25329104), and its files equal our receipt.

Version 1.2 holds corrections and one new Lean proof. The derivation inside the completion and its value are unchanged. The
corrections concern what the note says around it:

1. Scatter: the scatter of galaxies does not exclude one classical draw of the field per galaxy (lane K19).
2. The measured value: kappa = 0.417 +- 0.095 on canonical and 0.345 +- 0.078 on alt (CFG493), in place of alpha = 1.06 +- 0.07.
3. A credit: the scale cH/2pi is not in Milgrom's paper of 1999, which gives 2cH and cH. It is in the papers of 2008, 2009 and 2020.
4. Flat space: the reason given for reading the thermal scale as the first moment (Unruh temperature linear in acceleration) holds
   in flat space. In de Sitter space, where TVP-1 puts the field, the same rule would give kappa = 0.4607.
5. The law: the second argument for reading a0 as the second moment does not hold and is dropped.
6. The list of nearest misses left out nearer ones.
7. The frozen action was printed without the switch in its stiffness.
8. Order of the work: TVP-1, and TVP-T as a postulate of its own, were written down after the landing on 1/2 was known, not only the
   degree rule. Version 1.1 said the last only: true, but incomplete.
9. The criteria of each program were committed before the program, but they hold the numbers expected.
10. An independent repeat of the first two programs that the note reported is not on record.

New: of sixteen pairs of statistics only (mean, rms) gives 1/2 (`TVP1_moment_pairs.lean`).

**Known when the decision was taken: point 1. Found afterwards, while the new version was being prepared: points 2 to 10, of
which 4 and 7 to 10 by an independent reading.** They are corrections of the same kind. A second independent reading found
no other false statement in version 1.1 and mended two in the new text; a third look at what was changed found nothing false in it. Point 4 is the one that weighs most: it takes away part of
the support for TVP-3, and the note says so. The numbers are checked against their sources by `TVP1_v1_2_audit.py`.

Prepared files:
- `TVP1_kappa_half_2026.pdf`, 7 pages, md5 bc98e3142d5819e5953430df99449953
- `TVP1_kappa_half_2026.tex`, md5 fc7134b54d83a5ae5b0ebe9687b7d654
- `TVP1_moment_pairs.lean`, md5 3cabea8f420cfa49a9b7a7c77be93757
- `TVP1_repeat.out` (record of the repeat of 26 December), md5 1c519c64b5adeebd381a1e43646cabfb

This file is committed before the deposit. Adopts nothing; no gate word moves by this deposit; frozen v3s kappa = 1/2 FITTED;
footings never pooled.
