# Correction to the quick look on SPARC (same day)

Found by lane BLW6. In `closure_2026_11_06/QX8_sparc_exact_field/qx8.py` the ring fit to the gas curve of **UGC02953** runs away: about 5e7 times too much gas. My guard "the pull must be positive" then set that galaxy to a perfect fit, and it is one of the best measured galaxies in the sample.

Repaired with a smooth bounded fit (gas mass 0.98 of the catalogue's, `fix.py`), rms / median U / tilt:

| | canonical | alt | without the galaxy, rms |
|---|---|---|---|
| m = 0 | 0.0765, 0.62, +0.26 | 0.0808, 0.55, +0.22 | 0.0823 / 0.0869 |
| m = 2 | 0.0690, 0.60, +0.24 | 0.0706, 0.54, +0.17 | 0.0739 / 0.0761 |
| **m = 3** | **0.0611, 0.59, +0.20** | **0.0617, 0.52, +0.14** | 0.0653 / 0.0666 |
| m = 4 | 0.0572, 0.59, +0.20 | 0.0579, 0.51, +0.12 | 0.0613 / 0.0627 |

No word changes. The last column is a warning about how much one galaxy weighs: without it m = 3 sits on the line on canonical and just over it on alt, while the algebraic law reads 0.0573 / 0.0579.

The stored AQUAL parts of QX8 (and what was built on them) also hold T = 0 for this galaxy. Without it AQUAL reads 0.0596 / 0.0602 (stored: 0.0560 / 0.0558), so its G10a word stands. Those files were not changed.
Eight other galaxies have a gas mass between 0.14 and 0.3, or about 3.2 to 3.5, times the catalogue's; their gas curves come back within 7 per cent, so the sum outside the last measured radius is what differs.
Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
