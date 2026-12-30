# 05 — F-04 done right: which kernel is the law, with a0 free

30 December 2026. **Information only; adopts nothing; moves no gate word.** kappa = 1/2, 5.41 and
L\* are FITTED; the two footings (canonical / alt) are never pooled. Cold dark energy, never a
particle.

`s01` compared the three functions called "the law" at the record's two fixed a0 values, and the
a0-line looked bad. A referee can still ask: did the a0-line lose only because a0 was fixed at
the calm-charge value? Here a0 is free for every kernel, on the same 153 SPARC discs (CLO1 cut,
2,696 points), and each kernel is judged by the rms of `log10(V²/(ν(a/a0) a R))` and by χ².

## Result

`outputs/s13_kernel_choice_a0free.out`:

| kernel | best a0 (m/s²) | a0/canonical | mean dex | rms dex | χ² |
|---|---:|---:|---:|---:|---:|
| **K-LINE** (a0-line) | 1.4802e-10 | 1.5814 | +0.0037 | 0.1346 | 176,414 |
| **K-SIMPLE** (calm-charge) | **1.1331e-10** | **1.2105** | **−0.0008** | **0.1327** | **159,355** |
| **K-RAR** (McGaugh) | 1.1613e-10 | 1.2406 | +0.0013 | 0.1327 | 159,906 |

* **K-SIMPLE wins**: lowest χ²; K-RAR ties the rms to 1e-4 dex but is 551 higher in χ²; K-LINE
  is worse in rms by 0.002 dex and can only get there by making a0 1.58× canonical.
* With a0 free, **K-SIMPLE's best a0 = 1.1331e-10 m/s² = 1.2105 × canonical = 0.17% above alt
  (1.1312e-10)**. The SPARC discs prefer the alt-like scale; canonical needs the fixed low a0.
  This is a diagnostic, not a choice of footing: it says the data's free scale is alt-like.
* So the answer to F-04 is unambiguous with a0 free: **the law is the calm-charge kernel
  `g_bar = g_obs²/(a0+g_obs)`**. The a0-line is a different curve (the 1+1D SR mass shell); it is
  not the law, and no fitted a0 rescues it on these discs.
* The a0-line's best fit lands 58% above canonical, a0 = 1.48e-10, which would change every
  gate's a0; that is another way to see it is not the same object.

## Files and run

```bash
python3 deepseek_41_flash_1214_push/scripts/s13_kernel_choice_a0free.py
# output: deepseek_41_flash_1214_push/outputs/s13_kernel_choice_a0free.out
```

Caveats as in `01`/`04`: CLO1 cut, unweighted rms, relative χ² (errV ~1 km/s vs 0.13 dex), no
gas/lensing; the point is the comparison at one fixed data set, which is like-for-like.

Termination line: deepseek_41_flash_1214_push; information only; adopts nothing; moves no gate
word; kappa = 1/2, 5.41 and L\* FITTED; footings never pooled.
