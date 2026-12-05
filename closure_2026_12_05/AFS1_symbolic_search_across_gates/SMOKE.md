# AFS1 smoke tests (toy problems only; no search on real, scrambled or planted data has run)

> A hit is a description of data, not a theory. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

- **Enumeration** (`enum_engine.py toy`): synthetic leaves (300 points, 3 classes), planted E = sw(lm) sp(lx); level-2
  set 15,000 of 90,690 (every size up to 5 kept); best zero-float entry `(sp(lx) * sw(lm))`, loss 0.0. Real level-2
  sets (target-free): canonical 15,000 of 87,947, alt 15,000 of 88,024, every size up to 5 kept, 569 evaluation points.
  Timing on a synthetic target: about 0.12 s per row i for four full passes, so about 0.2 s per row and about 50 min of
  one core per L3 run (6.75e8 expressions).
- **PySR** (`pysr_engine.py toy`, offline, nothing downloaded): planted sw(lm) sp(lx) recovered exactly at 40
  iterations, complexity 5; peak resident 1.05 GB (under the 2 GB cap). First checkpoint was empty (the inert SymPy
  mappings were lambdas, which do not pickle); fixed with module-level SymPy expressions, then SIGTERM at 140 iterations
  and resume to 200 tested: state kept, resume loaded the checkpoint, finished rc 0.
- **Structure tests** (`structure.py toy`): R^2_val 0.975; relevance lx 0.86, lm 0.55, others <= 0.006.
- **Driver and watchdog** (`driver.py --toy`, 8 sleep tasks, start / resume thresholds lowered for the test only, one
  fake low-disk reading at the second tick): started 3, paused (SIGTERM to all) at the fake 150.0 GB reading, logged the
  pause, resumed after the clean window, finished 8 of 8. The real thresholds (35 % start, 40 % for five minutes,
  20 %, swap + 2 GB, 157 GB) are hard-coded outside `--toy`. During this test the machine read 17-34 % free memory
  for several minutes before freeing, so the 35 % start line can hold the real run.
- **Gate card** (`gatecard.py --known`): every incumbent known answer reproduced on both footings (G2 FAILS with
  gamma_v - 1 = 8.16e-6; G3 PASSES, Mars 0.173 of its bound; G6, G7 PASSES; G10 FAILS with G10a 0.054087 / 0.053718,
  G10c HUD median -0.647 / -0.686 and AGC 114905 -0.727 / -0.765, G10d +0.210 / +0.189; G11 FAILS; G12 PASSES with
  chi2 7.716 / 7.014, LFL1 LEVEL); the twin E = 0.5 sw(4 (ly - 6)) is caught by G3. `gatecard_known.json`.

Driver log of the toy run:
```
12-05 16:08:03 driver start: maxw 3, budget 10.0 h, tasks 8, done already 0
12-05 16:08:03 watch: free 30%  swap 9.15 GB  disk 159.9 GB  workers 0  max rss 0.00 GB  pending 8
12-05 16:08:03 start toy0
12-05 16:08:03 start toy1
12-05 16:08:03 start toy2
12-05 16:08:43 done toy0 rc 0
12-05 16:08:43 done toy1 rc 0
12-05 16:08:43 done toy2 rc 0
12-05 16:08:43 start toy3
12-05 16:08:43 start toy4
12-05 16:08:43 start toy5
12-05 16:09:03 watch: free 56%  swap 9.07 GB  disk 150.0 GB  workers 3  max rss 0.01 GB  pending 2
12-05 16:09:04 stopped all workers: PAUSE free 56% swap 9.07 (base 9.14794921875) disk 150.0
12-05 16:10:04 watch: free 56%  swap 9.03 GB  disk 159.9 GB  workers 0  max rss 0.01 GB  pending 5
12-05 16:11:05 watch: free 56%  swap 9.00 GB  disk 159.9 GB  workers 0  max rss 0.01 GB  pending 5
12-05 16:11:05 RESUME after 2.0 min
12-05 16:11:05 start toy3
12-05 16:11:05 start toy4
12-05 16:11:05 start toy5
12-05 16:11:45 done toy3 rc 0
12-05 16:11:45 done toy4 rc 0
12-05 16:11:45 done toy5 rc 0
12-05 16:11:45 start toy6
12-05 16:11:45 start toy7
12-05 16:12:05 watch: free 56%  swap 8.98 GB  disk 159.9 GB  workers 2  max rss 0.01 GB  pending 0
12-05 16:12:25 done toy6 rc 0
12-05 16:12:25 done toy7 rc 0
12-05 16:12:25 finished: 8 of 8; failed []; worker wall-seconds 320
```
