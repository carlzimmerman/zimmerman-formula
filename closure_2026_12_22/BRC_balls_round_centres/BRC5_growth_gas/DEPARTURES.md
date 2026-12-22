# BRC5 departures (after CANDIDATES.md, 15ccfea1dd)

1. **Two starting profiles for the lone halo** instead of one. "mean" is the frozen one (the mean round a place that stands out). It makes the standard halo fall in all at once, at z 0. "hist" was added before any run was read
   for a word: the same outside, but inside it gives the usual growth history (half-mass redshifts from memory, PROVISIONAL). Both are printed.
2. **"Fallen in"** means 0.3 of the largest radius, not 0.1: with a little angular momentum a shell never gets to 0.1. Set after the first test run.
3. **Newton control for the lone halo:** the standard barrier is 1.68 to 1.69 with crossing shells; it is used as the reference, not 1.686.
4. **Smallest ball on the mesh 2 cells**, not 1.7: the slopes of a narrower blur are too poor.
5. **Four mesh faults found by the tests against exact balls, all before any growth run:** ball edges smeared on the coarser mesh (now drawn one level finer); peak read at its cell and not at its place (gave a false push); blur by the
   7-point heat flow made peaks too sharp by 7 per cent (now the exact Gaussian); wide balls went to the coarser mesh too early. One fault was in the exact formula used for a quick comparison, not in the mesh.
6. **Pull as slope of the energy:** judged by the median of seven random fields (line 5 per cent, set after seeing single fields). Where a peak is about to die the slope is steep and single fields miss by more.
7. **D from the excess density** (reading B) is run as well, since BRC4 lets that reading decide and the coordinator asked how much hangs on it. In this lane reading A (mean inside) decides, as frozen in CANDIDATES.md.
8. **T2 letting go at X = 10** was asked for after the freeze, then withdrawn by the coordinator. Not run.
9. A convergence check of the lone halo was stopped by another lane by mistake and run again; no number of the stopped run is used.
10. **A limit on dying peaks** (LIM in pm.c), added after the first control run and before any growth run. When a peak is about to die its place moves without bound and one radius of the ladder can carry a huge pull (one random field in seven).
   In the exact law this is spread over the radius and stays finite. The mesh now holds the least slope at a tenth of the mean one, only in that part of the pull.
11. **A third way to count halos, measured on the mesh** (halos_mesh.py): the k-th heaviest halo with the law against the k-th heaviest without, same sky. CANDIDATES.md planned only a check of the same halos above 1e13 Msun. Written after way (a) had turned out to put
   more than all matter into halos (share printed in count.out), so (a) cannot be right for small halos. The three ways are all printed. New boxes for it: 25 and 50 Mpc, 128^3, two seeds.
12. Masses 1e10 and 1e15 were added to the lone halos: the count needs them at its ends.
13. run_mesh3.sh and run_mesh4.sh are the planned runs in another order, so that the 256^3 gas box comes early.
14. The controls were run again after point 10's change; control_exits.txt and mesh_control*.out are from that run.
15. sigma 0.03 and 0.02 were run again on 128^3 with two seeds (run_mesh5.sh), after 64^3 had shown both inside the growth and gas lines. Information only: sigma is not re-tuned, 0.05 decides.
