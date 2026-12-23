# HEQ3 departures

**D1.** In `heq3_zone.py` the first run failed its own check of the end pull and one setting did not settle: the net was too coarse at the edge. The net was refined and the push is now compared with the exact value at the same place, not at the end. The eigenvalues did not move (0.02752 before and after at beta 7.8e-4).

**D2.** The Q3 program softens the ordinary matter at 1.0 r_M (Q1: 0.3), so that the coarse nets carry the centre. A first run had a wrong density at the very centre and ran away; it gave no numbers that are used.

**D3.** Q3's distances are given for the smooth step at each net, not for a perfectly sharp one.

**D4.** Added beside the frozen list: `twin_stiff_zero_moves`, `bent_waves_grow` (Lean) and the energy argument on why the edge does not run away, after a question from lane FCP1.

**D5.** The frozen check on a point charge with the cost going to zero had been left out. The second reader noticed; it was run after the words were known (`heq3_point.py`): it passes, end radius within 0.1 per cent.

**D6.** Q3's word was read from the finest net. On the coarsest net alone it would have been SMOOTH.
