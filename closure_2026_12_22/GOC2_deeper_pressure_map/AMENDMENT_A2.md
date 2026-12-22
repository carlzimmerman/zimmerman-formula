# GOC2 amendment A2, written after the word was read. It changes no word.

**Read so far** (`goc2.out`): s_out 0.557 +- 0.095, X-ray gas inside 0.423, S +0.134 +- 0.095 (1.4 sigma): SHORT OUTSIDE TOO [FRAGILE], against my guess. The heavy clusters' signal is the same on both telescopes' maps, 0.971 +- 0.022 (`goc2_act.out`). The blind program has not reported yet.

**Question.** GOC1 read 0.76 +- 0.08 on the ACT map with a fit chosen after the fact; this map reads 0.56 +- 0.10, 1.6 sigma lower. Sample, filter, ring weights and map all differ. Which one moved the number, and what do both telescopes say together with one and the same method?

**What will be run**, nothing else changed, on the ACT map already on disk (no download):
1. The same filter (m 230 to 290), ring edges, gas shells, neighbours' term, resamplings, and ring weights from empty places (4 per cluster, same size, declination within 3 degrees, any right ascension). Beam 1.6 arcmin and 0.5 arcmin pixels in the model pictures. Clusters: GOC1's selection (Dec -61 to +3) with its border cut, 90 arcmin from blank areas.
2. Printed: (a) clusters that are in both samples, on each map: s_out and the difference; (b) ACT clusters that are not in the SPT sample; (c) **both telescopes together: the SPT sample and (b), which share no cluster, joined by inverse variance**, with S, RR and, for information, what the frozen rule would say; (d) GOC1's own stacks without the filter, refitted with ring weights from its empty places.
3. Empty places on the ACT map must give nothing within 3 sigma, and the clusters in both samples must agree within 2 sigma, or (c) is not quoted.

**Not blind.** The ACT stacks of these clusters were seen in GOC1, without this filter and with other weights.
**My guess:** (b) 0.68 +- 0.08, joint 0.63 +- 0.06.
