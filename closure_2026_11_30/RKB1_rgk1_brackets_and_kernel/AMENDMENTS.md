# RKB1 AMENDMENTS

CRITERIA.md (sha256 e13551073c..., commit 945e52edbc) is never edited. Each amendment is dated and says what had been seen.

## A1 (2026-11-30, numerical, before any number of this lane): rung L3's node spacing

RGK1's `node_tables` takes every neighbour node from XJ1's lens grid (log M by 0.05, z by 0.05) and asserts it lies on it.
Rung L3's log M step 0.125 (CRITERIA section 2) does not lie on that grid. L3 uses log M step 0.10 and z step 0.1 instead
(61 x 9 nodes). Written before any KA-N, neighbour sum, fit or gate number of this lane existed (only the layout known
answers of the share layouts, KA-L1 / KA-L2 / KA-L2X, and twin T3's failure had been printed).

## A2 (2026-11-30, numerical, before any number): twin T3's construction

CRITERIA section 6 describes T3 as "built without clearing SRH1's halo() cache (so PD1's share is kept)". Whether a stale
cache keeps PD1's share at every node depends on which nodes the prefix happened to cache, so T3 is built with the share
switch not applied at all (PD1's share kept everywhere) and the file labelled X_b; KA-L2X must fail on it. This is what the
criteria meant by "PD1's share is kept". It ran before this amendment was written: KA-L2X 1.1e-1 -> FAIL (it bites).

## A3 (2026-11-30, numerical, after KA-N numbers of L0 and L1 canonical, before any graded number of this lane): skip L2, go to L3

Seen when writing this: KA-N on canonical, frozen line, 300 configurations: L0 (240 x 321) 62 outside, max deviation
6.01e-3 of max (RGK1's value reproduced: twin T1 fails as required); RGK1's A1 run (480 x 641) 61 outside, 6.0e-3; L1
(960 x 1281) 60 outside, 6.00e-3. Sixteen times the table cells moved the largest deviation by nothing, so the table size is
not what fails the line; the off-node (log M, z) interpolation is the remaining suspect (RGK1's A1 diagnostic found the
at-node error falling with table size). L2 (1920 x 2561) would cost about 10 h of CPU for KA-N alone and is expected, from
these numbers, to read the same; it is not built, and is reported as NOT BUILT (cost; L0 -> L1 showed no change). L3 (finer
nodes, A1's spacing) is built next. Its KA-N stage runs the two footings as two processes (`--foot`), which changes nothing
in what is computed. L1's alt KA-N is let finish and reported. No neighbour sum, fit or gate number of this lane exists.

## A4 (2026-11-30, POST HOC, after the canonical B1 / B2 numbers were printed): KA-B4 under B2 is not a valid known answer

The run printed, in one block, the canonical B1 and B2 readings and the check "KA-B4 law planted everywhere returns R = 1 under
B2 closure zero: FAIL (max |R - 1| 0.24)". The frozen KA-B4 plants every base column at amplitude 1, which includes the
neighbours' far band; KO2's B2 design leaves that column out, so the planted law is outside the design's span and R = 1 is
not expected. The check was mis-specified in CRITERIA section 5, not failed by the code. **By the frozen rule, row 12's B2
reading is NO VERDICT on both footings** and is reported so first.

The valid version (KA-B4'): plant the law without the neighbours' far band, v = N T 1 (T the B2 design). The weighted least
squares solution is then a = (T'NT)^-1 T'N T 1 = 1 exactly, so R = 1 is an identity of the solver given KA-B2d (the B2 data fit
reproduces ko2.json to 0.0, which checks the B2 design and normal matrix). The B2 words printed beside NO VERDICT are graded
under KA-B4' and are POST HOC. KA-B4 under B1 is valid (the law is in B1's span) and passed.

## A5 (2026-11-30, the ladder's outcome, recorded before any graded row-13 number of this lane)

KA-N at the frozen line (1e-3 |direct| + 1e-4 max|direct|), 300 configurations:

| rung | canonical | alt |
|---|---|---|
| L0 (240 x 321, twin T1) | 62 outside, max 6.01e-3 of max: FAIL | 54 outside, 3.91e-3: FAIL |
| L1 (960 x 1281) | 60 outside, 6.00e-3: FAIL | 49 outside, 3.89e-3: FAIL |
| L2 (1920 x 2561) | NOT BUILT (A3) | NOT BUILT |
| L3 (960 x 1281, nodes 0.10 dex / 0.1 in z, 549 nodes) | 6 outside, 1.31e-3: FAIL | stopped (not needed: K* needs both footings) |

Every rung passes KO2's line (0 outside). Finer nodes cut the error by a factor 4.6 and table size did not move it, so the
residual is the (log M, z) interpolation of the neighbour kernel. **No rung passes on both footings: (d) reads NO PASSING
KERNEL IN THE LADDER, and no re-grade is printed for (d).** L3 alt was stopped once L3 canonical had failed (it cannot change
the word; it would cost about 1 h and 12 GB). By CRITERIA section 2, (a) and (b) now run on the A1 kernel (480 x 641,
RGK1's nodes), graded at KO2's line, each word marked "(A1 kernel, KO2's line)", with KA-A1 on alt.
