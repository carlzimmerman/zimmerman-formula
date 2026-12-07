# MWH1: one halo-free Milky Way stellar census, graded

**Question.** FTG2 found the footings LEVEL, and named a halo-free Milky Way census as the thing that would decide it.
Built as far as the published record allows, with no halo fit anywhere in its chain, does such a census settle the footing?

**Answer: BRACKETS THE FLIP.**
- The local column is settled: 33.06 ± 2.10 Msun/pc² (McKee + Lian-Gaia).
- The inner Galaxy is not. The two halo-free bulge masses are 4.1σ apart: Lian 0.70e10, Valenti 2.0e10.
- So the census is 2.69–4.70e10.
- G12 FAILS on Lian's bulge on both footings. On Valenti's, it PASSES alt and is on the knife edge for canonical.
- The direct a0 is nearer alt at every corner (1.05–1.38e-10).
- See `RESULT.md`. Adopts nothing.

**Order.**
1. `PROVENANCE.md`: Stage 1 audit, every component labelled, quoting its source.
2. `MWH1_CRITERIA.md`: frozen, committed alone (local 7f1de02be1 / origin 90c978ef7c).
3. `RESULT.md`.

**Reproduce** (about 10 minutes, 3 processes):

```
cd run
python3 -B mwh1_census.py      # the frozen slot rule -> mwh1_inputs.json
./run_all.sh                   # tab + G12 / KDR4 / FTG1(iii) per tag
python3 -B mwh1_grade.py       # controls, words, Lean files
lean ../MWH1.lean              # exit 0
lean ../MWH1_MUTATE.lean       # exit 1
```

**Reuses, read-only:**
- MWC1's density hook (`MWC1_milky_way_census_bracket/run/mwc1_common.py`);
- MWS1's `mws1_tab.py` / `mws1_rows.py`;
- CFG553, CFG532, MWB1, LFL1, KAP1 (KDR4), FTG1.

kappa = 1/2 and 5.41 FITTED. Footings never pooled.
