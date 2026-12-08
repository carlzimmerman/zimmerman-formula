# TWS1 departure 1: the memory line of control KR is raised from 2 GB to 3.5 GB

Written 2026-12-08 at about 03:52 UTC (clock read first: 03:50) and committed alone, after stage 1's first full run
and before stage 2. Stage 2 has not been run. No chi2 of the STEP template against DR4's bins has been computed.

**What happened.** Stage 1's first full run passed every control except KR: one thread and niceness 15 held, but the
peak memory was 2.74 GB (2.6 to 2.96 GB over the builder's runs) against the criteria's 2 GB line. The run read
NOT READY for that reason alone.

**Why.** The criteria require ARA6's population block to be taken from its source text, not rewritten. That block
builds the registered estimator twice (one per footing), and each build runs the frozen pipeline's 100-draw
bootstrap per bin on the 1.5 million master (1.82 GB alone, measured by a read-only probe). The memory markers in
`tws1_stage1.out` show the peak is reached inside that block (0.09 GB before it, 2.3 to 2.5 GB after it), before
any code of this lane runs. My 2 GB line was copied from TWR1, which used a one-million master and never built the
estimators. It was a resource guess, not a property of the test.

**The departure.** KR's memory line reads 3.5 GB. Nothing else changes: the script's only edit is that number and
its message; the population block stays ARA6's own text; every other control, the templates, the power forecast and
the grader are untouched. Stage 1 is re-run in full with the new line, and its templates are compared with the
first run's (they must be identical).

**The alternative not taken:** building the two populations with the estimator's own frozen call and skipping its
bootstrap would keep the peak near 1 GB and give identical templates, but the population block would no longer be
ARA6's text verbatim. A resource line was the smaller thing to move.

Changes no gate word. Adopts nothing.
