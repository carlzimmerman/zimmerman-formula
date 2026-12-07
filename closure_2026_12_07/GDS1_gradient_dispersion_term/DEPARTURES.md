# GDS1 departures (after the criteria commit e6b3a252a2)

**D1 (code defect, found in the first graded run; no criterion, line or input changed).** S2c's test (i), "the added
term has no time derivative", was coded as `all(not d.has(t) ...)`. `sigma(t, z)` always contains the symbol t, so the
test read False and the first run printed S2c GHOST. Fixed to test the derivative variables
(`any(t in d.variables for d in L_gds.atoms(sp.Derivative))`). The first run's output is kept unedited as
`gds1_symbolic_run1_defect.out`. Every other line of the first run is identical to the scored run, and the stage-2
word (FAILS, at S2d) is the same in both runs.
