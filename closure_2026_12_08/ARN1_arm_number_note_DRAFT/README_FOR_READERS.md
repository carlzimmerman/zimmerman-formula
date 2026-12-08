# ARN1: Can spiral-arm counts tell a MOND-type acceleration law from a dark halo?

This archive holds everything behind the note: the three lanes' frozen criteria, scripts, graded and mutant outputs,
Lean certificates, the public data tables used (SPARC is read from its public release; S4G arm classes, Savchenko+2020,
Leroy+2021 and Lang+2020 tables as downloaded from VizieR), the facts the note quotes with their source paths, and the
build and audit scripts.

- ARM1_lane/: SPARC mass models against S4G arm classes. Word UNPOWERED.
- ARM2_lane/: counted arms (Savchenko+2020) with inputs from photometry. Word NOT EVALUABLE.
- ARM3_lane/: power forecast on PHANGS galaxies with measured CO rotation curves. Words NOT EVALUABLE (both samples).
- ARN1_sources.py reads every number from the lanes' JSON at one git commit; ARN1_build.py builds the note and this
  archive reproducibly; ARN1_audit.py checks facts, macros, typed numbers, build and hygiene.

AI-assisted research programme; not peer reviewed. Each lane's criteria were committed before its numbers. Footings
never pooled. The law's a0 normalisation carries a fitted constant in the wider record. This note adopts nothing.
