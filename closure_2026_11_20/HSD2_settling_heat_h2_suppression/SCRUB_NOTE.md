# Scrub note (2026-11-20, lead, before the v1.2 deposit)

stageO.err and stageO_MUTATE.err each carried three numpy RuntimeWarning lines (divide by zero / overflow / invalid value in
matmul at QSG2 qsg2_lib.py:233, the spurious macOS Accelerate flags QSG2 already disclosed; outputs checked finite there).
The lines named the file by an absolute path. The path prefix up to the repository root was removed; nothing else changed. No
graded output, label or number is affected.

kappa = 1/2 FITTED; not theory closed. Adopts nothing.
