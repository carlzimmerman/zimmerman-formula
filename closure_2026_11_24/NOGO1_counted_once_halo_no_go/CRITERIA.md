# NOGO1 CRITERIA (assembly lane; written before THEOREM.md, NOGO1.lean, nogo1_check.py or NOTE_DRAFT.tex)

kappa = 1/2 FITTED; not theory closed. Adopts nothing. Scratch lane, untracked (commit freeze until Gaia DR4); nothing
committed or pushed; nothing downloaded; no existing file edited. Cold dark energy is a gravitating field component,
never a particle. Footings canonical a0 = 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled.

## What this lane is

An assembly, not a computation. It states one no-go theorem with its hypotheses explicit, from results already on the
record (NDT1, HRE1, HRE2, MDF1, RAD1, STP1, DSW1, SHK1-SHK4, PMX1, DEC1, TDK1, CPF1, MBS1, RRG1, GLC2, SLR1). It computes
no new physics number. Every number it quotes is read from a lane's own output file (.json, .out) or, where a lane
gives the number only in its RESULT.md or a sealed .md sheet, from that text.

## PASS for the assembly (all four must hold)

1. NUMBERS. nogo1_check.py re-reads the cited files and verifies every number THEOREM.md quotes, at the precision
   quoted (ranges compared after rounding to the quoted digits; a range must match both ends). It also checks each
   cited lane's FROZEN_CRITERIA.md sha256 against its FROZEN_SHA256.txt (and SLR1's sealed sheets against SEAL.md).
   PASS = every item PASS. One FAIL = the assembly FAILS until the quoted number is corrected to the file.
2. LEAN. NOGO1.lean (Mathlib only; imports no lane file) compiles with `lake env lean` from
   fable_independent_2026/lean_2026, exit 0, no `sorry`, and `#print axioms` for the main theorem lists only
   propext, Classical.choice and Quot.sound (or a subset).
3. TWIN. NOGO1_MUTATE.lean drops one hypothesis (the supply bound: allow demand <= supply) and claims the same
   conclusion; it must FAIL to compile (exit != 0). A twin that compiles = FAIL.
4. CHECK MUTATE. nogo1_check.py in MUTATE mode perturbs one quoted number and must report at least one FAIL.

## Words

- ASSEMBLED: 1-4 all PASS.
- NOT ASSEMBLED (<item>): any of 1-4 fails; the failing item is named.
- The theorem's statuses per hypothesis (certified in Lean / sympy-derived / numerical / post hoc / assumed) are copied
  from the source lanes; this lane does not upgrade any status. A frozen NOT EVALUABLE or NO VERDICT stays that.

## Scope fixed now

Newtonian order; spherical; single-stream static held state (v = 0) for the edge and slaving steps; point-mass
baryons; the record's supply X_s per kept baryon. Multi-stream (phase-mixed) held halos, non-spherical edges and
relativistic completions are outside the theorem and are listed as such.

NOTE_DRAFT.tex is a draft only: built with `tectonic -C` to check it compiles; never published by this lane.
