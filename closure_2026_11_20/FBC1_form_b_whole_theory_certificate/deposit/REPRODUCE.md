# Compiling FBC1 outside the repository

kappa = 1/2 FITTED; not theory closed. Adopts nothing.

The outputs in this archive were made inside the repository's own Lake project (`fable_independent_2026/lean_2026`).
To repeat them elsewhere:

1. Install elan. Make a Lake project whose `lean-toolchain` reads `leanprover/lean4:v4.34.0-rc2` and whose
   `lakefile.toml` requires Mathlib at tag `v4.34.0-rc2` (commit 85e3a25e006c35636f0e53b0e9296caca2685bc0):

       [[require]]
       name = "mathlib"
       scope = "leanprover-community"
       rev = "v4.34.0-rc2"

2. Run `lake exe cache get` (prebuilt Mathlib files). Then, from the project folder:

       lake env lean path/to/FBC1.lean            # expect no output, exit 0
       lake env lean path/to/FBC1_MUTATE.lean     # expect errors only inside mutants, exit 1
       lake env lean path/to/FBC1_AXIOMS.lean     # expect one line per declaration, exit 0

3. `python3 fbc1_build.py` regenerates the twin and the axiom listing from `FBC1.lean`.
   `python3 fbc1_audit.py` checks the stored outputs; `python3 fbc1_audit.py --mutate` is its self-test.
   `run_compile.sh` and `recompile_existing.sh` assume the repository's layout.

The 89 files named in `existing_certificates.txt` are not in this archive. They are in the repository's working tree.
Nine of them (QSG1 to QSG4, SLR2a, SLR2b, AMW1, GCR1, IMF1) are also in the supplement of DOI 10.5281/zenodo.24405672.

A theorem here says that a conclusion follows from stated premises. It does not say that nature obeys the premises.
