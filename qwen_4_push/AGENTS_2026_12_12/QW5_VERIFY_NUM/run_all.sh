#!/usr/bin/env bash
# QW5_VERIFY_NUM run_all.sh — the exact re-run sequence used by this lane.
# The lane folder was copied byte-identically OUTSIDE the repository; the repository's
# read-only record directories were exposed at the scratch root so that each script's
# own HERE/../../.. resolution finds the same bytes. No lane file is edited.
#
# Usage (from anywhere):
#   bash run_all.sh "$HOME/.hermes/cache/scratch/qw5_verify_num/repo"
#
# The scratch root must contain:
#   qwen_4_push/AGENTS_2026_12_11/<LANE>/   byte-identical copies of the nine lane folders
#   astra_63_push, closure_2026_*, deepseek_push, real_research, ...  read-only symlinks
#     to the repository's directories (same commits)
# kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.

set -u
SC=${1:?scratch repo root}
L="$SC/qwen_4_push/AGENTS_2026_12_11"

# --- QW4_GRID_RATIONALS (C0, C2, C1, T1, T2; exit 0 iff run OK)
( cd "$L/QW4_GRID_RATIONALS" && ./run_lane.sh )

# --- QW4_FORMATION (stdout capture compared to qw4_formation.out)
( cd "$L/QW4_FORMATION" && python3 qw4_formation.py > qw4_formation.log 2>/dev/null )

# --- QW4_G0B_FLUX (declared exits 0,1,0,1,0,1,0)
( cd "$L/QW4_G0B_FLUX" && python3 g0bf_identity.py > run_identity.log 2>&1
  MUTATE=1 python3 g0bf_identity.py > run_identity_mut.log 2>&1
  python3 g0bf_cosmo.py > run_cosmo.log 2>&1
  MUTATE=1 python3 g0bf_cosmo.py > run_cosmo_mut.log 2>&1
  python3 g0bf_verify.py > run_verify.log 2>&1
  MUTATE=1 python3 g0bf_verify.py > run_verify_mut.log 2>&1
  python3 make_numbers.py > run_numbers.log 2>&1 )

# --- QW4_CARRIER_BUILD
( cd "$L/QW4_CARRIER_BUILD" && python3 scripts/qw4_build.py > carrier_build.log 2>&1
  python3 scripts/qw4_machinery_check.py > carrier_mach.log 2>&1 )

# --- QW4_A4_HUD_JOIN
( cd "$L/QW4_A4_HUD_JOIN" && python3 -I -B join_qw4_a4.py > a4_main.log 2>&1
  python3 -I -B join_qw4_a4.py --mutate > a4_mut.log 2>&1 )

# --- QW4_LENSING_HALF
( cd "$L/QW4_LENSING_HALF" && python3 qw4_lensing_sym.py > qw4_lensing_sym.log 2>&1
  python3 qw4_lensing_num.py > qw4_lensing_num.log 2>&1
  python3 qw4_lensing_MUTATE.py > qw4_lensing_MUTATE.log 2>&1
  python3 qw4_lensing_merge.py > qw4_lensing_merge.log 2>&1 )

# --- QW4_BOLTZ (the --fast flag is REQUIRED to reproduce the committed captures: Nk=80/L=350)
( cd "$L/QW4_BOLTZ" && python3 qw4_boltz_einstein.py > einstein_derivation.log 2>&1
  python3 qw4_boltz_rhs.py --dump > rhs_dump.log 2>&1
  python3 qw4_boltz_recomb.py > recomb.log 2>&1
  python3 qw4_boltz_checks.py --fast > checks_fast.log 2>&1 )

# --- QW4_A1_CENTRES (numeric half only; the Lean build belongs to the Lean lane)
( cd "$L/QW4_A1_CENTRES" && python3 a1_numbers.py > a1_numbers.log 2>&1
  python3 a1_map.py > a1_map.log 2>&1
  python3 a1_assembly.py > a1_assembly.log 2>&1 )

# --- QW4_HCK1_JUNCTION
( cd "$L/QW4_HCK1_JUNCTION" && python3 qw4_counts.py > qw4_counts.log 2>&1
  python3 qw4_counts.py MUTATE > qw4_counts_MUTATE.log 2>&1
  python3 qw4_kl.py > qw4_kl.log 2>&1
  python3 qw4_mutate.py > qw4_mutate.log 2>&1
  python3 qw4_verify.py > qw4_verify.log 2>&1
  python3 qw4_assemble.py > qw4_assemble.log 2>&1 )

echo "QW5_VERIFY_NUM re-run sequence complete"
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
