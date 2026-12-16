#!/bin/sh
# ANOTHER_KAPPA reproduction: python checks (normal + MUTATE), library build, axioms, sorry check.
# Information only; adopts nothing; changes no gate word; kappa = 1/2 FITTED; footings never pooled.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
LEAN="$ROOT/fable_independent_2026/lean_2026"

cd "$HERE" || exit 2
echo "== python checks (normal, expected exit 0) =="
python3 kappa3_checks.py > kappa3_checks.out 2>&1
echo "normal exit=$?"
echo "== python checks (MUTATE, expected exit 1: C6b fails as declared) =="
KAPPA3_MUTATE=1 python3 kappa3_checks.py > kappa3_checks_MUTATE.out 2>&1
echo "mutate exit=$?"
echo "== follow-up: P-G uniformity + P-ME (normal, expected exit 0) =="
python3 kappa4_pg_uniformity.py > kappa4_pg_uniformity.out 2>&1
echo "followup normal exit=$?"
echo "== follow-up MUTATE (expected exit 1: W1 flips as declared) =="
KAPPA4_MUTATE=1 python3 kappa4_pg_uniformity.py > kappa4_pg_uniformity_MUTATE.out 2>&1
echo "followup mutate exit=$?"

cd "$LEAN" || exit 2
echo "== lake build AnotherKappa =="
lake build AnotherKappa
echo "build exit=$?"
echo "== #print axioms (installed copy) =="
lake env lean AnotherKappa.lean > "$HERE/AnotherKappa_axioms.out" 2>&1
echo "axioms exit=$?"
echo "== lake build AnotherKappaFollowup =="
lake build AnotherKappaFollowup
echo "followup build exit=$?"
lake env lean AnotherKappaFollowup.lean > "$HERE/AnotherKappaFollowup_axioms.out" 2>&1
echo "followup axioms exit=$?"
echo "== sorryAx count in axioms capture =="
grep -c "sorryAx" "$HERE/AnotherKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/AnotherKappaFollowup_axioms.out" || true
echo "== axiom lines =="
grep "depends on axioms" "$HERE/AnotherKappa_axioms.out" || true
grep "depends on axioms" "$HERE/AnotherKappaFollowup_axioms.out" || true
