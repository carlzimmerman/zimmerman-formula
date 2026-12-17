#!/bin/sh
# ANOTHER_KAPPA reproduction: python checks (normal + MUTATE), library build, axioms, sorry check.
# Information only; K6 adopts nothing and changes no v3s gate word; K7 records the owner's adoption of the TVP completion: TVP COMPLETION kappa = 1/2 DERIVED; frozen v3s kappa = 1/2 FITTED unchanged; footings never pooled.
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
echo "== K5 thermal-vector derivation (normal, expected exit 0) =="
python3 kappa5_thermal_derivation.py > kappa5_thermal_derivation.out 2>&1
echo "K5 normal exit=$?"
echo "== K5 MUTATE (d=2, expected exit 1: V4 landing fails as declared) =="
KAPPA5_MUTATE=1 python3 kappa5_thermal_derivation.py > kappa5_thermal_derivation_MUTATE.out 2>&1
echo "K5 mutate exit=$?"
echo "== K6 closure classification (normal, expected exit 0) =="
python3 kappa6_closure.py > kappa6_closure.out 2>&1
echo "K6 normal exit=$?"
echo "== K6 MUTATE (d=2,p=4 + rms-time, expected exit 1) =="
KAPPA6_MUTATE=1 python3 kappa6_closure.py > kappa6_closure_MUTATE.out 2>&1
echo "K6 mutate exit=$?"
echo "== K7 TVP dictionary derivation (normal, expected exit 0) =="
python3 kappa7_dictionary.py > kappa7_dictionary.out 2>&1
echo "K7 normal exit=$?"
echo "== K7 MUTATE (degrees (2,1), rms-as-thermal; expected exit 1: D2/D3 fail as declared) =="
KAPPA7_MUTATE=1 python3 kappa7_dictionary.py > kappa7_dictionary_MUTATE.out 2>&1
echo "K7 mutate exit=$?"
echo "== K8 robustness audit (normal, expected exit 0) =="
python3 kappa8_robustness.py > kappa8_robustness.out 2>&1
echo "K8 normal exit=$?"
echo "== K8 MUTATE (alpha=2, p=4; expected exit 1: R2/R6 fail as declared) =="
KAPPA8_MUTATE=1 python3 kappa8_robustness.py > kappa8_robustness_MUTATE.out 2>&1
echo "K8 mutate exit=$?"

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
echo "== lake build ThermalKappa =="
lake build ThermalKappa
echo "K5 build exit=$?"
lake env lean ThermalKappa.lean > "$HERE/ThermalKappa_axioms.out" 2>&1
echo "K5 axioms exit=$?"
echo "== lake build ClosureKappa =="
lake build ClosureKappa
echo "K6 build exit=$?"
lake env lean ClosureKappa.lean > "$HERE/ClosureKappa_axioms.out" 2>&1
echo "K6 axioms exit=$?"
echo "== lake build DictionaryKappa =="
lake build DictionaryKappa
echo "K7 build exit=$?"
lake env lean DictionaryKappa.lean > "$HERE/DictionaryKappa_axioms.out" 2>&1
echo "K7 axioms exit=$?"
echo "== lake build RobustKappa =="
lake build RobustKappa
echo "K8 build exit=$?"
lake env lean RobustKappa.lean > "$HERE/RobustKappa_axioms.out" 2>&1
echo "K8 axioms exit=$?"
echo "== sorryAx count in axioms capture =="
grep -c "sorryAx" "$HERE/AnotherKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/AnotherKappaFollowup_axioms.out" || true
grep -c "sorryAx" "$HERE/ThermalKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/ClosureKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/DictionaryKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/RobustKappa_axioms.out" || true
echo "== axiom lines =="
grep "depends on axioms" "$HERE/AnotherKappa_axioms.out" || true
grep "depends on axioms" "$HERE/AnotherKappaFollowup_axioms.out" || true
grep "depends on axioms" "$HERE/ThermalKappa_axioms.out" || true
grep "depends on axioms" "$HERE/ClosureKappa_axioms.out" || true
grep "depends on axioms" "$HERE/DictionaryKappa_axioms.out" || true
grep "depends on axioms" "$HERE/RobustKappa_axioms.out" || true
