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
echo "== K9 exact nonlinear J_x one-point law (normal, expected exit 0) =="
python3 kappa9_full_jx.py > kappa9_full_jx.out 2>&1
echo "K9 normal exit=$?"
echo "== K9 MUTATE (quartic-truncated wrong-sign cubic; expected exit 1: J1/J2 fail as declared) =="
KAPPA9_MUTATE=1 python3 kappa9_full_jx.py > kappa9_full_jx_MUTATE.out 2>&1
echo "K9 mutate exit=$?"
echo "== K10 tail dominance (normal, expected exit 0) =="
python3 kappa10_tail.py > kappa10_tail.out 2>&1
echo "K10 normal exit=$?"
echo "== K10 MUTATE (V_ex replaced by T4; expected exit 1: T1/T3 fail as declared) =="
KAPPA10_MUTATE=1 python3 kappa10_tail.py > kappa10_tail_MUTATE.out 2>&1
echo "K10 mutate exit=$?"
echo "== K11 falsifier ladder (normal, expected exit 0) =="
python3 kappa11_forecast.py > kappa11_forecast.out 2>&1
echo "K11 normal exit=$?"
echo "== K11 MUTATE (1-sigma thresholds; expected exit 1: P2/P4 fail as declared) =="
KAPPA11_MUTATE=1 python3 kappa11_forecast.py > kappa11_forecast_MUTATE.out 2>&1
echo "K11 mutate exit=$?"
echo "== K12 temperature asymptotics (normal, expected exit 0) =="
python3 kappa12_temperature.py > kappa12_temperature.out 2>&1
echo "K12 normal exit=$?"
echo "== K12 MUTATE (cubic term omitted; expected exit 1: C2/C3/C4/C5 fail as declared) =="
KAPPA12_MUTATE=1 python3 kappa12_temperature.py > kappa12_temperature_MUTATE.out 2>&1
echo "K12 mutate exit=$?"
echo "== K13 counterterm budget (normal, expected exit 0) =="
python3 kappa13_counterterm.py > kappa13_counterterm.out 2>&1
echo "K13 normal exit=$?"
echo "== K13 MUTATE (delta -> -delta; expected exit 1: U1/U2/U5 fail as declared) =="
KAPPA13_MUTATE=1 python3 kappa13_counterterm.py > kappa13_counterterm_MUTATE.out 2>&1
echo "K13 mutate exit=$?"
echo "== K14 logic audit (normal, expected exit 0) =="
python3 kappa14_logic_audit.py > kappa14_logic_audit.out 2>&1
echo "K14 normal exit=$?"
echo "== K14 MUTATE (TVP-1 relabelled derived; expected exit 1: L2/L4/L5 fail) =="
KAPPA14_MUTATE=1 python3 kappa14_logic_audit.py > kappa14_logic_audit_MUTATE.out 2>&1
echo "K14 mutate exit=$?"
echo "== K15 ladder Lean closure (normal, expected exit 0) =="
python3 kappa15_ladder_lean.py > kappa15_ladder_lean.out 2>&1
echo "K15 normal exit=$?"
echo "== K15 MUTATE (d4 phantom mapping; expected exit 1: V2/V5 fail) =="
KAPPA15_MUTATE=1 python3 kappa15_ladder_lean.py > kappa15_ladder_lean_MUTATE.out 2>&1
echo "K15 mutate exit=$?"
echo "== K16 scalar-gradient realization (normal, expected exit 0) =="
python3 kappa16_scalar_gradient.py > kappa16_scalar_gradient.out 2>&1
echo "K16 normal exit=$?"
echo "== K16 MUTATE (anisotropic kernel; expected exit 1: W1/W2/W6 fail) =="
KAPPA16_MUTATE=1 python3 kappa16_scalar_gradient.py > kappa16_scalar_gradient_MUTATE.out 2>&1
echo "K16 mutate exit=$?"
echo "== K17 full J_x moment integrals (normal, expected exit 0) =="
python3 kappa17_full_jx_moments.py > kappa17_full_jx_moments.out 2>&1
echo "K17 normal exit=$?"
echo "== K17 MUTATE ((1+y)^3 -> (1+y)^2; expected exit 1: S1-S4/S6 fail) =="
KAPPA17_MUTATE=1 python3 kappa17_full_jx_moments.py > kappa17_full_jx_moments_MUTATE.out 2>&1
echo "K17 mutate exit=$?"
echo "== K18 two-routes equivalence (normal, expected exit 0) =="
python3 kappa18_two_routes.py > kappa18_two_routes.out 2>&1
echo "K18 normal exit=$?"
echo "== K18 MUTATE (thermal 2*pi -> 4*pi; expected exit 1: S1/S3/S4/S6 fail) =="
KAPPA18_MUTATE=1 python3 kappa18_two_routes.py > kappa18_two_routes_MUTATE.out 2>&1
echo "K18 mutate exit=$?"
echo "== K20 whole numbers of any size (normal, expected exit 0) =="
python3 kappa20_unique.py > kappa20_unique.out 2>&1
echo "K20 normal exit=$?"
echo "== K20 MUTATE (third moment for the second; expected exit 1: Q1/Q3/Q4 fail) =="
KAPPA20_MUTATE=1 python3 kappa20_unique.py > kappa20_unique_MUTATE.out 2>&1
echo "K20 mutate exit=$?"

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
echo "== lake build TVPTKappa =="
lake build TVPTKappa
echo "K8b build exit=$?"
lake env lean TVPTKappa.lean > "$HERE/TVPTKappa_axioms.out" 2>&1
echo "K8b axioms exit=$?"
echo "== lake build FullJxKappa =="
lake build FullJxKappa
echo "K9 build exit=$?"
lake env lean FullJxKappa.lean > "$HERE/FullJxKappa_axioms.out" 2>&1
echo "K9 axioms exit=$?"
echo "== lake build TemperatureKappa =="
lake build TemperatureKappa
echo "K12 build exit=$?"
lake env lean TemperatureKappa.lean > "$HERE/TemperatureKappa_axioms.out" 2>&1
echo "K12 axioms exit=$?"
echo "== lake build TVPCompletion =="
lake build TVPCompletion
echo "K14 build exit=$?"
lake env lean TVPCompletion.lean > "$HERE/TVPCompletion_axioms.out" 2>&1
echo "K14 axioms exit=$?"
echo "== lake build LadderKappa =="
lake build LadderKappa
echo "K15 build exit=$?"
lake env lean LadderKappa.lean > "$HERE/LadderKappa_axioms.out" 2>&1
echo "K15 axioms exit=$?"
echo "== lake build ScalarGradientKappa =="
lake build ScalarGradientKappa
echo "K16 build exit=$?"
lake env lean ScalarGradientKappa.lean > "$HERE/ScalarGradientKappa_axioms.out" 2>&1
echo "K16 axioms exit=$?"
echo "== lake build FullJxMomentsKappa =="
lake build FullJxMomentsKappa
echo "K17 build exit=$?"
lake env lean FullJxMomentsKappa.lean > "$HERE/FullJxMomentsKappa_axioms.out" 2>&1
echo "K17 axioms exit=$?"
echo "== lake build TwoRoutesKappa =="
lake build TwoRoutesKappa
echo "K18 build exit=$?"
lake env lean TwoRoutesKappa.lean > "$HERE/TwoRoutesKappa_axioms.out" 2>&1
echo "K18 axioms exit=$?"
echo "== lake build UniqueKappa =="
lake build UniqueKappa
echo "K20 build exit=$?"
lake env lean UniqueKappa.lean > "$HERE/UniqueKappa_axioms.out" 2>&1
echo "K20 axioms exit=$?"
echo "== sorryAx count in axioms capture =="
grep -c "sorryAx" "$HERE/AnotherKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/AnotherKappaFollowup_axioms.out" || true
grep -c "sorryAx" "$HERE/ThermalKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/ClosureKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/DictionaryKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/RobustKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/TVPTKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/FullJxKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/TemperatureKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/TVPCompletion_axioms.out" || true
grep -c "sorryAx" "$HERE/LadderKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/ScalarGradientKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/FullJxMomentsKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/TwoRoutesKappa_axioms.out" || true
grep -c "sorryAx" "$HERE/UniqueKappa_axioms.out" || true
echo "== axiom lines =="
grep "depends on axioms" "$HERE/AnotherKappa_axioms.out" || true
grep "depends on axioms" "$HERE/AnotherKappaFollowup_axioms.out" || true
grep "depends on axioms" "$HERE/ThermalKappa_axioms.out" || true
grep "depends on axioms" "$HERE/ClosureKappa_axioms.out" || true
grep "depends on axioms" "$HERE/DictionaryKappa_axioms.out" || true
grep "depends on axioms" "$HERE/RobustKappa_axioms.out" || true
grep "depends on axioms" "$HERE/TVPTKappa_axioms.out" || true
grep "depends on axioms" "$HERE/FullJxKappa_axioms.out" || true
grep "depends on axioms" "$HERE/TemperatureKappa_axioms.out" || true
grep "depends on axioms" "$HERE/TVPCompletion_axioms.out" || true
grep "depends on axioms" "$HERE/LadderKappa_axioms.out" || true
grep "depends on axioms" "$HERE/ScalarGradientKappa_axioms.out" || true
grep "depends on axioms" "$HERE/FullJxMomentsKappa_axioms.out" || true
grep "depends on axioms" "$HERE/TwoRoutesKappa_axioms.out" || true
grep "depends on axioms" "$HERE/UniqueKappa_axioms.out" || true
