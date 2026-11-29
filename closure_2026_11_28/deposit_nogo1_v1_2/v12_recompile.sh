#!/bin/bash
# the lead's recompile of the twelve Lean files of version 1.2, one at a time, into scratch; compare with the stored logs
S="$1"; R="$2"; cd "$R/fable_independent_2026/lean_2026" || exit 9
for pair in FLH1_field_law_cold_part_not_gathering:FLH1 OUT1_outlet_in_the_action:OUT1 CKC1_count_key_carrier:CKC1 TCM1_tensor_cone_matched:TCM1 AEK1_aether_kinetic_law_frame:AEK1 JCL1_joint_closure_statement:JCL1; do
  L=${pair%%:*}; N=${pair##*:}
  for f in $N ${N}_MUTATE; do
    lake env lean ../../closure_2026_11_28/$L/$f.lean > "$S/relean/$f.txt" 2>&1; echo "exit $?" >> "$S/relean/$f.txt"
    sed -i '' "s|$R/||g; s|$HOME|<home>|g" "$S/relean/$f.txt"
  done
  cmp -s "$S/relean/$N.txt" "$R/closure_2026_11_28/$L/compile.txt" && a=SAME || a=DIFFERENT
  cmp -s "$S/relean/${N}_MUTATE.txt" "$R/closure_2026_11_28/$L/compile_MUTATE.txt" && b=SAME || b=DIFFERENT
  echo "$N: main $(tail -1 $S/relean/$N.txt), log $a; twin $(tail -1 $S/relean/${N}_MUTATE.txt), log $b"
done
echo "RECOMPILE DONE"
