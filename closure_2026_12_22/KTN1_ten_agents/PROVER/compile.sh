#!/bin/bash
# compile.sh NAME: compiles NAME.lean with the pinned Mathlib under the shared lock; output NAME.txt, paths relative to the repository
cd "$(dirname "$0")/../../.." || exit 9
D=closure_2026_12_22/KTN1_ten_agents/PROVER
until mkdir closure_2026_12_22/KTN1_ten_agents/board/.lean_lock 2>/dev/null; do sleep 5; done
trap 'rmdir closure_2026_12_22/KTN1_ten_agents/board/.lean_lock' EXIT
( cd fable_independent_2026/lean_2026 && nice -n 19 lake env lean -j1 "../../$D/$1.lean"; echo "exit $?" ) 2>&1 | sed -e "s#$(pwd)/##g" -e 's#\.\./\.\./##g' > "$D/$1.txt"
tail -1 "$D/$1.txt"
