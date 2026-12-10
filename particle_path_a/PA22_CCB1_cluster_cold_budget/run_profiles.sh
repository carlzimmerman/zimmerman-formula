#!/bin/bash
# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
# PA22 stage P: the eps family, one solve at a time, one thread.
cd "$(dirname "$0")"
for e in 1.0 0.6666666666666666 0.5 0.3333333333333333 0.25 0.16666666666666666; do
  t=$(python3 -c "print(f'{float(\"$e\"):.4f}')")
  [ -f cache/ss_eps$t.json ] && { echo "eps $e cached"; continue; }
  if python3 -c "import sys; sys.exit(0 if float('$e') < 0.4 else 1)"; then
    nice -n 15 python3 -I -B pa22_profiles.py $e 300 30000 10      # D6: small eps capped
  else
    nice -n 15 python3 -I -B pa22_profiles.py $e 1000 50000
  fi
done
echo ALLDONE
