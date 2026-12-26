cd "$(dirname "$0")" || exit 1
printf '%s\n' "tide 1" "tide 2" "tide 3" "tide 4" "round 1" "round 2" "round 3" "law 1" "law 2" "law 3" "stray 1" "stray 2" | xargs -P 4 -L 1 nice -n 8 python3 -B -W ignore known.py
