cd "$(dirname "$0")" || exit 1
printf '%s\n' "size+" "size-" "mass+" "mass-" "draw2" "nospin" "corot" "slow" "fast" "allstars" "shallow" | awk '{print $1" 0 1"}' | xargs -P 4 -L 1 nice -n 8 python3 -B -W ignore ask.py
echo done
