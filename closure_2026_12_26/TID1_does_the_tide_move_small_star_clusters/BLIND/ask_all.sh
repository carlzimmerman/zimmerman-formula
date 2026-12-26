cd "$(dirname "$0")" || exit 1
printf '%s\n' "all 0 4" "all 1 4" "all 2 4" "all 3 4" | xargs -P 4 -L 1 nice -n 8 python3 -B -W ignore ask.py
bash skies.sh
nice -n 8 python3 -B -W ignore knownread.py > OUT_known.txt
echo done
