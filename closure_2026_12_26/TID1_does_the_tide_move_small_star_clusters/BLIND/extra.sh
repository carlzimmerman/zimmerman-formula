cd "$(dirname "$0")" || exit 1
while kill -0 38480 2>/dev/null; do sleep 5; done
nice -n 8 python3 -B -W ignore nb.py lib1 96 126 1
