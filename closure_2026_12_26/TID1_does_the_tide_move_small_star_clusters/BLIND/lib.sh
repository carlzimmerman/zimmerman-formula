cd "$(dirname "$0")" || exit 1
nice -n 8 python3 -B -W ignore nb.py lib1 $1 96 3
nice -n 8 python3 -B -W ignore nb.py lib2 $1 45 3
nice -n 8 python3 -B -W ignore nb.py law $1 36 3
