# TID4, added on 2026-12-27: the second program for the drift (TID1/BLIND) leaves the part 2(A^2-B^2) of the squeeze out (3.25 stretches instead of 3.36).
# Put in, everything the drift is read from is computed again: 126 made-up clusters, what they ask of each real one, the reading. One line of one file changes; the files of TID1 stay as they were read.
# The copy lies beside the repository's own data folder: <copy>/closure_2026_12_26/TID1_.../BLIND (programs) and <copy>/_external_data/tid1_blind (cl.pkl, st_places.pkl, real.npz, nb.dylib as they are; the made-up clusters new).
# usage: bash second_drift.sh <repository> <copy>
R="$1"; C="$2"; B=closure_2026_12_26/TID1_does_the_tide_move_small_star_clusters/BLIND
mkdir -p "$C/$B" "$C/_external_data/tid1_blind" && cp "$R/$B"/*.py "$C/$B/" || exit 1
for f in cl.pkl st_places.pkl real.npz nb.dylib; do [ -e "$C/_external_data/tid1_blind/$f" ] || ln -s "$R/_external_data/tid1_blind/$f" "$C/_external_data/tid1_blind/$f"; done
cd "$C/$B" || exit 1
python3 -B - <<'PY' || exit 1
old = "NU2 = 4 * np.pi * G * 0.1 * 1e6 / K2\n"; new = "NU2 = (4 * np.pi * G * 0.1 * 1e6 + 2 * (A * A - Bo * Bo)) / K2\n"; t = open("nb.py").read(); assert t.count(old) == 1; open("nb.py", "w").write(t.replace(old, new))
PY
P="nice -n 12 python3 -B -W ignore"; $P -c "import nb; print('squeeze over stretch', nb.NU2)"
for k in 0 1 2 3 4 5; do $P nb.py lib1 $k 126 6 > "log_$k.txt" & done; wait
$P -c "from core import *; L = Lib('lib1'); print('moments of made-up clusters', len(L.S))"          # one process writes the store the others read
for k in 0 1 2 3; do $P ask.py all $k 4 & done; wait
printf '%s\n' size+ size- mass+ mass- draw2 nospin corot slow fast allstars shallow | xargs -P 5 -I{} $P ask.py {} 0 1
$P read.py > read.out && tail -45 read.out
