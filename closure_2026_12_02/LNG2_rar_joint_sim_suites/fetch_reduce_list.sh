#!/bin/bash
# LNG2: fetch the six FIRE-2 m11 z = 0 snapshots one at a time, reduce, hash, delete (owner "m11 only", DEPARTURES D-LNG2-00).
# Usage: SIMS="m11q_res880" bash fetch_reduce_list.sh DOWNLOAD_DIR   (parallel second fetcher, same rules)
set -u
LANE="$(cd "$(dirname "$0")" && pwd)"; DL="$1"; B="https://users.flatironinstitute.org/~mgrudic/fire2_public_release/core"
LOG="$LANE/fire2_profiles/SOURCE_LOG.txt"; mkdir -p "$LANE/fire2_profiles" "$DL"
for S in ${SIMS}; do
  N="${S%%_*}"
  [ -f "$LANE/fire2_profiles/$N.npz" ] && [ -z "${REDO:-}" ] && { echo "$N done already"; continue; }
  FREE=$(df -g "$DL" | awk 'NR==2{print $4}'); if [ "$FREE" -lt 150 ]; then echo "STOP: free disk ${FREE} GB < 150"; exit 2; fi
  D="$DL/$N"; mkdir -p "$D/snap"  # partial files resume (curl -C -)
  curl -sfL --retry 3 -o "$D/params.txt" "$B/$S/gizmo_parameters.txt" || { echo "params fail $S"; continue; }
  if curl -sfL --max-time 60 "$B/$S/output/" | grep -q 'snapshot_600.hdf5'; then
    FILES="snapshot_600.hdf5"; SUB="output"
  else
    SUB="output/snapdir_600"; FILES=$(curl -sfL --max-time 60 "$B/$S/$SUB/" | grep -oE 'snapshot_600\.[0-9]+\.hdf5' | sort -u)
  fi
  for F in $FILES; do
    echo "$(date -u +%FT%TZ) fetching $S/$SUB/$F"
    ok=0; for t in $(seq 1 200); do curl -sfL -C - --limit-rate ${RATE:-350k} --speed-limit 20000 --speed-time 60 -o "$D/snap/$F" "$B/$S/$SUB/$F" && { ok=1; break; }; sleep 5; done
    [ "$ok" = 1 ] || { echo "fetch fail $F"; exit 3; }
    echo "$S/$SUB/$F $(stat -f %z "$D/snap/$F") bytes sha256 $(shasum -a 256 "$D/snap/$F" | cut -d' ' -f1)" >> "$LOG"
  done
  echo "$S/gizmo_parameters.txt sha256 $(shasum -a 256 "$D/params.txt" | cut -d' ' -f1)" >> "$LOG"
  if [ "$FILES" = "snapshot_600.hdf5" ]; then SP="$D/snap/snapshot_600.hdf5"; else SP="$D/snap"; fi
  curl -sfL --retry 5 -o "$D/host.hdf5" "$B/$S/track/host_coordinates.hdf5" || { echo "host fail $S"; exit 4; }
  echo "$S/track/host_coordinates.hdf5 sha256 $(shasum -a 256 "$D/host.hdf5" | cut -d' ' -f1)" >> "$LOG"
  rm -f "$LANE/fire2_profiles/$N.npz"
  python3 -I "$LANE/reduce_fire2.py" "$N" "$SP" "$D/params.txt" "$LANE/fire2_profiles" "$D/host.hdf5" | tee -a "$LANE/fire2_profiles/REDUCE_LOG.txt"
  if [ -s "$LANE/fire2_profiles/$N.npz" ]; then rm -rf "$D"; echo "$(date -u +%FT%TZ) $N reduced and deleted"; else echo "REDUCE FAILED $N (snapshot kept in $D)"; exit 5; fi
done
echo ALL_DONE
