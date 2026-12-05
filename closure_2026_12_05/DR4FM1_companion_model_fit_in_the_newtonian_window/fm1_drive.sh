#!/bin/bash
# DR4FM1 sky driver: runs one family on worker W of NW, a fresh process every 10 skies (resident memory < 2 GB),
# until the family is complete or a worker pauses (disk) or is stopped. Usage: fm1_drive.sh FAMILY W NW
cd "$(dirname "$0")"
FAM=$1; W=$2; NW=$3
while true; do
  before=$(ls work/stats/${FAM}_*.npz 2>/dev/null | wc -l)
  caffeinate -i nice -n 17 python3 -I -B fm1_skies.py "$FAM" --worker "$W" --nw "$NW" --max 10 >> work/run_${FAM}_w${W}.txt 2>&1 || exit 1
  tail -1 work/skies_${FAM}_w${W}.log | grep -q "^DONE\|^PAUSE\|^SIGTERM" && exit 0
  after=$(ls work/stats/${FAM}_*.npz 2>/dev/null | wc -l)
  [ "$after" -eq "$before" ] && exit 0
done
