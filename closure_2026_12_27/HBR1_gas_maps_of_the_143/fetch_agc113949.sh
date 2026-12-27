#!/bin/bash
# one public cube from ASTRON, resumable; tries every 10 minutes for up to 24 hours; stops if the disk falls below 8 GB
cd "$(dirname "$0")/../../_external_data/hbr1" || exit 1; N=2128688640; F=apertif_200301001_B014_cube2.fits
for i in $(seq 1 144); do
  [ "$(df -k . | tail -1 | awk '{print $4}')" -lt 8000000 ] && { echo "$(date) disk nearly full, stopped"; exit 2; }
  curl -sSL --fail --connect-timeout 30 --speed-limit 1000 --speed-time 120 -C - -A python-urllib -o $F https://vo.astron.nl/getproduct/APERTIF_DR1/200301001_AP_B014/HI_image_cube2.fits
  s=$(stat -f %z $F 2>/dev/null || echo 0); echo "$(date) try $i, bytes $s"
  [ "$s" -eq $N ] && { shasum -a 256 $F; echo COMPLETE; exit 0; }
  [ "$s" -gt $N ] && { echo "WRONG SIZE"; exit 3; }
  sleep 600
done
echo "GAVE UP"; exit 4
