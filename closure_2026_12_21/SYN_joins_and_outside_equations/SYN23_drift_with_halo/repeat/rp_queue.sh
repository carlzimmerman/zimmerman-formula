#!/bin/bash
# one worker: takes the next line of $RP_SCRATCH/jobs.txt that nobody has taken; "WAIT file" prefix = wait until that file exists
cd "$(dirname "$0")"
while true; do got=""; i=0
 while IFS= read -r l; do i=$((i+1)); [ -z "$l" ] && continue
  need="${l%%|*}"; cmd="${l#*|}"; [ -n "$need" ] && [ ! -e "$need" ] && continue
  k=$(echo "$cmd" | shasum | cut -c1-12); if mkdir "$RP_SCRATCH/lock_$k" 2>/dev/null; then got=1; echo "BEGIN $cmd" >> $RP_SCRATCH/queue.log; python3 -B $cmd >> "$RP_SCRATCH/job_$k.log" 2>&1; echo "END $? $cmd :: $(tail -1 $RP_SCRATCH/job_$k.log | cut -c1-900)" >> $RP_SCRATCH/queue.log; break; fi
 done < $RP_SCRATCH/jobs.txt
 [ -z "$got" ] && { [ -e $RP_SCRATCH/stop ] && exit; sleep 15; }
done
