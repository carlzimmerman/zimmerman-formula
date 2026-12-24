# HOP4: the vote, only if every known answer passes; 1e11 first, then 1e10 and 3e11; the sabotage on the vote's own falls last. sh hop4_vote.sh PROCS
cd "$(dirname "$0")"; while pgrep -f 'hop4_check.py run' > /dev/null; do sleep 3; done
python3 -B hop4_check.py | grep -q 'ALL PASS' || { echo 'known answers do not all pass: no vote'; exit 1; }
python3 -u -B hop4_run.py vote ${1:-8}
