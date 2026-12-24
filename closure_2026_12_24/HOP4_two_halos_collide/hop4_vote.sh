# HOP4: vote and control, 1e11 first, then 1e10 and 3e11. sh hop4_vote.sh PROCS
cd "$(dirname "$0")"; while pgrep -f 'hop4_check.py run' > /dev/null; do sleep 3; done
python3 -u -B hop4_run.py vote,control ${1:-10}
