# HOP4 addendum A: known answers, then the vote only if all pass, then the rows. sh hop4a_vote.sh PROCS
cd "$(dirname "$0")"; P=${1:-10}
python3 -B hop4a_check.py run $P > /dev/null
python3 -B hop4a_check.py | grep -q 'ALL PASS' || { echo 'known answers do not all pass: no vote'; exit 1; }
python3 -u -B hop4a_run.py vote $P
while pgrep -f 'hop4a_run.py control' > /dev/null; do sleep 5; done
python3 -u -B hop4a_run.py nogo,b_whole,a_stream,c_twelfth,c_third,d_rest,f_seed,alone,cold,g_twice,e_fine $((P+3))
