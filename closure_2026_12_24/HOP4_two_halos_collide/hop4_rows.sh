# HOP4: the rows, once vote and control are in; not if the vote was refused. sh hop4_rows.sh PROCS
cd "$(dirname "$0")"; E=../../_external_data/hop4
while pgrep -f 'hop4_vote.sh|hop4_run.py vote|hop4_run.py control' > /dev/null; do sleep 5; done
grep -q 'no vote' $E/vote.log && exit 1; [ -s $E/run_vote.txt ] || exit 1
python3 -u -B hop4_run.py nogo,b_whole,a_stream,c_twelfth,c_third,d_rest,f_seed,cold,alone,more,more_control,g_twice,e_fine ${1:-10}
