# builds the tables of every row, two footings side by side; resumes where it stopped
cd "$(dirname "$0")"; export OMP_NUM_THREADS=1
R=main,keep10,keep40,keepmine,shorter,longer,q_over_0.3,q_under_0.4,stab35,stab10,err100,err168,err271,cut15,cut20,published,round,long,steeper,flatter
nice -n 8 python3 -B second_fit.py build can $R > second_build_can.out 2>&1 &
nice -n 8 python3 -B second_fit.py build alt $R > second_build_alt.out 2>&1 &
wait
