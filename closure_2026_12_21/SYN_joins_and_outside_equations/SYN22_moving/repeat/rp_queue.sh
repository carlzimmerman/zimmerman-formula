# two workers, one thread each
cd "$(dirname "$0")"; ft=$1; for c in main cloud+ cloud- mw+ mw- v+ v- hot15 beta05 turn2 lmc_only stream rcmass null cold05 half bary dens3 dens5 wide_cloud hot heavy fine $2; do
 n=8000; case $c in main|control*) n=20000;; fine) n=4000;; esac
 nice -n 5 python3 -B rp_D.py $ft $c $n >> $SCR/log_$ft.txt 2>&1; done
