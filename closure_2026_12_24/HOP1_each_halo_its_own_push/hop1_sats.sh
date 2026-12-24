# HOP1 part B after departure D7: control in empty space, the vote, what is printed beside, the rows. sh hop1_sats.sh PROCS
cd "$(dirname "$0")"; P=${1:-6}; X="python3 -W ignore -B"
$X hop1_empty.py canonical,alt $P; $X hop1_sat.py run canonical,alt main $P; $X hop1_empty.py canonical,alt $P 2; $X hop1_sat.py run canonical,alt keep $P
$X hop1_beside.py canonical,alt $P; $X hop1_sat.py run canonical,alt f_Mb8,g_half,h_light,i_K333 $P; $X hop1_sat.py run canonical,alt main2000 $P
