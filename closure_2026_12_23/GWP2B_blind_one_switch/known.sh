# galaxies: known answers. One history each, canonical
B=../../_external_data/gwp2b/gal; O=../../_external_data/gwp1b/gal
for m in "mb=1e9 n=2500" "mb=1e11 n=4000"; do H="$m rat=20 aa=1 tg=6 tau=2.5 tl=2"
for x in "B sc=1e7" "O sc=1e7 l2=0" "O sc=250 l2=2" "B sc=250 l2=2" "B sc=1e-3" "O sc=1e-3 tl=1e30"; do set -- $x; p=$B; [ $1 = O ] && p=$O; shift
echo "$m $x | $(nice -n 10 $p $H $* | sed 's/ r=.*//')"; done; done
