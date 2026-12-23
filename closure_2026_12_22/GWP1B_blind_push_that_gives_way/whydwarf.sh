# why do three late histories miss at 1e9? one change at a time; canonical, tau 2, rat 20, a 1, gathering at 6 Gyr over 2.5
B=../../_external_data/gwp1b/gal
for x in "sc=250" "sc=250 n=6000" "sc=250 n=4000 gr=1" "sc=1e9 l2=0" "sc=250 l2=0" "sc=1e9 l2=1" "sc=250 l2=0 y0=.13" "sc=250 l2=1 y0=.13" "sc=250 l2=0 vm=0 win=.05" "sc=1e-3"; do
echo "$x | $($B mb=1e9 tl=2 n=2500 rat=20 aa=1 tg=6 tau=2.5 $x | cut -c1-300)"; done
