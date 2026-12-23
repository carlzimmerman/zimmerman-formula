# GWP12B, no vote, run after the voting runs were read: single galaxies with other shells, places, steps, seeds, k. Then log10 pull over law at the read radii
cd "$(dirname "$0")/../../_external_data/gwp12b"
A="a0=9.3603e-11 wb=800"; H3="rat=20 aa=1 tg=1.5 tau=.3"; H9="rat=60 aa=1 tg=1.5 tau=.3"; H7="rat=60 aa=.5 tg=3 tau=1.5"
run(){ echo "$* :: `nice -n 10 ./gal $A $* | sed -E 's/.*(worst=[^ ]* at=[^ ]*) .*(calm=[^ ]*) .*soft=([0-9]*) brk=([0-9]*).* lm=([^ ]*) .*/\1 \2 soft \3 brk \4 \5/' | sed -E 's/([0-9]\.[0-9]{3})[0-9]*/\1/g'`"; }
export -f run; export A
{ for x in "n=6000 k=50" "n=12000 k=50" "n=24000 k=50" "n=12000 k=50 wid=.025" "n=6000 k=50 wid=.1" "n=6000 k=50 cap=2e-4" "n=6000 k=200" "n=6000 k=1000"; do echo "mb=1e9 $H3 $x"; done
for x in "n=24000 k=50" "n=12000 k=50 wid=.025" "n=12000 k=50 seed=3" "n=12000 k=200"; do echo "mb=1e11 $H9 $x"; done
for x in "n=32000 k=50" "n=16000 k=50 wid=.025" "n=16000 k=50 seed=3"; do echo "mb=3e11 $H9 $x"; echo "mb=3e11 $H7 $x"; done; } | xargs -P 5 -I{} bash -c 'run {}'
