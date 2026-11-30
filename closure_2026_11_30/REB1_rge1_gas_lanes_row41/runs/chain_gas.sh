for l in esz1 euc21 exr1 exr1_inmask; do nice -n 19 python3 -I -B reb1_gas.py --lane $l > runs/gas_$l.log 2>&1; done
nice -n 19 python3 -I -B reb1_gas.py --lane kah --mutate > runs/gas_kah_MUTATE.log 2>&1
