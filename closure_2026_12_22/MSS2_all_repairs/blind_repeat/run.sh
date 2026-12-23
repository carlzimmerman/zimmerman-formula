#!/bin/bash
# usage: run.sh config step...   steps: rs rm rr rb ra | kp kc kh kw kn | lh lc lu ; results in _external_data/mss2_blind/<lane>_<config>
cd "$(dirname "$0")"; B=$(cd ../../../_external_data/mss2_blind; pwd); c=$1; shift
export MSS2_CFG=$c OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1; t=$c$TAG
go(){ d=$B/$1_$t; mkdir -p $d; p=$2; shift 2; echo "$(date +%H:%M:%S) $t $p $*"; MSS2_TMP=$d nice -n 5 python3 -B $p "$@" >> $d/log.txt 2>&1 || { echo "FAILED $t $p $*"; exit 1; }; }
for s in "$@"; do case $s in
 rs) go rbs1 copy_rbs1.py sample;; rm) go rbs1 copy_rbs1.py mocks;; rr) go rbs1 copy_rbs1.py real;; rb) go rbs1 copy_rbs1.py robust;; ra) go rbs1 copy_rbs1.py after;;
 kp) go knd1 copy_knd1.py prep;; kc) go knd1 copy_knd1.py controls;; kh) go knd1 copy_knd1.py headline;; kw) go knd1 copy_knd1.py rows;; kn) go knd1 nmotion.py 200;; m4) go knd1 mb4.py;;
 lh) [ -z "$MSS2_NON" ] && export MSS2_N=$B/knd1_$c/nmotion.json; go lvm1 copy_lvm1.py hosts; go lvm1 copy_lvm1.py pairs;; lc) go lvm1 copy_lvm1.py controls;; lu) go lvm1 copy_lvm1.py unseal; [ $c = main ] || rm -f $B/lvm1_$t/pairs.npz;;
esac; done
