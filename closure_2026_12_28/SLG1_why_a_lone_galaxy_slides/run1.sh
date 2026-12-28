#!/bin/bash
# one run of part M; tags arrive bare
a=(); for w in "$@"; do case $w in tag=*) w="tag='${w#tag=}'";; esac; a+=("$w"); done
exec nice -n 15 python3 -W ignore -B slg1.py run "${a[@]}" >> ../../_external_data/slg1/logs/M_$1_$2_$3.log 2>&1
