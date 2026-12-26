#!/bin/bash
# all tables of asked shapes; $1: which group; five processes side by side
cd "$(dirname "$0")"
case "$1" in
 first) T="base lib=newton
law lib=canonical";;
 rest) T="lawalt lib=alt
lawedge lib=canonical edge=1
lighter lam=.7
heavier lam=1.4
smaller size=.9
larger size=1.1
calm births=calm
hot births=hot
small births=small
wide births=wide
dirt dirt=.1
edge edge=1
table how=table
shallow deep=2
again seed=1
old lib=old
L2 lam=2
L4 lam=4
L8 lam=8
smooth lib=smooth";;
esac
echo "$T" | while read -r t; do for p in 0 1 2 3; do echo "${t%% *} $p 4 ${t#* }"; done; done | xargs -P 5 -L 1 nice -n 6 python3 -B -W ignore tid2_ask.py
