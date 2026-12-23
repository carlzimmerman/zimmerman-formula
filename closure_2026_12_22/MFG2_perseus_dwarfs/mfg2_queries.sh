#!/bin/bash
# MFG2: the catalogue questions. bash mfg2_queries.sh DIR blind    galaxy columns only (asked on 22 December 2026)
#                                bash mfg2_queries.sh DIR open     the sealed columns: ONLY after the known-answer tests of FROZEN_CRITERIA.md, once, into a folder of their own
set -e; D="$1"; mkdir -p "$D"
ask() { local s="$1" o="$3" a=() c; for c in $2; do a+=(--data-urlencode "-out=$c"); done; [ -n "$4" ] && a+=(--data-urlencode "$4"); curl -s -m 100 -A catalogue-check -G "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv" --data-urlencode "-source=$s" "${a[@]}" -d "-out.max=unlimited" -o "$D/$o"; echo "$o $(grep -vc '^#' "$D/$o")"; }
if [ "$2" = blind ]; then
  ask "J/A+A/703/A184/tablea2" "Euclid RAJ2000 DEJ2000 logMstar Re NGC e_NGC" pers_gal.tsv
  ask "J/A+A/703/A184/tablea2" "Euclid" has_radius.tsv "RGC=>0"
  ask "J/A+A/697/A12/tablea1" "ID n_ID Morph GC-rich Nucleated Disturbed" mar_visual.tsv
  ask "J/A+A/697/A12/tablea2" "ID n_ID IEtot Re e_Re n e_n AR muIE-0" mar_phot.tsv
  ask "J/A+A/697/A12/tablea3" "ID EC(IE) Flag" mar_ext.tsv
  ask "J/ApJ/681/197/table1" "ACSVCS VCC VMAG zMAG Rp Mass e_Mass" vir_mass.tsv
  ask "J/ApJS/164/334/struct" "ACSVCS f_ACSVCS Mod n.z rez reg.g rez.g gmag zmag.g <ez>" vir_struct.tsv
  ask "J/ApJS/164/334/acsvcs" "ACSVCS VCC MType N Dust LD" vir_type.tsv
  ask "J/ApJS/180/54/table4" "VCC" vir_count.tsv "pGC=>=0.5"
elif [ "$2" = open ]; then
  ask "J/A+A/703/A184/tablea2" "Euclid RGC E_RGC e_RGC" pers_radius.tsv
  ask "J/A+A/697/A12/tablea2" "ID NGC e_NGC NNSC+GV" mar_counts.tsv
fi
