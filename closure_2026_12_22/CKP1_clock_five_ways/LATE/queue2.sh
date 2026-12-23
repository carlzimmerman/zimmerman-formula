# second list: the first stiffness again with the finer clock and the two latest softenings, and half the charge
cd "$(dirname "$0")"; s(){ echo "st_${1// /_}|late_settle.py go $1"; }
./run.sh "$(s "2e10 canonical 2")" "$(s "1e11 canonical 2")" "$(s "3e9 canonical 2")"; sleep 6
./run.sh "tr_q30|late_settle.py trunk 2e10 q30" "$(s "2e10 canonical 2 q30")" "$(s "2e10 alt 2 q30")"
echo done > "$LATE_TMP/ALLDONE2"
