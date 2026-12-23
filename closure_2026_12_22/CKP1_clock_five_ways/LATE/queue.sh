# everything this route runs, short jobs grouped; a pause between groups so that the other routes get the lock
cd "$(dirname "$0")"; s(){ echo "st_${1// /_}|late_settle.py go $1"; }; b(){ echo "box_${1// /_}|late_box.py $1"; }
./run.sh "jump|late_jump.py" "tr_3e9|late_settle.py trunk 3e9" "tr_1e11|late_settle.py trunk 1e11"; sleep 6
./run.sh "$(s "2e10 canonical 2")" "$(s "1e11 canonical 2")" "$(s "3e9 canonical 2")"; sleep 6
./run.sh "score|late_score.py"; sleep 6
./run.sh "$(b "main alt 0 2.1")"; sleep 6; ./run.sh "$(b "main alt 2 2.1")"; sleep 6
./run.sh "$(s "2e10 alt 2")" "$(s "1e11 alt 2")" "$(s "3e9 alt 2")"; sleep 6
for w in "main canonical 0 0.6" "main canonical 2 0.6" "main alt 0 0.6" "main alt 2 0.6" "main canonical 0.95 2.1" "main alt 0.76 2.1" R5twin "R5 canonical 0" "R5 canonical 2" "R5 alt 0" "R5 alt 2"; do ./run.sh "$(b "$w")"; sleep 6; done
./run.sh "$(s "2e10 canonical 0.95")" "$(s "1e11 canonical 0.95")" "$(s "3e9 canonical 0.95")"; sleep 6
./run.sh "$(s "2e10 alt 0.76")" "$(s "1e11 alt 0.76")" "$(s "3e9 alt 0.76")"; sleep 6
./run.sh "$(s "2e10 canonical 3.5")" "$(s "1e11 canonical 3.5")" "$(s "3e9 canonical 3.5")"; sleep 6
./run.sh "$(s "2e10 alt 3.5")" "$(s "1e11 alt 3.5")" "$(s "3e9 alt 3.5")" "$(s "2e10 canonical 2 turned")"
echo done > "$LATE_TMP/ALLDONE"
