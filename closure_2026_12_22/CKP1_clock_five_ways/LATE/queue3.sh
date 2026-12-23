# last list: waits for the other two, then the final score, the tables and the controls
cd "$(dirname "$0")"; until [ -e "$LATE_TMP/ALLDONE" ] && [ -e "$LATE_TMP/ALLDONE2" ]; do sleep 5; done
./run.sh "score|late_score.py" "score_mut|late_score.py mutate" "table|late_table.py" "table_mut|late_table.py turned"; echo done > "$LATE_TMP/ALLDONE3"
