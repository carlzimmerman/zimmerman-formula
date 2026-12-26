#!/bin/bash
# WBM22: the slow, polite part. One call at a time. Resumable for the columns.
cd "$(dirname "$0")"; X=../../_external_data/wbm22
for t in msc mscsys sb9 soar wds; do [ -s $X/table_$t.json ] || python3 -B wbm22_tables.py $t; done
python3 -B wbm22_eclipsing_list.py
python3 -B wbm22_columns.py $X/catalogues.txt $X/columns
echo "finished $(date +%H:%M)"
