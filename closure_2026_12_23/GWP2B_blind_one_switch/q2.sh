# after the first queue: rows and probes of clusters
while pgrep -f "grid.py 2 f:vote:3 f:ctrl:3" > /dev/null; do sleep 5; done
X=../../_external_data/gwp2b
python3 grid.py 2 c:sc200:2 c:sc300:2 c:tau1.5:2 c:tau3:2 c:sc150:2 c:sc175:2 c:sc350:2 c:pow4:2 c:pow6:2 c:pow12:2 c:line:2 c:y005:2 c:y013:2 c:ctrl_j02:3 c:j02:3 c:j03:2 c:j05:2 c:win01:2 c:win10:2 t:ctrl:1 t:vote:1 > $X/g2.log 2>&1
