# mean5: V as plain mean over 5 per cent; j 0.2; L1 = loss everywhere, no vote
while pgrep -f "galrun.py fine" > /dev/null; do sleep 2; done
python3 galrun.py mean5 1 250 2 1e9 vm=0 win=.05
