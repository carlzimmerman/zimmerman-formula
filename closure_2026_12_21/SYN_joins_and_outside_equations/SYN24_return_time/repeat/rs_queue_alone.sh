#!/bin/bash
# lone galaxy, 3 Gyr, both footings: never called back; tau = 1 Gyr in both readings of "its galaxy's speed"
cd "$(dirname "$0")"
for ft in can alt; do
python3 -B rs_run.py name=alone mode=alone ft=$ft tau=1 read=P out=alone
python3 -B rs_run.py name=alone mode=alone ft=$ft tau=1 read=R out=alone
python3 -B rs_run.py name=alone mode=alone ft=$ft tau=inf out=alone
done
