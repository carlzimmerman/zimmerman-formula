"""D-EA1-L14 stand-in test: two threads call ea1a_fetch.write_status at once, as two workers committing batches do.
Scratch paths only (DATA, LEDGER and STATUS are pointed at a scratch folder); no network; no data file is read.
    python3 -I -B test_ea1a_status_race.py <folder holding the ea1a_fetch.py to test> <scratch dir>
"""
import sys, threading
from pathlib import Path

lane, scratch = Path(sys.argv[1]), Path(sys.argv[2])
sys.path.insert(0, str(lane))
import ea1a_fetch as F
scratch.mkdir(parents=True, exist_ok=True)
F.DATA = scratch; F.LEDGER = scratch / "ledger.json"; F.STATUS = scratch / "fetch_status.txt"
errors = []

def hammer():
    for _ in range(2000):
        try:
            F.write_status(1, [], 0.0, 10)
        except Exception as e:  # noqa: BLE001
            errors.append(repr(e))

th = [threading.Thread(target=hammer) for _ in range(2)]
for t in th:
    t.start()
for t in th:
    t.join()
leftover = sorted(p.name for p in scratch.glob("*.tmp"))
print(f"{len(errors)} errors in 4,000 concurrent status writes; tmp files left {leftover}; first error {errors[:1]}")
print("PASS" if not errors and not leftover else "FAIL")
