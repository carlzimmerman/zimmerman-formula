"""KTP1 blind: works through a job list, one world at a time (move, then measure the mock sky); two copies may share the list. python3 jobs.py listfile. A line: world name (worlds.py), number of mock-sky seeds."""
import sys; LF = sys.argv[1]; sys.argv = sys.argv[:1]
from ptab import *; from worlds import world; import time
D = desi(); LK = LF + ".locks"; os.makedirs(LK, exist_ok=True)
while True:
    did = False
    for q in open(LF).read().split("\n"):
        q = q.split()
        if not q or q[0][0] == "#": continue
        l = f"{LK}/{q[0].replace(':', '_')}_{q[1]}"
        try: os.mkdir(l)
        except FileExistsError: continue
        if q[0] == "STOP": os.rmdir(l); sys.exit()
        w = time.time(); fn = q[0].replace(":", "_").replace(".", "p"); world(q[0]); s, n = s10(fn, D, range(1, int(q[1]) + 1), cen=True); print(f"{fn} seeds {len(s)}: s {np.round(s.mean(0), 1).tolist()} pairs {n.mean(0).round().astype(int).tolist()}; wall {time.time() - w:.0f} s", flush=True); did = True; break
    if not did: break
