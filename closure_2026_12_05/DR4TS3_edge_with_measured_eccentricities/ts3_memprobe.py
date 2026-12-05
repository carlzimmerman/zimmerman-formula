#!/usr/bin/env python3
"""DR4TS3 memory probe: resident memory after each loading step (no velocity is formed: no transformed2, no sky).
  caffeinate -i nice -n 17 python3 -I -B ts3_memprobe.py [U|V]
POST HOC, information only. Registered Gaia DR4 wide-binary label UNDECIDED on both footings.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import os, resource, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
t0 = time.time()


def rss(tag):
    print(f"{tag:40s} maxrss {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9:.2f} GB  ({time.time() - t0:.0f} s)", flush=True)


rss("start")
import ts3_lib as Y  # noqa: E402
rss("import ts3_lib (td1 chain)")
t = sys.argv[1] if len(sys.argv) > 1 else "U"
sm = Y.load_sample(t)
rss(f"load_sample {t}")
pool = Y.pool_for(1.371)
rss("alpha pool (chunked)")
Y.T.model()
rss("tr1 model")
Y.CM.a5()
rss("ARA5 namespace (bare law)")
