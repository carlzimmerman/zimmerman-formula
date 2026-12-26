"""WBM23: the published companion surveys as tables from VizieR (whole tables; nothing about our stars is sent). One call at a time: WBM22's queue is held while this runs and let go at the end.
Tables stay in _external_data/wbm23. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, signal, subprocess, sys, time
from pathlib import Path
REPO = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(REPO / "closure_2026_12_26" / "WBM22_are_the_candidates_known")); sys.dont_write_bytecode = True
from wbm22_lib import URLS, curl, rows
O = REPO / "_external_data" / "wbm23"; O.mkdir(exist_ok=True)
T = {"rag_pairs": "J/ApJS/190/1/table13", "rag_mass": "J/ApJS/190/1/table18", "rag_stars": "J/ApJS/190/1/stars", "min_comp": "J/MNRAS/449/2618/table4", "min_stars": "J/MNRAS/449/2618/table1", "min_limits": "J/MNRAS/449/2618/tablea1", "fg_pairs": "J/AJ/147/87/table1", "fg_detail": "J/AJ/147/86/table5"}

if __name__ == "__main__":
    q = [int(x) for x in subprocess.run(["pgrep", "-f", "wbm22_numbered.py get|wbm22_numbers.py dr|wbm22_columns_again.py"], capture_output=True, text=True).stdout.split()]; busy = lambda: any(subprocess.run(["pgrep", "-P", str(p), "curl"], capture_output=True).stdout for p in q)
    try:
        while True:                                                     # held only in the pause between two of its calls; held during a call it would never read its answer
            if not busy():
                for p in q: os.kill(p, signal.SIGSTOP)
                if not busy(): break
                for p in q: os.kill(p, signal.SIGCONT)
            time.sleep(.3)
        print("queue held", q, flush=True)
        for n, t in T.items():
            f = O / (n + ".json")
            if f.exists(): continue
            for k in range(3):
                r = rows(curl(URLS[0], ["-source=" + t, "-out.max=20000", "-out=**"], 120))
                if r: f.write_text(json.dumps(r)); break
            print(n, t, "rows", len(r) if r else "OPEN", flush=True)
    finally:
        for p in q: os.kill(p, signal.SIGCONT)
    print("queue goes on:", q)
