"""runs a list of collisions one after the other in one process. usage: many.py LISTFILE (one argument line per run); skips finished ones"""
import sys, runpy, os, traceback, time, warnings
warnings.filterwarnings("ignore")
for l in open(sys.argv[1]).read().splitlines():
    if not l.strip() or l[0] == "#": continue
    t = time.time(); sys.argv = ["cxc_run.py"] + l.split(); print("==", l, time.strftime("%H:%M:%S"), flush=True)
    try: runpy.run_path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "cxc_run.py"), run_name="__main__")
    except (SystemExit, Exception): traceback.print_exc()
    print("== done", round(time.time() - t), "s", flush=True)
