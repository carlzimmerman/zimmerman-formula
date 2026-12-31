"""KHR1: wait until the satellite lanes (SSF2's sat2.py, LSS1's step0 recount, LSS2) have no process left, then run part A's queue
in the page's order (known answers and mutation first). Commits nothing, wakes no chat; reads no voting run.
nohup nice -n 10 python3 -B khr1_wait.py LANES > ../../_external_data/khr1/wait.log 2>&1 &
KHR1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, time, subprocess
ME = os.path.dirname(os.path.abspath(__file__)); BUSY = ("SSF2_small_satellites_grid_on_the_mass/sat2", "LSS1_small_satellites_rules_unchanged/step0", "LSS2_second_program_satellites_in_motion")
def busy(): t = subprocess.run(["ps", "-Ao", "command"], capture_output=True, text=True).stdout; return sum(any(b in l for b in BUSY) for l in t.split("\n"))
n = int(sys.argv[1]) if len(sys.argv) > 1 else 12
while True:
    b = busy(); print(time.strftime("%H:%M"), "satellite processes:", b, flush=True)
    if b == 0: break
    time.sleep(300)
for grp in ("known mutate", "alone", "vote", "rows", "rowzf rowrules"):
    print(time.strftime("%H:%M"), "start", grp, flush=True); subprocess.call([sys.executable, "-W", "ignore", "-B", ME + "/khr1.py", "queue", str(n), *grp.split()])
print(time.strftime("%H:%M"), "ALL GROUPS DONE; grade by hand: python3 -W ignore -B khr1_grade.py known, then grade", flush=True)
