#!/usr/bin/env python3
"""SHR1 dispatcher (FROZEN_CRITERIA.md section 7). Runs the jobs of a job file (one command line per job, relative to
this folder), at most 6 at a time, each under `nice -n 17`, re-checking the machine before EVERY dispatch:
memory free (last line of memory_pressure) >= 40 % for up to 6 running (this lane's runner processes, all workers), 30-40 % for up to 2, < 30 % wait; swap not
risen by > 256 MB since the last check; free disk >= 156 GB (statvfs, decimal). A failed check waits 90 s.
Jobs skip themselves when finished, so a restart re-runs only unfinished jobs. SIGTERM is passed to the children.
  python3 -I -B worker.py JOBFILE LOGNAME [MAXPROC]
Log: work/LOGNAME.log (start / end, wall, cpu, max resident per job). kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, time, subprocess, signal, re
HERE = os.path.dirname(os.path.abspath(__file__))
jobs = [ln.strip() for ln in open(sys.argv[1]) if ln.strip() and not ln.startswith("#")]
LOG = os.path.join(HERE, "work", sys.argv[2] + ".log")
MAXP = int(sys.argv[3]) if len(sys.argv) > 3 else 6
running = {}
last_swap = None


def log(msg):
    with open(LOG, "a") as fh: fh.write(time.strftime("%H:%M:%S", time.gmtime()) + " " + msg + "\n")


def term(*a):
    for p in running:
        try: os.killpg(p.pid, signal.SIGTERM)
        except ProcessLookupError: pass
    log("SIGTERM: passed to children"); 
    for p in list(running): p.wait()
    sys.exit(0)
signal.signal(signal.SIGTERM, term)


def machine():
    global last_swap
    m = subprocess.run(["memory_pressure"], capture_output=True, text=True).stdout.strip().splitlines()[-1]
    mem = int(re.search(r"(\d+)%", m).group(1))
    sw = subprocess.run(["sysctl", "-n", "vm.swapusage"], capture_output=True, text=True).stdout
    used = float(re.search(r"used = ([\d.]+)M", sw).group(1))
    st = os.statvfs(HERE); disk = st.f_bavail * st.f_frsize / 1e9
    swap_ok = last_swap is None or used - last_swap <= 256
    last_swap = used
    allowed = 0 if mem < 30 else (2 if mem < 40 else 6)
    return mem, used, disk, swap_ok, min(allowed, MAXP)


def lane_running():
    """every python process of THIS lane's runners (any worker), counted by the absolute script path."""
    pat = "^python3 -I -B " + HERE + "/(r1d|r2d|ka|kas)[.]py"
    r = subprocess.run(["pgrep", "-f", pat], capture_output=True, text=True).stdout.split()
    return len(r)


def reap():
    for p in list(running):
        if p.poll() is not None:
            cmd, t0 = running.pop(p)
            log(f"end rc {p.returncode} wall {time.time() - t0:.0f} s : {cmd}")


queue = list(jobs)
while queue or running:
    reap()
    if queue:
        mem, used, disk, swap_ok, allowed = machine()
        nrun = max(len(running), lane_running())
        if disk >= 156 and swap_ok and nrun < allowed:
            cmd = queue.pop(0)
            full = f"exec /usr/bin/time -l nice -n 17 python3 -I -B {HERE}/{cmd}"
            out = open(os.path.join(HERE, "work", sys.argv[2] + ".out"), "a")
            p = subprocess.Popen(full, shell=True, cwd=HERE, stdout=out, stderr=subprocess.STDOUT, start_new_session=True)
            running[p] = (cmd, time.time())
            log(f"start (mem {mem} %, swap {used:.0f} MB, disk {disk:.1f} GB, lane processes before {nrun}): {cmd}")
            time.sleep(2); continue
        if disk >= 156 and swap_ok and allowed > 0 and nrun >= allowed:
            time.sleep(15); continue                      # capacity full, machine fine
        log(f"wait 90 s (mem {mem} %, swap ok {swap_ok}, disk {disk:.1f} GB, lane processes {nrun}, allowed {allowed})")
        time.sleep(90); continue
    time.sleep(15)
log("WORKER DONE")
