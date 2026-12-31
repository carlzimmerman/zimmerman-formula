"""LSS1: the last steps, done by a program so that no chat has to wait for them. It fits nothing and commits nothing.

python3 -B lss1_finish.py      started once, in a session of its own; its log is _external_data/lss1/finish.log

1. Waits until the other lane's runs are gone (it counts processes by name and reads none of that lane's files), then lets
   the paused runs of LSS1 go on.
2. Waits until both queues of LSS1 have ended: the runs of question 2, and the recount of step 0. A run that stopped
   without a result is then run once more.
3. If at least four voting satellites keep known answer K1 alone under set J, runs set J in the host as well. If fewer do,
   set J is NOT EVALUABLE by the frozen page and those runs are not made.
4. Writes step0_caps.out (the recount) and lss1_grade.out, lss1_grade.json (the grade of question 2) into this folder.
LSS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, time, signal, traceback, subprocess
ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME)); BOX = ROOT + "/_external_data/lss1"
PY = [sys.executable, "-W", "ignore", "-B"]; TAG = "LSS1_small_satellites_rules_unchanged/"; OTHER = "SSF1_small_" + "satellites"


def note(s):
    with open(BOX + "/finish.log", "a") as f: f.write("%s  %s\n" % (time.strftime("%d %b %H:%M"), s))


def table():
    """(pid, state, command) of every process"""
    r = []
    for l in subprocess.run(["ps", "-axo", "pid=,stat=,command="], capture_output=True, text=True).stdout.splitlines():
        q = l.split(None, 2)
        if len(q) == 3 and q[0].isdigit(): r.append((int(q[0]), q[1], q[2]))
    return r


def mine(c):
    """a queue or a run of LSS1 (not a shell that started one, and not this program)"""
    return TAG in c and "python" in c.split()[0] and ("step0_caps.py" in c or "lss1_motion.py" in c) and (" one " in c or " queue " in c)


def queue(prog, args, log):
    return subprocess.Popen(PY + [ME + "/" + prog, "queue"] + args, stdout=open(BOX + log, "w"), stderr=subprocess.STDOUT, cwd=ROOT)


def main():
    note("started, process %d" % os.getpid())
    try: subprocess.Popen(["caffeinate", "-i", "-w", str(os.getpid())])          # the Mac does not go to sleep while this waits
    except Exception as e: note("the guard against sleep did not start: %s" % e)
    t0 = time.time(); z = 0
    while True:                                                                      # 1
        n = sum(OTHER in c for _, _, c in table()); z = z + 1 if n == 0 else 0
        if z >= 2 or time.time() - t0 > 5 * 3600: break
        time.sleep(60)
    p = [pid for pid, s, c in table() if mine(c) and s.startswith("T")]
    for pid in p: os.kill(pid, signal.SIGCONT)
    note("the other lane's processes counted %d after %.0f minutes; paused runs let go on: %s" % (n, (time.time() - t0) / 60, " ".join(map(str, p)) or "none"))
    while any(mine(c) for _, _, c in table()): time.sleep(60)                        # 2
    note("both queues have ended")
    L = BOX + "/motion/locks"; stale = [d for d in os.listdir(L) if not os.path.exists("%s/motion/runs/%s.json" % (BOX, d))] if os.path.isdir(L) else []
    for d in stale: os.rmdir(L + "/" + d)
    if stale: note("stopped without a result, run once more: " + " ".join(stale))
    a = queue("lss1_motion.py", ["6"], "/motion/logs/queue2.log"); b = queue("step0_caps.py", ["8"], "/step0/logs/queue2.log"); a.wait(); b.wait()
    note("second pass of both queues done (it runs only what was missing)")
    extra = ""
    try:                                                                             # 3
        sys.path.insert(0, ME); import lss1_grade as gr
        V = json.load(open(ME + "/lss1_weight.json"))["votes_q2"]; keep = []
        for n in V:
            A = [gr.get((n, "J", "alone", 80000, d, "")) for d in (1, 2)]
            if all(r is not None for r in A):
                m, d1 = gr.k1(A)
                if m <= .02 and d1 <= .04: keep.append(n)
        if len(keep) >= 4:
            note("K1 holds alone under set J for %d satellites: running set J in the host" % len(keep))
            queue("lss1_motion.py", ["6", "jhost", "tearj", "sabj"], "/motion/logs/queue_j.log").wait()
        else:
            extra = "\nset J: known answer K1 holds alone for %d of the %d voting satellites (%s). That is fewer than four, so by the frozen page set J is NOT EVALUABLE here, and its runs in the host were not made.\n" % (len(keep), len(V), ", ".join(keep) or "none")
            note(extra.strip())
    except Exception: note("step 3 failed:\n" + traceback.format_exc())
    o = subprocess.run(PY + [ME + "/step0_caps.py", "read"], capture_output=True, text=True, cwd=ROOT)   # 4
    open(ME + "/step0_caps.out", "w").write(o.stdout + ("\n" + o.stderr if o.returncode else ""))
    g = subprocess.run(PY + [ME + "/lss1_grade.py", "write"], capture_output=True, text=True, cwd=ROOT)
    if g.returncode: note("the grader failed:\n" + g.stderr[-3000:]); open(ME + "/lss1_grade_FAILED.txt", "w").write(g.stdout + "\n" + g.stderr)
    elif extra: open(ME + "/lss1_grade.out", "a").write(extra)
    note("FINISHED. In the lane: step0_caps.out, lss1_grade.out, lss1_grade.json. Nothing is committed.")


if __name__ == "__main__":
    try: main()
    except Exception: note("stopped on an error:\n" + traceback.format_exc())
