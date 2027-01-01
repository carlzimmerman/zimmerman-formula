"""LSS2: runs the lists that follow the step test, in the order of the frozen page, with nobody watching, and writes down what each known answer gave.

    python3 -B lss2_drive.py LANES

Order: lone (known answer 1), orbit (2), c6 (3), k2, k3, sabotage (4, SSF1's own), main (the votes). After each list the grader's lines for it are written to
_external_data/lss2/grade_LIST.out. The page says: "If 1 or 2 fails, the program is at fault and nothing else is run", and "nothing is read as a result before they hold":
so this stops at the first of lone, orbit, c6 that does not hold, and it grades 'main' only if k2, k3 and the sabotage hold as well (else the word is NOT EVALUABLE and
the votes are left ungraded, their files kept). It can be started again: finished runs are skipped. The log is _external_data/lss2/drive.log.

    python3 -B lss2_drive.py LANES rows [PID]

runs the rows on the eight named satellites (EIGHT.txt) and grades them into grade_rows.out: after the process PID has ended, if one is given, and only if the log
says the votes were graded."""
import os, sys, time, subprocess

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.normpath(os.path.join(HERE, "..", "..", "_external_data", "lss2"))
HOLDS = dict(lone="known answer 1: HOLDS", orbit="known answer 2: HOLDS", c6="check C6: HOLDS", k2="known answer HOLDS", k3="known answer HOLDS", sabotage="sabotage: BITES")


def say(text):
    with open(os.path.join(OUT, "drive.log"), "a") as f: f.write(time.strftime("%d %b %H:%M:%S  ") + text + "\n")


def grade(which):
    r = subprocess.run([sys.executable, "-W", "ignore", "-B", os.path.join(HERE, "lss2_grade.py"), which], capture_output=True, text=True, cwd=HERE)
    open(os.path.join(OUT, "grade_%s.out" % which), "w").write(r.stdout + r.stderr); return r.stdout


def rows():
    lanes = sys.argv[1]; wait = int(sys.argv[3]) if len(sys.argv) > 3 else 0; say("rows: waiting for pid %d, then %s lanes (pid %d)" % (wait, lanes, os.getpid()))
    while wait:
        try: os.kill(wait, 0); time.sleep(60)
        except OSError: break
    if "main: graded" not in open(os.path.join(OUT, "drive.log")).read(): say("rows: not run, the votes were not graded"); return
    t0 = time.time(); r = subprocess.run([sys.executable, "-B", os.path.join(HERE, "lss2_queue.py"), "rows", lanes], stdout=open(os.path.join(OUT, "rows_queue.log"), "a"), stderr=subprocess.STDOUT, cwd=HERE)
    say("rows: the queue ended with %d after %.0f minutes" % (r.returncode, (time.time() - t0) / 60)); grade("rows"); say("rows: graded, see grade_rows.out")


def main():
    if len(sys.argv) > 2 and sys.argv[2] == "rows": return rows()
    lanes = sys.argv[1]; os.makedirs(OUT, exist_ok=True); say("started with %s lanes, pid %d" % (lanes, os.getpid())); known = True
    for which in ("lone", "orbit", "c6", "k2", "k3", "sabotage", "main"):
        t0 = time.time(); r = subprocess.run([sys.executable, "-B", os.path.join(HERE, "lss2_queue.py"), which, lanes], stdout=open(os.path.join(OUT, which + "_queue.log"), "a"), stderr=subprocess.STDOUT, cwd=HERE)
        say("%s: the queue ended with %d after %.0f minutes" % (which, r.returncode, (time.time() - t0) / 60))
        if r.returncode: say("stopped: the queue of %s did not end cleanly" % which); return
        if which == "main":
            if known: grade("main"); say("main: graded, see grade_main.out")
            else: say("main: run, NOT graded: one of SSF1's known answers does not hold, so the word is NOT EVALUABLE")
            break
        ok = HOLDS[which] in grade(which); say("%s: %s" % (which, "holds" if ok else "DOES NOT HOLD, see grade_%s.out" % which))
        if not ok:
            if which in ("lone", "orbit", "c6"): say("stopped: by the frozen page nothing else is run"); return
            known = False
    say("done")


if __name__ == "__main__": main()
