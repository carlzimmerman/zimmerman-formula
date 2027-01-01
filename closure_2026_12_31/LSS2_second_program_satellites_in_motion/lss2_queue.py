"""LSS2: runs a named list of jobs side by side, each as a process of its own, and can be started again: a job whose output exists is skipped.

    python3 -B lss2_queue.py LIST LANES            LIST: step, lone, orbit, c6, k2, k3, sabotage, main (or main_p, then main_j), rows

Outputs go to _external_data/lss2/LIST/TAG.json, each run's printed lines to TAG.log beside it. Nothing here reads an outcome; lss2_grade.py does."""
import os, sys, time, shutil, hashlib, subprocess

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.normpath(os.path.join(HERE, "..", "..", "_external_data", "lss2"))
THREE = ("draco_1", "segue_1", "fornax_1")


def step_found():
    """the step written into PLAN.md by the step test (a line 'STEP = x Myr'); no other list may run before it is there"""
    for line in open(os.path.join(HERE, "PLAN.md")):
        if line.startswith("STEP = "): return float(line.split()[2])
    sys.exit("no step in PLAN.md yet: run the list 'step' and lss2_grade.py step first")


def jobs(which):
    import lss2
    J = []
    if which == "step":                              # the frozen page's step test: lone bodies, 1 billion years, a step and its half
        for dt in (.1, .2, .4, .8):
            for name in THREE:
                for kind in "PJ": J.append(("%s_%s_%g" % (name, kind, dt), [kind, name, "alone", "1", "dt=%g" % dt]))
        return J
    dt = "dt=%g" % step_found(); names = sorted(lss2.sats())
    if which == "lone":                              # known answer 1: a lone body stays where it is, sets P, J and ordinary
        J = [("%s_%s" % (n, k), [k, n, "alone", "5", dt]) for n in THREE for k in "PJO"]
    elif which == "orbit":                           # known answer 2: with meetings off a body keeps to a single point's orbit
        J = [("%s_N" % n, ["N", n, "host", "5", dt]) for n in THREE]
    elif which == "c6":                              # check C6: half the step, twice the bits, a short run each
        for n in THREE:
            for k in "PJ": J += [("%s_%s_base" % (n, k), [k, n, "host", "1", dt]), ("%s_%s_half" % (n, k), [k, n, "host", "1", "dt=%g" % (step_found() / 2)]), ("%s_%s_twice" % (n, k), [k, n, "host", "1", dt, "ncold=80000", "nstar=8000"])]
    elif which in ("main", "main_p", "main_j"):      # the votes: 26 satellites, sets P and J, in the host and alone; main_p and main_j are the two sets one after the other, into the same folder
        J = [("%s_%s_%s" % (n, k, w), [k, n, w, "5", dt]) for w in ("host", "alone") for k in ("PJ" if which == "main" else which[-1].upper()) for n in names]
    elif which == "k2":                              # the same bodies as ordinary cold matter in the host and alone: must hold
        J = [("%s_O_%s" % (n, w), ["O", n, w, "5", dt]) for w in ("host", "alone") for n in names]
    elif which == "k3":                              # the host's push shared by the satellite, as on the old record: must take them apart
        J = [("%s_S_%s" % (n, w), ["S", n, w, "5", dt]) for w in ("host", "alone") for n in names]
    elif which == "sabotage":                        # a push that pulls must spoil a lone body; a closest approach of 1.5 kpc must break ordinary bodies (their lone twins are k2's)
        J = [("%s_P_pull" % n, ["P", n, "alone", "5", dt, "sab=pull"]) for n in THREE] + [("%s_O_near" % n, ["O", n, "host", "5", dt, "near=1.5"]) for n in names]
    elif which == "rows":                            # the rows that can make the word FRAGILE, on the eight named satellites (EIGHT.txt, one name a line, once the other author has given them)
        f = os.path.join(HERE, "EIGHT.txt")
        if not os.path.exists(f): sys.exit("the eight names have not been given: no row is run")
        eight = open(f).read().split(); half = "dt=%g" % (step_found() / 2)
        three = (("allmove", ["move=0.95"]), ("bodyR", ["body=R"]), ("draw2", ["draw=2"]))
        for n in eight:                              # set P first: its rows can make the word FRAGILE
            J += [("%s_P_%s_%s" % (n, w, r), ["P", n, w, "5", dt] + a) for w in ("host", "alone") for r, a in three]
            J += [("%s_P_%s_%s" % (n, w, r), ["P", n, w, "5"] + a) for w in ("host", "alone") for r, a in (("half", [half]), ("l8", [dt, "L=8"]))]
        for n in eight:                              # set J, as run (addendum 2): twice the bits first, then its three rows
            J += [("%s_J_%s_bits2" % (n, w), ["J", n, w, "5", dt, "ncold=80000", "nstar=8000"]) for w in ("host", "alone")]
        for n in eight:
            J += [("%s_J_%s_%s" % (n, w, r), ["J", n, w, "5", dt] + a) for w in ("host", "alone") for r, a in three]
    else: sys.exit("no such list: " + which)
    return J


def main():
    which, lanes = sys.argv[1], int(sys.argv[2]); folder = os.path.join(OUT, "main" if which in ("main_p", "main_j") else which); os.makedirs(folder, exist_ok=True); todo = jobs(which); running = []; t0 = time.time(); done = 0
    stamp = hashlib.sha256(b"".join(open(os.path.join(HERE, f), "rb").read() for f in ("lss2.py", "lss2_kernel.c"))).hexdigest()[:12]; code = os.path.join(folder, "code_" + stamp); os.makedirs(code, exist_ok=True)
    for f in ("lss2.py", "lss2_kernel.c"): shutil.copy(os.path.join(HERE, f), code)      # every job of this list runs this copy, whatever is done to the lane's files meanwhile
    import lss2; env = dict(os.environ, LSS2_LIST=os.path.abspath(lss2.LIST))
    print("%s: %d jobs, %d side by side, into %s, program text %s" % (which, len(todo), lanes, os.path.relpath(folder, HERE), stamp), flush=True)
    while todo or running:
        still = []
        for p, tag in running:
            if p.poll() is None: still.append((p, tag))
            else: done += 1; print("%6.0f s  %s ended with %d" % (time.time() - t0, tag, p.returncode), flush=True)
        running = still
        while todo and len(running) < lanes:
            tag, args = todo.pop(0); out = os.path.join(folder, tag + ".json")
            if os.path.exists(out): continue
            log = open(os.path.join(folder, tag + ".log"), "w")
            running.append((subprocess.Popen(["nice", "-n", "5", sys.executable, "-W", "ignore", "-B", os.path.join(code, "lss2.py")] + args + ["out=" + out], stdout=log, stderr=subprocess.STDOUT, env=env), tag))
        time.sleep(2)
    print("%6.0f s  all of %s done (%d run now)" % (time.time() - t0, which, done), flush=True)


if __name__ == "__main__": main()
