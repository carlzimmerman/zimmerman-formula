"""LSS1, step 0a: do the capped loops of LTF1's second program ever stop at their cap before they have settled?

The record is not edited. Its source is read, counters are put into a copy in memory, and the copy is run with the
arguments of the graded runs. A run that reproduces the graded numbers exactly is the graded run, counted.

python3 -B step0_caps.py one SET GAL ORB N DRAW OUT.json [nomeet]    one run (LSS1_TMAX=0.3 for a short one)
nice -n 10 python3 -B step0_caps.py queue LANES                      the 104 graded runs, deepest orbits first; finished ones are skipped
python3 -B step0_caps.py read                                        the table

Counters: held loop (cap 500 passes): calls, calls that stopped at the cap with bits still leaving, most passes in a call;
middle loop (cap 100 passes): calls that stopped at the cap.
LSS1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, glob, time, ctypes, subprocess, importlib.util
ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME))
REC = ROOT + "/closure_2026_12_29/LTF1_the_final_check/second.py"; OLD = ROOT + "/_external_data/ltf1/runs8"; BOX = ROOT + "/_external_data/lss1/step0"
SWAPS = (("typedef double d;\n", "typedef double d;\nlong CNT[4];\n"),
         ("if(mv<1e-9)return;}}", "if(mv<1e-9)return;}CNT[3]++;}"),
         ("free(is);free(w);free(ek);free(rr);return it;}", "CNT[0]++;if(ch)CNT[1]++;if(it>CNT[2])CNT[2]=it;free(is);free(w);free(ek);free(rr);return it;}"))


def load():
    sp = importlib.util.spec_from_file_location("second_copy", REC); S = importlib.util.module_from_spec(sp); sp.loader.exec_module(S)
    for a, b in SWAPS:
        assert S.SRC.count(a) == 1, a
        S.SRC = S.SRC.replace(a, b)
    for cap, env in (("it<500", "CAPH"), ("it<100", "CAPM")):
        assert S.SRC.count(cap) == 1, cap
        if os.environ.get(env): S.SRC = S.SRC.replace(cap, "it<%d" % int(os.environ[env]))
    S.SO = BOX + "/so"; return S


def name(a): return "%s_%s_%s_%d_d%d%s" % (a[0], a[1], a[2], int(a[3]), int(a[4]), "_nomeet" * (len(a) > 5 and bool(a[5])))


def one(a, out):
    S = load(); nomeet = "nomeet" in a[5:]; tmax = float(os.environ.get("LSS1_TMAX", 5))
    r = S.run(a[0], a[1], a[2], int(a[3]), int(a[4]), nomeet, tmax=tmax, say=False)
    c = list((ctypes.c_long * 4).in_dll(S.lib(), "CNT")); r["caps"] = dict(held_calls=c[0], held_at_cap=c[1], held_most_passes=c[2], middle_at_cap=c[3])
    p = "%s/%s.json" % (OLD, name(a[:5] + [nomeet]))
    if os.path.exists(p):
        g = json.load(open(p)); k = len(r["out"]); same = r["out"] == g["out"][:k] and r["U0"] == g["U0"]
        worst = max(abs(x["all"][0] / y["all"][0] - 1) for x, y in zip(r["out"], g["out"]))
        r["against_graded"] = dict(outputs=k, same_in_every_number=bool(same), worst_inner_mass_gap=worst)
    t = "%s.%d" % (out, os.getpid()); json.dump(r, open(t, "w")); os.replace(t, out)


def queue(lanes):
    from concurrent.futures import ThreadPoolExecutor
    os.makedirs(BOX + "/runs", exist_ok=True); os.makedirs(BOX + "/logs", exist_ok=True)
    rank = lambda f: (("o1000" not in f) + ("o1500" in f) + 2 * ("round" in f) + 3 * ("alone" in f), "160000" in f, f)
    Q = sorted((os.path.basename(f)[:-5] for f in glob.glob(OLD + "/*.json")), key=rank); print("%d runs" % len(Q), flush=True)

    def go(n):
        p = "%s/runs/%s.json" % (BOX, n)
        if os.path.exists(p): return
        q = n.split("_"); nm = q[-1] == "nomeet"; q = q[:-1] if nm else q; a = [q[0], q[1], "_".join(q[2:-2]), q[-2], q[-1][1:]] + ["nomeet"] * nm
        t = time.time(); e = {**os.environ, **{k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}}
        c = subprocess.call([sys.executable, "-W", "ignore", "-B", os.path.abspath(__file__), "one", *a[:5], p] + a[5:], stdout=open("%s/logs/%s.log" % (BOX, n), "w"), stderr=subprocess.STDOUT, env=e)
        print("%s %s, %.0f s, exit %d" % (time.strftime("%H:%M"), n, time.time() - t, c), flush=True)
    list(ThreadPoolExecutor(lanes).map(go, Q)); print("QUEUE DONE", flush=True)


def read():
    fs = sorted(glob.glob(BOX + "/runs/*.json")); tot = dict(n=0, same=0, held_calls=0, held_at_cap=0, most=0, middle_at_cap=0); rows = []
    for f in fs:
        r = json.load(open(f)); c = r["caps"]; g = r.get("against_graded", {}); tot["n"] += 1; tot["same"] += bool(g.get("same_in_every_number"))
        tot["held_calls"] += c["held_calls"]; tot["held_at_cap"] += c["held_at_cap"]; tot["most"] = max(tot["most"], c["held_most_passes"]); tot["middle_at_cap"] += c["middle_at_cap"]
        rows.append((os.path.basename(f)[:-5], c["held_most_passes"], c["held_at_cap"], c["middle_at_cap"], g.get("same_in_every_number"), g.get("worst_inner_mass_gap", float("nan"))))
    print("%-34s %6s %7s %7s %6s %9s" % ("run", "passes", "held@cap", "mid@cap", "same", "gap"))
    for q in rows: print("%-34s %6d %7d %7d %6s %9.1e" % q)
    print("\nruns counted: %(n)d of 104 | the same as the graded run in every number: %(same)d" % tot)
    print("held loop: %(held_calls)d calls, %(held_at_cap)d stopped at the cap of 500 passes, most passes in any call: %(most)d" % tot)
    print("middle loop: %(middle_at_cap)d calls stopped at the cap of 100 passes" % tot)


if __name__ == "__main__":
    a = sys.argv
    if len(a) > 7 and a[1] == "one": one(a[2:7] + a[8:], a[7])
    elif len(a) > 2 and a[1] == "queue": queue(int(a[2]))
    elif len(a) > 1 and a[1] == "read": read()
    else: sys.exit(__doc__)
