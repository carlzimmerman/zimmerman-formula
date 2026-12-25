"""SZE1, beside, no vote (DEPARTURES.md D3): the main runs at histories 0.4, 0.25, 0.6 once more with two more counters, so that the share of broken charge that had never belonged is a true share.
The inherited counter NBRK adds one mass per breaking meeting, and one meeting can break two bits. Nothing in the law, the draws or the runs is changed: every run has to come back in every stored digit.
python3 -W ignore -B sze1_beside.py N   ->  _external_data/sze1/beside/*.json.  Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); __file__ = os.path.join(HERE, "sze1_lib.py"); src = open(__file__).read()
def r1(s, a, b): assert s.count(a) == 1, (s.count(a), a); return s.replace(a, b)
src = r1(src, "COST = 0, PAIDM = 0;\n", "COST = 0, PAIDM = 0, BBR = 0, NHMAX = 0;\n"); src = r1(src, "{ NHALO -= m[i]; CSET; }", "{ NHALO -= m[i]; BBR += m[i]; CSET; }"); src = r1(src, "NHALO += m[i]; } CSET; }", "NHALO += m[i]; } if (NHALO > NHMAX) NHMAX = NHALO; CSET; }")
src = r1(src, "extern double HELD, UNB, COST, PAIDM;", "extern double HELD, UNB, COST, PAIDM, BBR, NHMAX;"); src = r1(src, "HELD = UNB = COST = PAIDM = 0;", "HELD = UNB = COST = PAIDM = BBR = NHMAX = 0;"); src = r1(src, '"NHALO", "CNOW")', '"NHALO", "CNOW", "BBR", "NHMAX")')
src = r1(src, '"cl_sze1.dylib"', '"cl_sze1b.dylib"'); src = r1(src, '"gal_sze1.dylib"', '"gal_sze1b.dylib"')
exec(compile(src, __file__, "exec")); OUTD = BIG + "/beside"; os.makedirs(OUTD, exist_ok=True); LAW = dict(k=75., wb=900., graze=.15)
J = [(f, k, e) for e in (.25, .4, .6) for k in ("xcop", "clash", "group1", "group2") for f in ("canonical", "alt")]
def job(a):
    p = OUTD + "/%s_%s_%g.json" % a; old = json.load(open(BIG + "/cl/%s_%s_%g_main.json" % a))
    if not os.path.exists(p): z = json.loads(json.dumps(cluster(a[1], a[0], a[2], **LAW))); json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    z = json.load(open(p)); bad = [k for k in old if k != "sec" and old[k] != z.get(k)]; return a, z, bad
if __name__ == "__main__":
    if sys.argv[1] == "one": job((sys.argv[2], sys.argv[3], float(sys.argv[4]))); sys.exit()
    import subprocess; from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(int(sys.argv[1])) as ex: list(ex.map(lambda a: subprocess.run([sys.executable, "-W", "ignore", "-B", os.path.join(HERE, "sze1_beside.py"), "one", a[0], a[1], "%g" % a[2]], check=True), J))
    for a in J: _, z, bad = job(a); print("%-10s %-7s %-5g %s | broken %.3e, of it never belonged %.3f | most that belonged at one time %.2e, at the end %.2e | meetings' mass %.3e" % (*a, "every digit" if not bad else "DIFFERENT " + ",".join(bad), z["unb"] + z["bbr"], z["unb"] / (z["unb"] + z["bbr"]), z["nhmax"], z["nhalo"], z["nbrk"]), flush=True)
