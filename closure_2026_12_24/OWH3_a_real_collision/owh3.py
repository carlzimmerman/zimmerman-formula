"""OWH3: two halos on a real orbit in three dimensions, under OWH2's law, no energy given by hand. FROZEN_CRITERIA.md and DEPARTURES.md.

    python3 -B owh3.py build [free|grown]
    python3 -B owh3.py run SETS [WORKERS]     SETS: known,control,sabotage,vote,cold,bits,rest,gas,free,freecontrol (joined by commas); runs already in are left alone
    python3 -B owh3.py grade                  writes owh3.out

Runs are kept in _external_data/owh3/runs, one text file each. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import re
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

HERE = os.path.dirname(os.path.abspath(__file__))
E = os.path.join(HERE, "..", "..", "_external_data", "owh3")
RUNS = os.path.join(E, "runs")
EXE = os.path.join(E, "owh3_vote")  # built from commit b18a41b06b; the vote and its rows
EXG = os.path.join(E, "owh3_grown")  # D13: the same with the warmth of grown halos laid in
EXF = os.path.join(E, "owh3_free")  # addendum A: the same with heat that runs freely
FT = {"canonical": "9.3603e-11", "alt": "1.1312e-10"}
MASS = ["1e10", "1e11"]
ORB = {"head_on": "rp=0 seed=1", "tenth_1": "rp=.1 seed=2", "tenth_2": "rp=.1 seed=3", "fifth": "rp=.2 seed=4"}
ROWS = {"cold": "uf=0", "bits": "nc=8000 ns=8000", "rest": "rest=.333333"}
FREE = {"free": "free=1"}
WARM = "uf=.8"  # D12, a row beside, the light pair only


def jobs(s):
    o = {}
    if s == "gas":
        for n in (4000, 8000, 16000):
            o["gas_%d" % n] = "test=1 nc=%d" % n
        o["slope_one"] = "test=2 mb=1e11 one=1 nc=1000"
        o["slope_two"] = "test=2 mb=1e11 rp=1 nc=1000"
        o["slope_far"] = "test=2 mb=1e11 rp=4 nc=1000"
        return o
    if s == "grown":
        return {**{n.replace("vote", "grown", 1): z + " prof=1" for n, z in jobs("vote").items() if "_1e10_" in n}, **{"growncontrol_%s_1e10" % f: "tend=6.5 tr=.25 mb=5e9 a0=%s one=1 prof=1" % a for f, a in FT.items()}}
    if s == "warm":
        return {n.replace("vote", "warm", 1): z + " " + WARM for n, z in jobs("vote").items() if "_1e10_" in n}
    for f, a in FT.items():
        for m in MASS:
            b = "tend=6.5 tr=.25 mb=%s a0=%s " % (m, a)
            t = "%s_%s" % (f, m)
            if s == "vote" or s in ROWS or s in FREE:
                for q, r in ORB.items():
                    o["%s_%s_%s" % (s, t, q)] = b + r + (" resp=1" if m == "1e11" and (q == "head_on" or s in FREE) else "") + (" " + {**ROWS, **FREE}.get(s, "") if s != "vote" else "")
            elif s in ("control", "freecontrol"):
                o[s + "_" + t] = b + "one=1" + (" free=1" if s == "freecontrol" else "")
            elif f == "canonical":
                o["%s_%s" % (s, t)] = b + ORB["tenth_1"] + (" notouch=1" if s == "known" else " nojoin=1")
    return o


def one(j):
    n, a = j
    p = os.path.join(RUNS, n + ".txt")
    if os.path.exists(p) and re.search(r"^(RUN|GAS|SLOPE)", open(p).read(), re.M):
        return
    with open(p, "w") as g:
        subprocess.run([EXG if "prof=1" in a else EXF if "free=1" in a else EXE] + a.split(), stdout=g, stderr=subprocess.STDOUT)
    print(n, "in", flush=True)


def load(n):
    p = os.path.join(RUNS, n + ".txt")
    s = open(p).read() if os.path.exists(p) else ""
    q = re.search(r"^RUN R=(\S+) OK=(\d) worst=(\S+) at=(\S+) edge=(\S+) .*?minor=(\S+) .*?joins=(\d+) cross=(\d+) soft=(\d+) brk=(\d+) stray=(\S+) lm=(\S+)(?: others=(\S+))?", s, re.M)
    if not q:
        return None
    L = [l for l in s.split("\n") if l.startswith("t ")]
    st = [abs(float(re.search(r"strays (\S+)", l)[1])) for l in L]
    mo = [float(re.search(r"momentum (\S+)", l)[1]) for l in L]
    lm = [float(z) for z in q[12].split(",")]
    w = max(lm[:10], key=abs)
    return dict(ok=all(abs(z) <= .1 for z in lm[:10]), worst=w, at=float(q[4]), edge=lm[10], lm=lm, stray=max(st + [abs(float(q[11]))]), mom=max(mo), broke=int(q[10]), joins=int(q[7]), minor=float(q[6]), others=[float(z) for z in q[13].split(",")] if q[13] else None,
                left=re.search(r"marks (\d+) (\d+)", L[-1]).groups())


def grade():
    O = []
    say = lambda s: (O.append(s), print(s))
    say("OWH3: two halos on a real orbit in three dimensions. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled")
    good = True
    for n in jobs("gas"):
        p = os.path.join(RUNS, n + ".txt")
        s = open(p).read().strip().split("\n")[-1] if os.path.exists(p) else "not run"
        q = re.search(r"textbook (\S+)", s) or re.search(r"worst (\S+?),", s)
        ok = bool(q) and (abs(float(q[1]) - 1) < .03 if n[:5] != "slope" else float(q[1]) < 1e-3)
        good &= ok
        say("known  %-22s %s  %s" % (n, "PASS" if ok else "FAIL", s))
    for n in jobs("known"):
        r = load(n)
        ok = bool(r) and r["stray"] < .03 and r["mom"] < 1
        good &= ok
        say("known  %-22s %s  %s" % (n + ", no touches", "PASS" if ok else "FAIL", "energy strays %.4f, momentum %.4f km/s" % (r["stray"], r["mom"]) if r else "not run"))
    for n in jobs("sabotage"):
        r = load(n)
        ok = bool(r) and not r["ok"]
        good &= ok
        say("sabotage %-20s %s  %s" % (n[9:], "OFF, as it must" if ok else "FAIL", "worst %+.3f at %.0f kpc" % (r["worst"], r["at"]) if r else "not run"))
    for f in FT:
        ctl = True
        for m in MASS:
            r = load("control_%s_%s" % (f, m))
            ok = bool(r) and max(abs(z) for z in r["lm"][:10]) <= .05
            ctl &= ok
            say("%-9s control %s %s  %s" % (f, m, "PASS" if ok else "FAIL", "worst %+.3f at %.0f kpc, energy strays %.4f" % (r["worst"], r["at"], r["stray"]) if r else "not run"))

        def word(s):
            h = {}
            full = True
            for m in MASS:
                k = 0
                T = []
                for q in ORB:
                    r = load("%s_%s_%s_%s" % (s, f, m, q))
                    if not r:
                        full = False
                        T.append("%s: not run" % q)
                        continue
                    k += r["ok"]
                    T.append("%s %+.3f at %.0f%s (edge %+.2f, of it from bits that never went over %s, strays %.3f, broke %d, left %s/%s)" % (q, r["worst"], r["at"], "" if r["ok"] else " OFF", r["edge"], "%+.3f" % r["others"][r["lm"].index(r["worst"])] if r["others"] else "not printed", r["stray"], r["broke"], *r["left"]))
                    if r["stray"] >= .05:
                        T[-1] += " ENERGY LOST"
                        if s in ("vote", "free"):
                            h["bad"] = 1
                h[m] = k >= 3
                say("%-9s %-5s %s  %d of 4 on the law  %s" % (f, s, m, k, "; ".join(T)))
            w = "A REAL COLLISION MAKES ONE HALO" if all(h[m] for m in MASS) else "IT DOES NOT" if not any(h[m] for m in MASS) else "ONE MASS ONLY (%s)" % [m for m in MASS if h[m]][0]
            return ("NO WORD" if "bad" in h else w) if full else "not all run"
        w = word("vote")
        turn = []
        for s in ROWS:
            z = word(s)
            if z == "not all run":
                turn.append(s + " not all run")
            elif z != w:
                turn.append("%s: %s" % (s, z))
        L3 = [load("vote_%s_%s_%s" % (f, m, q)) for m in MASS for q in ORB]
        off = [r for r in L3 if r and not r["ok"] and r["others"]]
        far = [float(re.search(r" far=(\S+)", open(os.path.join(RUNS, "vote_%s_1e11_%s.txt" % (f, q))).read())[1]) for q in ORB if load("vote_%s_1e11_%s" % (f, q))]
        say("%-9s heavy pair, distance of the two galaxies over the last billion years: %s kpc" % (f, ", ".join("%.0f" % z for z in far)))
        say("%-9s of %d runs off the law, in %d more than half of the worst miss is weight of bits that never went over" % (f, len(off), sum(r["others"][r["lm"].index(r["worst"])] > .5 * abs(r["worst"]) for r in off)))
        for b in ("warm", "grown"):  # D12, D13: beside, no vote
            q = [(o, load("%s_%s_1e10_%s" % (b, f, o))) for o in ORB]
            if any(r for _, r in q):
                say("%-9s beside %-5s 1e10: %d on the law of %d in; %s" % (f, b, sum(r["ok"] for _, r in q if r), sum(bool(r) for _, r in q), "; ".join("%s %+.3f at %.0f, left %s/%s, strays %.4f" % (o, r["worst"], r["at"], *r["left"], r["stray"]) if r else o + ": not in" for o, r in q)))
        r = load("growncontrol_%s_1e10" % f)
        if r:
            say("%-9s beside grown, one halo of 5e9 alone: worst %+.3f at %.0f kpc" % (f, r["worst"], r["at"]))
        if load("free_%s_1e10_head_on" % f):
            fc = [load("freecontrol_%s_%s" % (f, m)) for m in MASS]
            fk = all(r and max(abs(z) for z in r["lm"][:10]) <= .05 for r in fc)
            z = word("free")
            say("ADDENDUM A %s: %s; lone halos with free heat %s" % (f, {"A REAL COLLISION MAKES ONE HALO": "WITH FREE HEAT ONE HALO", "IT DOES NOT": "NOT EVEN THEN"}.get(z, z) if fk or z == "not all run" else "NO WORD (lone halos)", ", ".join("%+.3f" % r["worst"] if r else "not run" for r in fc)))
        say("WORD %s: %s%s; one program" % (f, w if good and ctl else "NO WORD (a known answer or the control fails or is not in; the vote alone would say: %s)" % w, ", rows that differ: " + "; ".join(turn) if turn else ""))
    open(os.path.join(HERE, "owh3.out"), "w").write("\n".join(O) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "build":
        os.makedirs(RUNS, exist_ok=True)
        subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-w", "-I", os.path.join(HERE, "..", "..", "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-o", {"free": EXF, "grown": EXG}.get(sys.argv[2] if len(sys.argv) > 2 else "", EXE), os.path.join(HERE, "owh3.c"), "-lm"], check=True)
    elif sys.argv[1] == "run":
        J = [j for s in sys.argv[2].split(",") for j in jobs(s).items()]
        with ThreadPoolExecutor(int(sys.argv[3]) if len(sys.argv) > 3 else 8) as p:
            list(p.map(one, J))
    else:
        grade()
