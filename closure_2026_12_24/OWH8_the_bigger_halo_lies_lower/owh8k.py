"""OWH8, departure D11: every fall again with its places kept, and a look for calm charge packed tighter than the law allows.

    python3 -B owh8k.py build
    python3 -B owh8k.py run [WORKERS]
    python3 -B owh8k.py grade          writes owh8k.out

The program is owh8.c with one more thing: at every printed time it writes out where all bits are. Falls that are not head on: a quarter of every step; their controls: half of it; head-on falls and their controls: the full step.
A ball of calm charge of radius 1.5 to 20 kpc, with at least 30 bits, its middle more than 10 kpc from both cores, cannot have an own pull of more than 1.5 a0 by the law (its push grows without limit near a0). KNOTS is the share of all calm charge that lies in such balls, mean over the printed times of the last billion years. At 0.05 or more the fall, or its control, gives no reading.
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import os
import re
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import owh8
import owh3

D = os.path.join(owh8.E, "snaps")
EXE = os.path.join(owh8.E, "owh8k")
STEP = {"": "", "half": " h=2.5e-4 eta=.15 hmin=1e-5", "quarter": " h=1.25e-4 eta=.075 hmin=5e-6"}
BALLS = (1.5, 2, 3, 5, 8, 12, 20)
LINE, SHARE, CLEAR, FEWEST = 1.5, .05, 10, 30
DUMP = r"""if(show){{static FILE*df=0;static float fb[NM][8];if(!df)df=fopen(getenv("SNAP"),"wb");if(!df){printf("no snap\n");return 9;}double hd[14]={tt,(double)N,c[1][0],c[1][1],c[1][2],c[2][0],c[2][1],c[2][2],sc[0],sc[1],sc[2],RL,(double)anc[1],(double)anc[2]};fwrite(hd,8,14,df);for(int i=0;i<N;i++){for(int d=0;d<3;d++){fb[i][d]=x[i][d];fb[i][3+d]=v[i][d]/KMS;}fb[i][6]=m[i];fb[i][7]=t[i]*10+k[i];}fwrite(fb,32,N,df);fflush(df);}books(o);"""


def step(n):
    return "" if n.endswith("head_on") else "quarter" if n.startswith("size") else "half"


def build():
    s = open(os.path.join(owh8.HERE, "owh8.c")).read()
    assert s.count("if(show){books(o);") == 1
    c = os.path.join(owh8.E, "owh8k.c")
    open(c, "w").write(s.replace("if(show){books(o);", DUMP))
    subprocess.run(["clang", "-O3", "-mcpu=native", "-ffast-math", "-w", "-I", os.path.join(owh8.HERE, "..", "..", "closure_2026_12_23", "GWP14B_blind_drag_and_breaking"), "-o", EXE, c, "-lm"], check=True)


def names():
    J = {**owh8.jobs("size"), **owh8.jobs("joint")}
    return dict(sorted(J.items(), key=lambda j: (j[0].endswith("head_on"), j[0].startswith("joint"), "rest" in j[0], "1e11" in j[0])))


def one(j):
    n, a = j
    p = os.path.join(D, n + ".txt")
    if os.path.exists(p) and "\nRUN" in open(p).read():
        return
    with open(p, "w") as f:
        subprocess.run([EXE] + (a + STEP[step(n)]).split(), stdout=f, stderr=subprocess.STDOUT, env={**os.environ, "SNAP": os.path.join(D, n + ".snap")})
    print(time.strftime("%H:%M"), n, "in", flush=True)


def frames(n):
    import numpy as np
    b, o = open(os.path.join(D, n + ".snap"), "rb").read(), 0
    while o + 112 <= len(b):
        h = np.frombuffer(b, "f8", 14, o)
        N = int(h[1])
        o += 112
        if o + 32 * N > len(b):
            return
        yield h, np.frombuffer(b, "f4", 8 * N, o).reshape(N, 8).astype(float)
        o += 32 * N


def knots(h, f, a0):
    """share of the calm charge in balls the law forbids; the strongest own pull on any ball's surface away from the cores, in a0"""
    import numpy as np
    from scipy.spatial import cKDTree
    q = f[:, 7] // 10 == 1
    x, m = f[q, :3], f[q, 6][0]
    far = np.minimum(*(np.linalg.norm(x - c, axis=1) for c in (h[2:5], h[5:8])))
    a, T, top, ins = a0 * 3.15576e16 ** 2 / 3.08568e19, cKDTree(x), 0, np.zeros(len(x), bool)
    for r in BALLS:
        n = T.query_ball_point(x, r, return_length=True)
        P = 4.49852e-6 * n * m / r ** 2 / a
        ok = (n >= FEWEST) & (far > CLEAR)
        if ok.any():
            top = max(top, P[ok].max())
        J = ok & (P > LINE)
        if J.any():
            ins |= cKDTree(x[J]).query(x)[0] <= r
    return ins.mean(), top


def read(n, a0):
    import numpy as np
    p = os.path.join(D, n + ".txt")
    if not os.path.exists(p) or "\nRUN" not in open(p).read():
        return None
    s = open(p).read()
    z = s[s.index("\nRUN"):]
    lm = [float(x) for x in re.search(r"\blm=(\S+)", z)[1].split(",")]
    r = {"worst": max(lm[:10], key=abs), "edge": lm[10], "ok": max(abs(x) for x in lm[:10]) <= .1}
    r["stray"] = max(abs(float(x)) for x in re.findall(r"strays (\S+)", s) + re.findall(r"\bstray=(\S+)", z))
    r["fells"] = float(re.search(r"\bfells=(\S+)", z)[1])
    K = [(h[0],) + knots(h, f, a0) for h, f in frames(n)]
    e = K[-1][0]
    r["knots"], r["top"] = np.mean([k[1] for k in K if k[0] > e - 1.01]), max(k[2] for k in K)
    r["ever"] = max(k[1] for k in K)
    return r


def grade():
    O = []
    say = lambda s: (O.append(s), print(s, flush=True))
    say("OWH8, D11: the falls again, finer steps, with a look for calm charge packed tighter than the law allows. After the fact. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; alpha set by hand; footings never pooled")
    for f, a0 in owh3.FT.items():
        H = {}
        for M in owh3.MASS:
            c = {"yes": 0, "no": 0, "none": 0, "open": 0}
            for h in owh8.SHARE:
                for q in owh8.FALL:
                    k = "%s_%s_%s_%s" % (f, M, h, q)
                    r, j = (read(s + k, float(a0)) for s in ("size_", "joint_"))
                    if not r or not j:
                        c["open"] += 1
                        say("  %-34s not in" % k)
                        continue
                    why = [w for w, b in (("energy strays", max(r["stray"], j["stray"]) >= .05), ("warmth paid", r["fells"] >= .01), ("knots", r["knots"] >= SHARE), ("knots in the control", j["knots"] >= SHARE), ("the control is off", not j["ok"])) if b]
                    c["none" if why else "yes" if r["ok"] else "no"] += 1
                    T = lambda r: "%s %+.3f, edge %+.2f, strays %.4f, knots %.3f (ever %.3f, own pull up to %.1f a0)" % ("on the law" if r["ok"] else "OFF", r["worst"], r["edge"], r["stray"], r["knots"], r["ever"], r["top"])
                    say("  %-34s %s; control %s%s" % (k, T(r), T(j), "; NO READING: " + ", ".join(why) if why else ""))
            H[M] = None if c["open"] else False if c["no"] >= 2 else True if c["yes"] + c["no"] >= 6 else None
            say("  %s %s: %d on the law, %d off, %d without a reading, %d not in: %s" % (f, M, c["yes"], c["no"], c["none"], c["open"], {True: "HOLDS", False: "DOES NOT", None: "not all in" if c["open"] else "NO READING"}[H[M]]))
        v = list(H.values())
        say("WORD of D11, %s: %s; one program, after the fact" % (f, "THE TWO BECOME ONE" if all(v) else "THEY DO NOT" if v == [False, False] else "NO WORD" if None in v else "ONE MASS ONLY (%s)" % [M for M in owh3.MASS if H[M]][0]))
    open(os.path.join(owh8.HERE, "owh8k.out"), "w").write("\n".join(O) + "\n")


if __name__ == "__main__":
    os.makedirs(D, exist_ok=True)
    if sys.argv[1] == "build":
        build()
    elif sys.argv[1] == "run":
        os.nice(5)
        with ThreadPoolExecutor(int(sys.argv[2]) if len(sys.argv) > 2 else 6) as p:
            list(p.map(one, names().items()))
        print("all in", flush=True)
    else:
        grade()
