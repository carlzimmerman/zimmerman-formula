"""OWH8's grader. FROZEN_CRITERIA.md, sections 3 and 5; python3 -B owh8.py grade."""
import os
import re

import owh3
import owh8


def load(n):
    p = os.path.join(owh8.RUNS, n + ".txt")
    h = os.path.join(owh8.RUNS, n + "_half.txt")
    if os.path.exists(h) and "\nRUN" in open(h).read():
        p = h
    if not os.path.exists(p) or "\nRUN" not in open(p).read():
        return None
    s = open(p).read()
    z = s[s.index("\nRUN"):]
    g = lambda k: re.search(r"\b%s=(\S+)" % k, z)[1]
    r = {k: float(g(k)) for k in ("worst", "at", "edge", "farmost", "stray", "fells", "joins", "cross", "back", "held", "brk")}
    r["lm"], r["others"] = ([float(x) for x in g(k).split(",")] for k in ("lm", "others"))
    L = [l for l in s.split("\n") if l.startswith("t ")]
    r["stray"] = max(abs(r["stray"]), max(abs(float(re.search(r"strays (\S+)", l)[1])) for l in L))
    r["ok"] = max(abs(x) for x in r["lm"][:10]) <= .1
    r["left"] = L[-1].split()[5:7]
    r["half"] = p == h
    T = [(float(l.split()[1]), float(l.split()[3]), min(int(l.split()[5]), int(l.split()[6])), [float(x) for x in l.split("miss")[1].split()]) for l in L]
    r["T"] = T
    r["first"] = min((T[i][0] for i in range(1, len(T) - 1) if T[i][1] <= min(q[1] for q in T[:i + 1]) and any(q[1] > T[i][1] for q in T[i + 1:])), default=0)
    n0 = T[0][2]
    r["gone"] = next((q[0] for q in T if q[2] <= .05 * n0), None)
    return r


def clock(r, M, a0):
    """Andromeda's clock (OWH7, D5): mean miss at the radii from 14 to 40 kpc, 1.75 to 2.25 Gyr after the first close pass"""
    if M != "1e11":
        return None
    R = float({"9.3603e-11": 155.2, "1.1312e-10": 140.9}[a0])
    rm = [2 * (R / 4) ** (g / 9.) for g in range(10)]
    I = [g for g in range(10) if 14 <= rm[g] <= 40]
    W = [q[3] for q in r["T"] if r["first"] + 1.74 <= q[0] <= r["first"] + 2.26]
    return sum(w[g] for w in W for g in I) / len(W) / len(I) if W else None


def grade():
    O = []
    say = lambda s: (O.append(s), print(s))
    say("OWH8: a bigger halo lies lower in energy; warmth never pays. Information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; alpha set by hand; footings never pooled")
    for n in owh8.jobs("known"):
        a, b = os.path.join(owh8.RUNS, n + ".txt"), os.path.join(owh8.owh7.RUNS, n[6:] + ".txt")
        A = open(a).read().split("\n") if os.path.exists(a) else []
        B = open(b).read().split("\n")
        cut = lambda L: [re.sub(r" undone=\S+ back=\S+ held=\S+ fells=\S+", "", l) for l in L if l]
        k = len(cut(A)) - (0 if any(l.startswith("RUN") for l in A) else 1)
        say("known    %-24s %s" % (n, "not run" if k < 2 else "%s: %d of %d printed lines the same as OWH7's" % ("PASS" if cut(A)[:k] == cut(B)[:k] else "FAIL", sum(x == y for x, y in zip(cut(A)[:k], cut(B))), len(cut(B)))))
    for n in owh8.jobs("lone"):
        r = load(n)
        say("known    %-24s %s" % (n, "%s worst %+.3f at %.1f kpc, energy strays %.4f" % ("PASS" if max(abs(z) for z in r["lm"][:10]) <= .05 else "FAIL", r["worst"], r["at"], r["stray"]) if r else "not run"))
    for n in owh8.jobs("sabotage"):
        r = load(n)
        say("sabotage %-24s %s" % (n, "%s worst %+.3f at %.1f kpc, bits left %s/%s, strays %.4f" % ("OFF, as it must" if not r["ok"] else "FAIL", r["worst"], r["at"], *r["left"], r["stray"]) if r else "not run"))
    word = {}
    for f, a0 in owh3.FT.items():
        H = {}
        for M in owh3.MASS:
            c = {"yes": [], "no": [], "none": [], "open": []}
            for h in owh8.SHARE:
                for q in owh8.FALL:
                    k = "%s_%s_%s_%s" % (f, M, h, q)
                    r, j = load("size_" + k), load("joint_" + k)
                    if not r or not j:
                        c["open"].append((h, q))
                        say("  %-34s rule: %s; control: %s" % (k, "%s %+.3f" % ("on the law" if r["ok"] else "OFF", r["worst"]) if r else "not in", "%s %+.3f" % ("on the law" if j["ok"] else "OFF", j["worst"]) if j else "not in"))
                        continue
                    bad = r["stray"] >= .05 or j["stray"] >= .05 or r["fells"] >= .01
                    z = "none" if bad or not j["ok"] else "yes" if r["ok"] else "no"
                    c[z].append((h, q))
                    K = clock(r, M, a0)
                    say("  %-34s %s %+.3f at %.0f, edge %+.2f; control %s %+.3f at %.0f, edge %+.2f; %s| bits left %s/%s (95 per cent over at %s Gyr), cores %.0f kpc apart at most in the last Gyr, strays %.4f / %.4f, warmth fallen %.5f, way back payable %.0f of %.0f, breaks %.0f, held %.0f%s%s"
                        % (k, "on the law" if r["ok"] else "OFF", r["worst"], r["at"], r["edge"], "on the law" if j["ok"] else "OFF", j["worst"], j["at"], j["edge"], "NO READING " if z == "none" else "", *r["left"], r["gone"], r["farmost"], r["stray"], j["stray"], r["fells"], r["back"], r["cross"], r["brk"], r["held"],
                           "; clock %+.3f" % K if K is not None else "", "; half step" if r["half"] or j["half"] else ""))
            n = len(c["yes"]) + len(c["no"])
            H[M] = None if c["open"] and len(c["no"]) < 2 else False if len(c["no"]) >= 2 else True if n >= 6 else None
            say("  %s %s: %d on the law, %d off, %d without a reading, %d not in: %s" % (f, M, len(c["yes"]), len(c["no"]), len(c["none"]), len(c["open"]), {True: "HOLDS", False: "DOES NOT", None: "not all in" if c["open"] else "NO READING"}[H[M]]))
            H[M, "open"] = bool(c["open"])
        v = [H[M] for M in owh3.MASS]
        w = "not all run" if any(H[M, "open"] and H[M] is None for M in owh3.MASS) else "THE TWO BECOME ONE" if all(v) else "THEY DO NOT" if v == [False, False] else "NO WORD" if None in v else "ONE MASS ONLY (%s)" % [M for M in owh3.MASS if H[M]][0]
        word[f] = w
        say("WORD part A, %s: %s; one program" % (f, w))
    for s in ("a1.5", "a6"):
        for n in owh8.jobs(s):
            r = load(n)
            say("row %-36s %s" % (n, "%s %+.3f at %.0f, bits left %s/%s, strays %.4f" % ("on the law" if r["ok"] else "OFF", r["worst"], r["at"], *r["left"], r["stray"]) if r else "not in"))
    open(os.path.join(owh8.HERE, "owh8.out"), "w").write("\n".join(O) + "\n")
