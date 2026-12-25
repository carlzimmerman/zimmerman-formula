"""OWH11, the vote and its rows (FROZEN_CRITERIA.md, section 3).  python3 -W ignore -B owh11.py vote,turn,rows N   |   owh11.py grade -> owh11_grade.out / .json
The grade is SZE1's (its functions fits, grp, word are read from sze1.py). Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; alpha by hand; footings never pooled."""
import json
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from owh11_lib import *
_t = open(os.path.join(SZ, "sze1.py")).read()
_t = one(_t[:_t.index("if __name__")], "from sze1_lib import *", "from owh11_lib import *")
Z1 = dict(__file__=os.path.join(MY, "owh11.py"), __name__="sze1_grade")
exec(compile(_t, "owh11: sze1", "exec"), Z1)
fits, grp, word, agree, EE, OLD3, RE, KD, GR, LAW, G_ = (Z1[k] for k in ("fits", "grp", "word", "agree", "EE", "OLD3", "RE", "KD", "GR", "LAW", "G"))
END = "OWH11; information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled"
FO = ("canonical", "alt")
SETS = dict(  # what is put in: share of the charge in galaxies' halos, their redshift, their calm mass if fixed
    middle=lambda k: dict(s=share(k, 1.), z=1.), hard=lambda k: dict(s=share(k, 0.)),
    hard_draw=lambda k: dict(s=share(k, 0.), draw=2, seed=2), hard_fine=lambda k: dict(s=share(k, 0.), bins=2., nodes=1.5),
    all=lambda k: dict(s=1.), grp=lambda k: dict(s=share(k, 0.), N=7e12), allgrp=lambda k: dict(s=1., N=7e12))
TEXT = dict(hard_draw="HARD, another draw and seed", hard_fine="HARD, places, nodes and steps half as wide", all="all charge in galaxies' halos of today", grp="HARD's shares, halos of 7e12 Msun", allgrp="all charge in halos of 7e12 Msun")


def path(f, k, e, r):
    return BIG + "/cl/%s_%s_%g_%s.json" % (f, k, e, r)


def job(a):
    f, k, e, r = a
    t = time.time()
    z = lumpy(k, f, e, **LAW, **SETS[r](k))
    z["sec"] = time.time() - t
    json.dump(z, open(path(*a) + ".tmp", "w"))
    os.replace(path(*a) + ".tmp", path(*a))
    return a


def jobs(m):
    few = lambda r: [(f, k, e, r) for f in FO for e in OLD3 for k in KD + GR if e in RE or k in KD]
    if m == "vote":
        return sorted([(f, k, e, r) for r in ("hard", "middle") for f in FO for e in EE for k in KD + GR], key=lambda a: (a[2] not in OLD3, a[3] != "hard", a[1] in KD))
    return [a for r in (("hard_draw", "hard_fine") if m == "turn" else ("all", "grp", "allgrp")) for a in few(r)]


def ld(*a):
    return json.load(open(path(*a)))


def grade():
    LG, OUT = [], {}
    say = lambda s="": (LG.append(s), print(s, flush=True))
    known = "ALL PASS" in open(MY + "/owh11_check.out").read() and "refused, exit 1" in open(MY + "/owh11_MUTATE.out").read()
    sz = lambda f, k, e, r="main": json.load(open(T.ROOT + "/_external_data/sze1/cl/%s_%s_%g_%s.json" % (f, k, e, r)))
    say("OWH11: groups and clusters of which a part arrives in galaxies' halos and must pay to break. C in errors, plus: too light; groups: measured over model, dex, the two bodies")
    F_ = lambda v: " ".join("%+5.1f" % x for x in v)
    for f in FO:
        say("\n%s" % f)
        _, co, _ = fits(f, lambda k, e: Z1["old"](f, k, e, "ordinary"), EE)
        W = {}
        for r in ("sze1", "middle", "hard"):
            get = (lambda k, e: sz(f, k, e)) if r == "sze1" else (lambda k, e: ld(f, k, e, r))
            if r != "sze1" and not all(os.path.exists(path(f, k, e, r)) for k in KD + GR for e in EE):
                say("  %s: not all in" % r)
                continue
            w, s, h = fits(f, get, EE, co)
            gm = grp(f, get, EE)
            W[r] = w, gm, word(w, gm), {k: x[0] for k, x in s.items()}
            say("  %s: %s (clusters %s, by the stricter rule %s)" % (dict(sze1="SZE1, nobody in galaxies' halos", middle="MIDDLE", hard="HARD")[r], W[r][2], w, h))
            for R in (100., 300.):
                say("    clusters at %4.0f kpc, histories %s: %s" % (R, " ".join("%g" % e for e in EE), F_([s[e, R][0] for e in EE])))
            say("    groups: %s" % "; ".join("%g: %+.3f to %+.3f %s" % (e, min(a), max(a), "agree" if agree(a) else "miss") for e, a in zip(EE, gm)))
            if r != "sze1":
                say("    of the galaxies' charge still calm inside 100, 300, 700 kpc, history 0.4: %s" % "; ".join("%s (share %.2f) %s" % (k, get(k, .4)["lump_share"], " ".join("%.2f" % x for x in get(k, .4)["lump_calm"])) for k in KD + GR))
        fr = []
        for r in TEXT:
            if not all(os.path.exists(path(f, k, e, r)) for k in KD for e in OLD3) or not all(os.path.exists(path(f, k, e, r)) for k in GR for e in RE):
                say("  row, %s: not run" % TEXT[r])
                continue
            g2, g1 = (lambda k, e: ld(f, k, e, r)), (lambda k, e: ld(f, k, e, "hard"))
            w2, gg = G_.word(f, g2), grp(f, g2, RE)
            v2, v1 = word(w2[0], gg), word(G_.word(f, g1)[0], grp(f, g1, RE))
            if r in ("hard_draw", "hard_fine") and v2 != v1:
                fr.append(TEXT[r])
            say("  row, %-46s C at 100 | 300 kpc %s | %s; groups %s: %s (HARD on this set: %s)" % (TEXT[r], F_(w2[1]), F_(w2[2]), ", ".join("%+.2f to %+.2f" % (min(a), max(a)) for a in gg), v2, v1))
        if not {"middle", "hard"} <= set(W):
            continue
        good = "THEY STILL COME OUT"
        light = all(min(a) > .1 for r in ("middle", "hard") for a in W[r][1])
        v = "NOT EVALUABLE" if not known else good if W["middle"][2] == good == W["hard"][2] else "THEY DO NOT" if W["middle"][0] == "SHUT" or light else "IN DOUBT (%s)" % "; ".join("%s: %s" % (r.upper(), W[r][2]) for r in ("middle", "hard") if W[r][2] != good)
        OUT[f] = dict(word=v, fragile=fr, sets={r: dict(clusters=x[0], groups=x[1], word=x[2], C={"%g %g" % k: c for k, c in x[3].items()}) for r, x in W.items()})
        say("  WORD %s: %s%s; one program. SZE1 without galaxies' halos: %s" % (f, v, ", FRAGILE (%s)" % "; ".join(fr) if fr else "", W["sze1"][2]))
    say("\n" + END)
    open(MY + "/owh11_grade.out", "w").write("\n".join(LG) + "\n")
    json.dump(OUT, open(MY + "/owh11_grade.json", "w"), indent=0, default=float)


if __name__ == "__main__":
    if sys.argv[1] == "grade":
        grade()
        sys.exit()
    assert "ALL PASS" in open(MY + "/owh11_check.out").read() and "refused, exit 1" in open(MY + "/owh11_MUTATE.out").read()
    J, t, n = [a for m in sys.argv[1].split(",") for a in jobs(m) if not os.path.exists(path(*a))], time.time(), 0
    with ProcessPoolExecutor(int(sys.argv[2])) as ex:
        for z in as_completed([ex.submit(job, a) for a in J]):
            n += 1
            a = z.result()
            o = ld(*a)
            print("%3d of %d, %5.0f s | %-34s %4.0f s  K/law at 100, 200, 300, 500 kpc %s; free inside 100, 300, 700 %s; galaxies' charge still calm there %s" % (n, len(J), time.time() - t, " ".join(map(str, a)), o["sec"], " ".join("%.2f" % o["q"][j] for j in (1, 3, 4, 5)), " ".join("%.2f" % o["free"][j] for j in (0, 2, 4)), " ".join("%.2f" % x for x in o["lump_calm"])), flush=True)
    print("done")
