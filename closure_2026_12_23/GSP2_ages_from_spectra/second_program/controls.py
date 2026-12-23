#!/usr/bin/env python3
"""GSP2, blind second program: controls 1 to 6. Real discs, sizes, colours and ages; MADE-UP speeds only. No real speed is read.
python3 -B controls.py fashi|alfalfa 1|2|3|4|5|6      one control
python3 -B controls.py join                            pass or fail, written to controls.json
Third version; why, stands in PLAN.md. The first (controls_v1/) took one false trend, made from the real ages, off every made-up sample. For shuffled ages that is
the wrong one, and control 5 failed for that reason alone. Now each made-up sample is treated as the real one is: its own false trends (controls_v2/), from masses drawn in before the blur (this one)."""
from common import *

M = 40
NAMES = {"1": "the law true", "2": "gas share drives, -0.063", "3": "age drives", "4": "red stars heavier by 1.5 dex per mag, the law true", "5": "ages shuffled, age drives", "6": "age effect 0.27 per unit"}


def shuffle(t, rng, block=25):
    """ages changed about among discs next to each other in ordinary mass"""
    u = dict(t)
    i = np.flatnonzero(t["use"])
    i = i[np.argsort(t["mb"][i])]
    u["d"], u["ed"] = t["d"].copy(), t["ed"].copy()
    for a in range(0, len(i), block):
        j = i[a:a + block]
        p = rng.permutation(j)
        u["d"][j], u["ed"][j] = t["d"][p], t["ed"][p]
    return u


def driver(t, c, rng):
    q = t["use"]
    if c == "2":
        return lambda u: -0.063 * u["x"], 0.0
    if c == "6":
        return lambda u: 0.27 * u["d"], 0.0
    if c in ("3", "5"):
        o = []
        for _ in range(20):                                            # how true age goes with blurred gas share at one mass
            u = dict(t, id=t["d"].copy())
            u = fake(u, "law", A0["canonical"], rng)
            k = u["use"]
            o.append(Design(u["mb"][k], {"B0": (u["x"][k],)}).one("B0", u["id"][k])[0])
        k = -0.063 / np.mean(o)
        return lambda u: k * (u["d"] - 1.3), k
    return None, 0.0


def one(which, c):
    si = ("fashi", "alfalfa").index(which)
    t = load(which)
    a0 = A0["canonical"]
    rng = rng_for(3, si, int(c))
    dr, k = driver(t, c, rng)
    O, F = [], []
    for _ in range(M):
        u = fake(t, "law", a0, rng, drive=dr, heavier=1.5 if c == "4" else 0.0, more=0.05 if c in ("3", "5") else 0.0)
        if c == "5":
            u = shuffle(u, rng)
        ft = false_trend(u, "law", a0, rng)[0]                        # as for a real sample: made from the discs as they are seen
        F.append(ft)
        O.append(judge(u, "law", a0, ft, rng, 200))
    ft, se = np.mean(F, 0), np.std(F, 0)
    b = np.array([o["b"] for o in O])
    say = Say()
    w1, w2 = [o["first"] for o in O], [o["second"] for o in O]
    cnt = lambda w: {a: w.count(a) for a in sorted(set(w))}
    say(f"{which}, control {c}: {NAMES[c]}" + (f" (slope {k:+.3f} per unit of Dn4000)" if c in ("3", "5") else ""))
    say("  false trends taken off, mean and spread of the 40: " + " ".join(f"{w} {ft[i]:+.4f}+-{se[i]:.4f}" for i, w in enumerate(WANT)))
    say("  mean of 40: " + " ".join(f"{w} {b[:, i].mean():+.4f} (one sample scatters by {b[:, i].std():.4f})" for i, w in enumerate(WANT)) + f"; T mean {np.mean([o['T'] for o in O]):+.2f}, its 2.5 and 97.5 points {np.mean([o['T_lo'] for o in O]):+.2f} {np.mean([o['T_hi'] for o in O]):+.2f}")
    say("  mean errors: chance " + " ".join(f"{np.mean([o['chance'][i] for o in O]):.4f}" for i in range(5)) + "; full " + " ".join(f"{np.mean([o['full'][i] for o in O]):.4f}" for i in range(5)) + f"; A without the age entry {np.mean([o['noage'][3] for o in O]):.4f}")
    say(f"  first words {cnt(w1)}; second words {cnt(w2)}; gate missed in {sum(o['gate'] != 'ok' for o in O)}")
    R = dict(which=which, control=c, slope=k, false=ft, mean=b.mean(0), scatter=b.std(0), first=cnt(w1), second=cnt(w2))
    if c == "1":
        R["ok"] = bool(all(abs(R["mean"][i]) <= (0.03 if i in (3, 4) else 0.01) for i in range(5)))
    if c == "2":
        R["ok"] = bool(w1.count("PASSENGER OF AGE") == 0 and w1.count("AGE DOES NOT CARRY IT") >= 34)
    if c == "3":
        R["ok"] = bool(sum(w in ("PASSENGER OF AGE", "AGE TAKES A PART") for w in w1) >= 36 and w1.count("AGE DOES NOT CARRY IT") == 0)
    if c == "4":
        R["ok"] = bool(sum(w != "AGE SPEAKS BEYOND STAR MASSES" for w in w2) >= 38)
    if c == "5":
        n = sum(abs(o["b"][3]) <= 3 * o["chance"][3] for o in O)
        R["ok"] = bool(n >= 38)
        say(f"  A within 3 chance errors of zero in {n} of 40")
    if "ok" in R:
        say(f"  {'PASS' if R['ok'] else 'FAIL'}")
    say.save(f"control_{which}_{c}", R)


def join():
    R, L = {}, []
    for w in ("fashi", "alfalfa"):
        R[w] = {}
        for c in "123456":
            q = json.load(open(os.path.join(HERE, f"control_{w}_{c}.json")))
            R[w][c] = q.get("ok")
            L.append(f"{w:8s} control {c} {NAMES[c]:52s} {'printed, no mark' if q.get('ok') is None else 'PASS' if q['ok'] else 'FAIL'}")
    s = Say()
    [s(a) for a in L]
    s.save("controls", R)


if __name__ == "__main__":
    join() if sys.argv[1] == "join" else one(sys.argv[1], sys.argv[2])
