#!/usr/bin/env python3
"""GSP2, blind second program: the real speeds. Refuses unless the controls were run (controls.json).
python3 -B run.py base        the frozen run, both samples, both footings
python3 -B run.py rows        rows r1 to r11 and FRAGILE
python3 -B run.py mutate      real speeds, ages shuffled: must find nothing, exits 1"""
from common import *
from controls import shuffle

ROWS = {"r1": "H-delta, sign turned, for Dn4000", "r2": "half-mass size of stars and gas", "r3": "lean of the width rule not applied", "r4": "0.4 dex per mag more colour slope", "r5": "0.8 dex per mag more colour slope", "r6": "beyond 80 Mpc", "r7": "ordinary mass above 10^10.25", "r8": "ordinary mass below 10^10.25", "r9": "tilt 45 to 60", "r10": "signal to noise at least 15", "r11": "FASHI star masses from z light"}
BOTH = ("fashi", "alfalfa")
if not os.path.exists(os.path.join(HERE, "controls.json")):
    sys.exit("the controls were not run: no real speed is read")
OK = json.load(open(os.path.join(HERE, "controls.json")))


def two(row, ri):
    """both samples, both footings, for one row; None = as frozen"""
    out = {}
    for si, w in enumerate(BOTH):
        t = load(w, row)
        for fi, ft in enumerate(FEET):
            f, se = false_trend(t, "law", A0[ft], rng_for(10, si, fi, ri))
            o = judge(t, "law", A0[ft], f, rng_for(11, si, fi, ri))
            o["false_err"], o["given"] = se, guard(o, OK[w])
            out[w, ft] = o
    return out


def lanes(out, ft):
    v = [out[w, ft] for w in BOTH if out[w, ft]["vote"]]
    return lane([o["given"] for o in v]), lane([(o["first"], o["second"]) for o in v])


def base():
    say = Say()
    out = two(None, 0)
    for ft in FEET:
        say(f"== {ft}")
        for w in BOTH:
            o = out[w, ft]
            say(f"{w}: {line(o)}")
            say("  chance errors " + " ".join(f"{a:.4f}" for a in o["chance"][:5]) + "; full, all entries " + " ".join(f"{a:.4f}" for a in o["full"][:5]) + f"; A without the age entry {o['noage'][3]:.4f}")
            say("  before false trends " + " ".join(f"{a:+.4f}" for a in o["raw"][:5]) + "; false trends " + " ".join(f"{a:+.4f}+-{b:.4f}" for a, b in zip(o["false"][:5], o["false_err"][:5])))
            say(f"  A is {o['b'][3] / o['noage'][3]:+.1f} errors from zero (all entries {o['b'][3] / o['full'][3]:+.1f}); B2 {o['b'][2] / o['full'][2]:+.1f}; A2 {o['b'][4] / o['full'][4]:+.1f}, with 0.05 in place of 0.10 {o['b'][4] / o['half'][4]:+.1f}, without the entry {o['b'][4] / o['noage'][4]:+.1f}")
            say(f"  size slope beside gas and age {o['b'][5]:+.3f}; colour slope beside age {o['b'][6]:+.3f}; gas share beside size, age and colour {o['b'][7]:+.3f}; ages left at one mass and colour spread by {o['left']:.3f}")
            say("  largest entries, B2: " + ", ".join(f"{k} {v[2]:+.3f}" for k, v in sorted(o["parts"].items(), key=lambda a: -abs(a[1][2]))[:4]) + "; A: " + ", ".join(f"{k} {v[3]:+.3f}" for k, v in sorted(o["parts"].items(), key=lambda a: -abs(a[1][3]))[:4]))
            say(f"  words as measured: {o['first']}; {o['second']}. After the guard of the controls: {o['given'][0]}; {o['given'][1]}")
        a, b = lanes(out, ft)
        say(f"LANE WORD [{ft}] by the plan's guard: {a[0]}; second word {a[1]}   (without the guard: {b[0]}; {b[1]})")
    say.save("run_base", {f"{w}|{ft}": o for (w, ft), o in out.items()})


def rows():
    say = Say()
    B = json.load(open(os.path.join(HERE, "run_base.json")))
    vb = {ft: [B[f"{w}|{ft}"] for w in BOTH if B[f"{w}|{ft}"]["vote"]] for ft in FEET}
    L0 = {ft: (lane([o["given"] for o in vb[ft]]), lane([(o["first"], o["second"]) for o in vb[ft]])) for ft in FEET}
    R, fr = {}, {ft: ([], [], [], []) for ft in FEET}
    want = sys.argv[2:] or list(ROWS)
    for r in want:
        out = two(r, int(r[1:]))
        say(f"{r} {ROWS[r]}")
        for ft in FEET:
            for w in BOTH:
                o = out[w, ft]
                o0 = B[f"{w}|{ft}"]
                say(f"  [{ft:9s}] {w:7s} {line(o)}" + ("" if (o["first"], o["second"]) == (o0["first"], o0["second"]) else "   << other word than the frozen run"))
                R[f"{r}|{w}|{ft}"] = o
            a, b = lanes(out, ft)
            say(f"  [{ft:9s}] lane word {a[0]}; {a[1]}   (without the guard: {b[0]}; {b[1]})")
            R[f"{r}|lane|{ft}"] = (a, b)
    say.save("rows_" + "_".join(want) if sys.argv[2:] else "rows", R)


def join_rows():
    say = Say()
    B = json.load(open(os.path.join(HERE, "run_base.json")))
    R = {}
    for f in glob.glob(os.path.join(HERE, "rows_r*.json")):
        R.update(json.load(open(f)))
    for ft in FEET:
        v = [B[f"{w}|{ft}"] for w in BOTH if B[f"{w}|{ft}"]["vote"]]
        for lab, key in (("by the plan's guard", 0), ("without the guard", 1)):
            l0 = lane([tuple(o["given"]) if key == 0 else (o["first"], o["second"]) for o in v])
            ch = [[r for r in ROWS if R[f"{r}|lane|{ft}"][key][i] not in (l0[i], "NO VOTE")] for i in (0, 1)]
            say(f"[{ft}] {lab}: first word {l0[0]}{' FRAGILE (' + ', '.join(ch[0]) + ')' if ch[0] else ', no row changes it'}; second word {l0[1]}{' FRAGILE (' + ', '.join(ch[1]) + ')' if ch[1] else ', no row changes it'}")
    say.save("rows_join")


def mutate():
    """twenty shuffles each. Printed before and after false trends: the shuffle ties ages to LISTED masses, while the made-up samples tie them to true ones,
    so for shuffled ages the false trend itself is an artefact and the slope before it is the cleaner number"""
    say = Say()
    for si, w in enumerate(BOTH):
        t = load(w)
        for fi, ft in enumerate(FEET):
            rng = rng_for(12, si, fi)
            raw, off, ch = [], [], []
            for _ in range(20):
                u = shuffle(t, rng)
                raw.append(raw_slopes(u, "law", A0[ft])[3])
                off.append(raw[-1] - false_trend(u, "law", A0[ft], rng, 10)[0][3])
            u = shuffle(t, rng)
            ch = judge(u, "law", A0[ft], np.zeros(8), rng)["chance"][3]
            raw, off = np.array(raw), np.array(off)
            say(f"[{ft:9s}] {w:7s} ages shuffled 20 times, real speeds, chance error {ch:.4f}: A before false trends {raw.mean():+.4f} (scatter {raw.std():.4f}), within 3 chance errors in {sum(abs(raw) <= 3 * ch)}; after them {off.mean():+.4f} (scatter {off.std():.4f}), within 3 in {sum(abs(off) <= 3 * ch)}")
    say.save("mutate")
    sys.exit(1)


if __name__ == "__main__":
    dict(base=base, rows=rows, join=join_rows, mutate=mutate)[sys.argv[1]]()
