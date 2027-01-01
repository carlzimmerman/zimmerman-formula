"""LSS2: reads the outputs of lss2_queue.py and sets them against the lines of the frozen page.

    python3 -B lss2_grade.py step | lone | orbit | c6 | k2 | k3 | sabotage | main | rows | k3p | main3 (the last two: addendum 3)

Each part prints what it found and PASS or FAIL against its own line; 'main' prints the count and the word by SSF1's lines."""
import os, sys, json, math, glob

HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.path.normpath(os.path.join(HERE, "..", "..", "_external_data", "lss2"))
THREE = ("draco_1", "segue_1", "fornax_1")


def load(which, tag):
    f = os.path.join(OUT, which, tag + ".json")
    return json.load(open(f)) if os.path.exists(f) else None


def step():
    """the largest step for which half the step moves the inner mass (all mass inside 4/3 R_h) of a lone body by less than 0.01 dex in 1 billion years"""
    steps = (.8, .4, .2, .1); worst = {}; missing = 0
    print("inner mass of a lone body after 1 billion years, Msun, by step in million years; then the move against half the step, dex")
    for name in THREE:
        for kind in "PJ":
            M = {}
            for dt in steps:
                z = load("step", "%s_%s_%g" % (name, kind, dt))
                if z is None: missing += 1
                else: M[dt] = z["out"][-1]["all"][0]
            mv = {dt: abs(math.log10(M[dt] / M[dt / 2])) for dt in steps[:-1] if dt in M and dt / 2 in M}
            for dt, v in mv.items(): worst[dt] = max(worst.get(dt, 0.), v)
            print("  %-9s set %s   %s   moves: %s" % (name, kind, "  ".join("%g: %.4e" % (dt, M[dt]) for dt in steps if dt in M), "  ".join("%g: %.4f" % (dt, mv[dt]) for dt in steps[:-1] if dt in mv)))
    if missing: print("%d runs are not there yet; no step is named" % missing); return
    good = [dt for dt in steps[:-1] if worst[dt] < .01]
    print("largest move over the three bodies and two sets: %s (line 0.01)" % "  ".join("%g: %.4f" % (dt, worst[dt]) for dt in steps[:-1]))
    print("STEP = %g Myr" % max(good) if good else "no step of 0.2 million years or more holds the line; a shorter one must be tried")


def mean3(z, key, at=None):
    """mean of three looks: the last three, or the three about the time 'at' (billion years)"""
    o = z["out"]; sel = o[-3:] if at is None else sorted(o, key=lambda q: abs(q["t"] - at))[:3]
    return sum(q[key] for q in sel) / len(sel)


def lone():
    """known answer 1: a lone body stays where it is, sets P, J and ordinary, 5 billion years. Read as addendum 1 says: the middle stays within 0.1 R_h of the centre
    of mass of the bits within 10 R_h of it, and the centre of mass of all bits within 0.1 R_h of its start. The page's own line (the middle against its start) is printed beside it."""
    import lss2
    S = lss2.sats(); ok = True; n = 0; letter = []
    for name in THREE:
        for kind in "PJO":
            z = load("lone", "%s_%s" % (name, kind))
            if z is None: print("  %-9s set %s: not there yet" % (name, kind)); ok = False; continue
            Rh = S[name]["Rh"]; o = z["out"]; mv = max(q["off"] for q in o) / Rh; bn = max(q["bnd"] for q in o) / Rh; cm = max(q["com"] for q in o) / Rh
            good = bn < .1 and cm < .1 and o[-1]["t"] > 4.99; ok &= good; n += 1
            if not mv < .1: letter.append("%s set %s (%.3f R_h, %d cold bits beyond 10 R_h at the end)" % (name, kind, mv, o[-1]["gone"]))
            print("  %-9s set %s  %s: middle against the bits within 10 R_h at most %.4f R_h, centre of mass of all bits %.4f (lines 0.1) | the page's own line, middle against its start: %.4f R_h %s; cold bits beyond 10 R_h at the end: %d" % (
                name, kind, "PASS" if good else "FAIL", bn, cm, mv, "kept" if mv < .1 else "BROKEN", o[-1]["gone"]))
            print("            half-light %.4f at 1 and %.4f at 5 billion years, spread %.3f and %.3f, inner cold %.3e and %.3e" % (mean3(z, "rh", 1.), mean3(z, "rh"), mean3(z, "sp", 1.), mean3(z, "sp"), mean3(z, "cold", 1.), mean3(z, "cold")))
    print("the page's own line (the middle against its start, 0.1 R_h): %s" % ("kept by all nine" if n == 9 and not letter else "BROKEN by " + "; ".join(letter) if letter else "not complete"))
    print("known answer 1: %s" % ("HOLDS" if ok else "does not hold" if n == 9 else "not complete"))


def orbit():
    """known answer 2 and the rules' C5: with meetings off a body keeps to a single point's orbit: near point within 1 per cent of the point's and of the one asked, distance within 2 per cent at every look"""
    import lss2
    S = lss2.sats(); ok = True; n = 0
    for name in THREE:
        z = load("orbit", "%s_N" % name)
        if z is None: print("  %-9s: not there yet" % name); ok = False; continue
        rb, rp = z["near"]; far = max(q["off"] / q["R"] for q in z["out"]); good = abs(rb / rp - 1) < .01 and abs(rp / S[name]["near"] - 1) < .01 and far < .02; ok &= good; n += 1
        print("  %-9s %s: near point of the body %.2f kpc, of the single point %.2f, asked %.0f (line 1 per cent); farthest from the point %.4f of its distance from the host (line 0.02); half-light %.4f to %.4f, spread %.3f to %.3f" % (
            name, "PASS" if good else "FAIL", rb, rp, S[name]["near"], far, z["out"][0]["rh"], mean3(z, "rh"), z["out"][0]["sp"], mean3(z, "sp")))
    print("known answer 2: %s" % ("HOLDS" if ok else "does not hold" if n == 3 else "not complete"))


def c6(say=True):
    """the rules' C6: half the step, and twice the bits, a short run each in the host: the inner mass (all mass inside 4/3 R_h, after 1 billion years) moves by less than 0.01 dex.
    Read set by set, as addendum 2 says. Printed beside, no part of the line: the mean over the looks after the start of the log of run over base, and the acts of the guard.
    Returns for each set True (holds), False (does not hold) or None (runs missing)."""
    res = {}; n = {}
    for kind in "PJ": res[kind] = True; n[kind] = 0
    for name in THREE:
        for kind in "PJ":
            zs = [load("c6", "%s_%s_%s" % (name, kind, r)) for r in ("base", "half", "twice")]
            if None in zs:
                if say: print("  %-9s set %s: not there yet" % (name, kind))
                continue
            M = [z["out"][-1]["all"][0] for z in zs]; mv = [abs(math.log10(M[i] / M[0])) for i in (1, 2)]; good = max(mv) < .01; res[kind] &= good; n[kind] += 1
            nl = min(len(z["out"]) for z in zs); mean = [sum(math.log10(zs[i]["out"][j]["all"][0] / zs[0]["out"][j]["all"][0]) for j in range(1, nl)) / (nl - 1) for i in (1, 2)]
            if say: print("  %-9s set %s  %s: inner mass %.4e; half the step moves it %.4f dex, twice the bits %.4f (line 0.01) | beside: mean over the %d looks after the start, run minus base, %+.4f and %+.4f; acts of the guard for base, half the step, twice the bits: %s" % (
                name, kind, "PASS" if good else "FAIL", M[0], mv[0], mv[1], nl - 1, mean[0], mean[1], ", ".join("%d" % z["out"][-1]["count"]["guard"] for z in zs)))
    for kind in "PJ":
        if n[kind] < 3: res[kind] = None
        if say: print("check C6, set %s: %s" % (kind, "HOLDS" if res[kind] else "not complete" if res[kind] is None else "does not hold"))
    if say: print("check C6: %s" % ("HOLDS" if all(res.values()) else "not complete" if None in res.values() else "does not hold"))
    return res


def count(tagh, taga, names, say=True):
    """SSF1's line, not moved: against the same body alone, mean of the last three looks, broken if the stars' half-light radius is over 2 times or their spread inside R_h below 0.6.
    A body that does not hold alone (size or spread changes by more than 1.25 times from 1 to 5 billion years) is left out. Returns broken, counted, left out, missing."""
    nb = nc = nl = nm = 0
    for name in names:
        zh, za = load(*tagh(name)), load(*taga(name))
        if zh is None or za is None: nm += 1; continue
        r1, r5, s1, s5 = mean3(za, "rh", 1.), mean3(za, "rh"), mean3(za, "sp", 1.), mean3(za, "sp"); ch = max(r5 / r1, r1 / r5, (s5 / s1 if s1 > 0 else 9.), (s1 / s5 if s5 > 0 else 9.))
        fr, fs = mean3(zh, "rh") / r5, (mean3(zh, "sp") / s5 if s5 > 0 else 0.); fc = mean3(zh, "cold") / max(mean3(za, "cold"), 1e-300); br = fr > 2. or fs < .6
        if ch > 1.25: nl += 1; w = "left out"
        else: nc += 1; nb += br; w = "BROKEN" if br else "holds"
        if say: print("  %-18s alone: changes %.2f times from 1 to 5 billion years; in the host: half-light %.2f times, spread %.2f times, cold mass inside 4/3 R_h %.2f times the lone body's   %s" % (name, ch, fr, fs, fc, w))
    return nb, nc, nl, nm


def word(nb, nc, nl, nm):
    if nm: return "NOT COMPLETE (%d not there yet)" % nm
    if nl > 6: return "NOT EVALUABLE (%d left out)" % nl
    return "TAKEN APART" if nb > nc / 2 else "STRAINED" if nb >= nc / 4 else "HOLD"


def main():
    """the votes: 26 satellites, sets P and J, by SSF1's lines. A set in which check C6 does not hold is printed as run and is not a result (addendum 2)."""
    import lss2
    names = sorted(lss2.sats()); ok6 = c6(say=False)
    for kind in "PJ":
        print("set %s" % kind); c = count(lambda n: ("main", "%s_%s_host" % (n, kind)), lambda n: ("main", "%s_%s_alone" % (n, kind)), names)
        if ok6[kind]: print("set %s: %d broken of %d counted, %d left out: %s" % (kind, c[0], c[1], c[2], word(*c)))
        else: print("set %s, AS RUN, NOT A RESULT (addendum 2: check C6 %s in set %s): %d broken of %d counted, %d left out; SSF1's lines would give: %s. This lane's word for set %s: NOT EVALUABLE" % (
            kind, "is not complete" if ok6[kind] is None else "does not hold", kind, c[0], c[1], c[2], word(*c), kind))


def k2():
    """known answer K2: the same bodies as ordinary cold matter, no push and no meetings: must HOLD"""
    import lss2
    c = count(lambda n: ("k2", "%s_O_host" % n), lambda n: ("k2", "%s_O_alone" % n), sorted(lss2.sats())); w = word(*c)
    print("K2, ordinary cold matter: %d broken of %d counted, %d left out: %s; known answer %s" % (c[0], c[1], c[2], w, "HOLDS" if w == "HOLD" else "does not hold" if not c[3] else "not complete"))


def k3():
    """known answer K3: with the host's push shared by the satellite, as on the old record: must be TAKEN APART"""
    import lss2
    c = count(lambda n: ("k3", "%s_S_host" % n), lambda n: ("k3", "%s_S_alone" % n), sorted(lss2.sats())); w = word(*c)
    print("K3, the host's push shared: %d broken of %d counted, %d left out: %s; known answer %s" % (c[0], c[1], c[2], w, "HOLDS" if w == "TAKEN APART" else "does not hold" if not c[3] else "not complete"))


def k3p(say=True):
    """addendum 3: K3 read against the same body alone under the rules (set P's lone runs, which are the votes' own), SSF1's lines not moved otherwise; beside it, no vote,
    each body's size at 5 billion years against its size at the start, alone and in the host under the shared push. Opens no run of set P in the host. Returns True, False or None (not complete)."""
    import lss2
    names = sorted(lss2.sats()); c0 = count(lambda n: ("k3", "%s_S_host" % n), lambda n: ("k3", "%s_S_alone" % n), names, say=False)
    if say: print("K3 by the page's line (against the lone body under the shared push): %d broken of %d counted, %d left out: %s" % (c0[0], c0[1], c0[2], word(*c0)))
    if say: print("K3 by addendum 3 (against the same body alone under the rules, set P):")
    c = count(lambda n: ("k3", "%s_S_host" % n), lambda n: ("main", "%s_P_alone" % n), names, say=say); w = word(*c); ok = None if c[3] else w == "TAKEN APART"
    if say:
        print("K3 by addendum 3: %d broken of %d counted, %d left out: %s" % (c[0], c[1], c[2], w)); print("beside it, no vote: the stars' half-light size at 5 billion years over the size at the start, under the shared push")
        for name in names:
            za, zh = load("k3", "%s_S_alone" % name), load("k3", "%s_S_host" % name)
            if za is None or zh is None: print("  %-18s not there yet" % name); continue
            r0 = za["out"][0]["rh"]; print("  %-18s alone %8.1f times, in the host %8.1f times (%.0f kpc)" % (name, mean3(za, "rh") / r0, mean3(zh, "rh") / r0, mean3(zh, "rh")))
        print("K3 BY ADDENDUM 3: %s" % ("not complete" if ok is None else "HOLDS" if ok else "does not hold"))
    return ok


def main3():
    """the votes of set P as addendum 3 gives them: only if K2 holds, K3 holds in its second reading and the sabotage bites. By the letter of the page the word is NOT EVALUABLE; that line is printed first."""
    import contextlib, io
    def quiet(part):
        b = io.StringIO()
        with contextlib.redirect_stdout(b): part()
        return b.getvalue()
    st = quiet(sabotage); a2, a3, sb = "known answer HOLDS" in quiet(k2), k3p(say=False), "sabotage: BITES" in st
    print("by the letter of the page: NOT EVALUABLE (K3 does not hold by the page's line: more than 6 left out)")
    print("by addendum 3: K2 %s; K3 in its second reading %s; sabotage %s" % ("holds" if a2 else "does NOT hold", "not complete" if a3 is None else "holds" if a3 else "does NOT hold", "bites" if sb else "does NOT bite, or is not complete"))
    if a3 is None or "not there yet" in st or "NOT COMPLETE" in st: print("by addendum 3: NOT COMPLETE, runs are missing"); return
    if not (a2 and a3 and sb): print("by addendum 3: NOT EVALUABLE; nothing is given beside it"); return
    print("by addendum 3, the votes:"); main()


def sabotage():
    """a push that pulls must spoil a lone body (it no longer holds alone by the line of 1.25, or is broken against the true lone body); a closest approach of 1.5 kpc must break ordinary bodies (more than half)"""
    import lss2
    ok = True
    for name in THREE:
        z, za = load("sabotage", "%s_P_pull" % name), load("lone", "%s_P" % name)
        if z is None or za is None: print("  %-9s: not there yet" % name); ok = False; continue
        r1, r5, s1, s5 = mean3(z, "rh", 1.), mean3(z, "rh"), mean3(z, "sp", 1.), mean3(z, "sp"); ch = max(r5 / r1, r1 / r5, (s5 / s1 if s1 > 0 else 9.), (s1 / s5 if s5 > 0 else 9.)); fr, fs = r5 / mean3(za, "rh"), s5 / mean3(za, "sp")
        sp = ch > 1.25 or fr > 2. or fs < .6 or fr < .5 or fs > 1 / .6; ok &= sp; print("  %-9s a push that pulls: changes %.2f times from 1 to 5 billion years; against the true lone body half-light %.2f times, spread %.2f times   %s" % (name, ch, fr, fs, "spoiled" if sp else "NOT spoiled"))
    c = count(lambda n: ("sabotage", "%s_O_near" % n), lambda n: ("k2", "%s_O_alone" % n), sorted(lss2.sats())); w = word(*c); ok &= w == "TAKEN APART"
    print("ordinary bodies at a closest approach of 1.5 kpc: %d broken of %d counted, %d left out: %s" % (c[0], c[1], c[2], w)); print("sabotage: %s" % ("BITES" if ok else "does not bite, or is not complete"))


def rows():
    """SSF1's line, not moved: the word is FRAGILE if a row on the eight named satellites gives another word. Rows: nearly all of the host's settled charge moves (0.95),
    body R, another draw (sets P and J); half the step, and l up to 8 (set P). Each row is read like the votes, against the same row's lone body. Read here as: a row's
    word over the eight against the word of the same eight in the votes. The word of all 26 is printed beside it. A row that gives no word (runs missing, or more than
    6 of the eight left out) is named and makes nothing FRAGILE by itself. A set in which check C6 does not hold is printed as run: its rows make nothing FRAGILE, and
    it has one more row, twice the bits (addendum 2)."""
    f = os.path.join(HERE, "EIGHT.txt")
    if not os.path.exists(f): print("the eight names have not been given: no row is read"); return
    import lss2
    eight = open(f).read().split(); names = sorted(lss2.sats()); other = []; unread = []; ok6 = c6(say=False)
    WORDS = ("HOLD", "STRAINED", "TAKEN APART")
    for kind in "PJ":
        res = bool(ok6[kind]); tail = "" if res else "   (as run, not a result)"; oth = []
        w26 = word(*count(lambda n: ("main", "%s_%s_host" % (n, kind)), lambda n: ("main", "%s_%s_alone" % (n, kind)), names, say=False))
        c8 = count(lambda n: ("main", "%s_%s_host" % (n, kind)), lambda n: ("main", "%s_%s_alone" % (n, kind)), eight, say=False); w8 = word(*c8)
        print("set %s%s: the votes of all 26: %s; of the eight named: %d broken of %d counted, %d left out: %s" % (kind, "" if res else ", AS RUN, NOT A RESULT (addendum 2)", w26, c8[0], c8[1], c8[2], w8))
        for r, what in (("allmove", "nearly all of the host's settled charge moves"), ("bodyR", "body R"), ("draw2", "another draw")) + ((("half", "half the step"), ("l8", "l up to 8")) if kind == "P" else ()) + (() if res else (("bits2", "twice the bits (added by addendum 2)"),)):
            c = count(lambda n: ("rows", "%s_%s_host_%s" % (n, kind, r)), lambda n: ("rows", "%s_%s_alone_%s" % (n, kind, r)), eight, say=False); w = word(*c)
            if w not in WORDS or w8 not in WORDS: verdict = "gives no word"; unread += ["set %s, %s" % (kind, what)] if res else []
            elif w != w8: verdict = "ANOTHER WORD"; (other if res else oth).append("set %s, %s" % (kind, what))
            else: verdict = "the same word"
            print("  row, %-46s %d broken of %d counted, %d left out: %-28s %s%s" % (what + ":", c[0], c[1], c[2], w, verdict, tail))
        if not res: print("set %s, as run, not a result: %s" % (kind, "another word in: " + "; ".join(oth) if oth else "no row gives another word than the eight in the votes, or rows are missing"))
    if unread: print("rows that give no word: %s" % "; ".join(unread))
    print("rows: %s" % ("FRAGILE (another word in: %s)" % "; ".join(other) if other else "not complete" if unread else "no row gives another word"))


if __name__ == "__main__":
    which = sys.argv[1]
    if which not in globals(): sys.exit("no such part: " + which)
    globals()[which]()
