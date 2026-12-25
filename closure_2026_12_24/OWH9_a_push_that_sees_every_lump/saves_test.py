"""saves.py test: a short run of every kind, old program, saving program, and saving program killed twice and resumed: the same text and places, byte for byte."""
import os
import subprocess
import sys
import time
import numpy as np
import owh9
import saves
sys.path.insert(0, os.path.dirname(saves.SRC["owh10"]))
import owh10
D = os.path.join(saves.OUT, "test")
os.makedirs(D, exist_ok=True)
short = lambda a: a.replace("tend=6.5", "tend=%s" % sys.argv[1]).replace("tr=.25", "tr=.02")
K = {"owh9": (owh9.EXE, short(owh9.jobs("size")["size_alt_1e10_equal_head_on"].replace("vf=1 ", ""))), "owh10": (owh10.EXE, short(owh10.jobs("head_on")["vol_canonical_1e11_equal_head_on"]))}
for n, (old, a) in K.items():
    P = {}
    for q in ("old", "saving", "resumed"):
        p = os.path.join(D, n + "_" + q)
        for e in (".txt", ".snap", ".save"):
            if os.path.exists(p + e):
                os.remove(p + e)
        if q == "resumed":
            stops = 0
            for g in range(40):
                f = open(p + ".txt", "r+" if os.path.exists(p + ".save") else "w")
                z = subprocess.Popen([saves.exe(n)] + a.split(), stdout=f, stderr=subprocess.PIPE, text=True, env=saves.env(p, a, 3))
                try:
                    z.wait(float(sys.argv[2]) if stops < 3 else None)
                    break
                except subprocess.TimeoutExpired:
                    z.kill()
                    stops += 1
        else:
            f = open(p + ".txt", "w")
            t0 = time.time()
            subprocess.run([old if q == "old" else saves.exe(n)] + a.split(), stdout=f, stderr=subprocess.DEVNULL, env=saves.env(p, a, 3))
            dt = time.time() - t0
        f.close()
        P[q] = open(p + ".txt", "rb").read(), open(p + ".snap", "rb").read()
    def bits(b):  # the bits' places, speeds, masses and marks, and what stands at the head of each frame
        o, z, h = 0, [], []
        while o < len(b):
            h.append(np.frombuffer(b, "f8", 14, o))
            z.append(b[o + 112:o + 112 + 32 * int(h[-1][1])])
            o += 112 + 32 * int(h[-1][1])
        return b"".join(z), np.array(h)
    for q in ("saving", "resumed"):
        (a, b), (c, d) = bits(P["old"][1]), bits(P[q][1])
        print("  %s %s: places, speeds and marks of all bits %s; heads of the frames differ by at most %.1e, in columns %s" % (n, q, "the same" if a == c else "NOT THE SAME", np.abs(b - d).max(), sorted(set(np.nonzero(b != d)[1]))))
    print("%s to %s Gyr: saving program against the old one: text %s, places %s; killed %d times and resumed: text %s, places %s (%d letters, %d bytes; %.0f s in one go)" % (n, sys.argv[1], *("the same" if a == b else "NOT THE SAME" for a, b in zip(P["old"], P["saving"])), stops, *("the same" if a == b else "NOT THE SAME" for a, b in zip(P["old"], P["resumed"])), len(P["old"][0]), len(P["old"][1]), dt), flush=True)
