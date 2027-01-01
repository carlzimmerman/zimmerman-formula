"""GRH8 known answers 1 and 2, before any fall (3, the lone halos, is graded with the falls). python3 -B grh8_known.py > grh8_known.out
1. close=0 is GRH7's program: a fall of 3e11 Msun, seed 7 (not used in the lane), 0.1 Gyr, the same letters.
2. close=1 moves nothing: seed 7, 0.5 Gyr, a fall (size=1, bag) and a control (joint=1), with and without close=1: the stored places byte for byte
   the same; with close=1 the stray equals the stray without it less what the cuts moved, within 0.001 of the binding; nothing owed. And seed 107 starts elsewhere.
Information only; adopts nothing; footings never pooled."""
import os, re, sys
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.join(HERE, "..", ".."); K = os.path.join(ROOT, "_external_data", "grh8", "known"); os.makedirs(K, exist_ok=True)
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_24", "OWH9_a_push_that_sees_every_lump")); import saves
EXE = dict(grh7=os.path.join(ROOT, "_external_data", "grh7", "grh7"), grh8=os.path.join(ROOT, "_external_data", "grh8", "grh8")); saves.exe = lambda n: EXE[n]
GRID = " nref=3 bl=.57 bv=.4 em=2.5 ep=8 rc=8"; LAW = " bag=0.0752216184 wb=750 heal=1"
BASE = "tr=.25 mb=3e11 a0=1.1312e-10 resp=1 rp=.1 nc=4000 ns=2000"
FALL = lambda s, t: BASE + " seed=%d tend=%s size=1 alpha=0" % (s, t) + GRID + LAW
CTRL = lambda s, t: BASE + " seed=%d tend=%s joint=1" % (s, t) + GRID + " wb=750 heal=1"
RUNS = dict(k1_grh7=("grh7", FALL(7, .1)), k1_grh8=("grh8", FALL(7, .1)), k1_seed107=("grh8", FALL(107, .1)),
            k2_fall_open=("grh8", FALL(7, .5)), k2_fall_close=("grh8", FALL(7, .5) + " close=1"),
            k2_ctrl_open=("grh8", CTRL(7, .5)), k2_ctrl_close=("grh8", CTRL(7, .5) + " close=1"))
def go(n):
    p = os.path.join(K, n)
    if not (os.path.exists(p + ".txt") and "\nRUN" in open(p + ".txt").read()): saves.run(RUNS[n][0], RUNS[n][1], p)
if __name__ == "__main__":
    with ThreadPoolExecutor(4) as x: list(x.map(go, RUNS))
    T = lambda n: open(os.path.join(K, n + ".txt")).read(); S = lambda n: open(os.path.join(K, n + ".snap"), "rb").read()
    def books(n):
        s = T(n); r = s[s.index("\nRUN"):]; c = re.search(r"energy moved by the cuts ([+-]?[0-9.]+) of binding in all, ([0-9.]+) summed without sign; paid from the warmth ([+-]?[0-9.]+), owed ([+-]?[0-9.]+)", s)
        return float(re.search(r"\bstray=(\S+)", r).group(1)), float(c.group(1)), float(c.group(3)), float(c.group(4))
    print("GRH8 known answers 1 and 2 (3, the lone halos, is graded with the falls). Information only; adopts nothing")
    ok = T("k1_grh7") == re.sub(r"; paid from the warmth [^\n]*", "", T("k1_grh8")) and S("k1_grh7") == S("k1_grh8")
    print("1. close=0 against GRH7's program, a fall of 3e11 Msun, seed 7, 0.1 Gyr: the same letters (less the words GRH8 adds to the last line) and stored places:", "PASS" if ok else "FAIL"); allok = ok
    for w in ("fall", "ctrl"):
        a, b = "k2_%s_open" % w, "k2_%s_close" % w; so, co, _, _ = books(a); sc, cc, pc, oc = books(b); same = S(a) == S(b)
        good = same and abs(sc - (so - co)) <= .001 and abs(oc) < 5e-6
        print("2. %s, seed 7, 0.5 Gyr: stored places the same byte for byte: %s; stray without close %+.4f, moved by the cuts %+.5f, so %+.4f left; stray with close %+.4f (paid from the warmth %+.5f, owed %+.5f): %s"
              % ("a fall (size=1, bag)" if w == "fall" else "a control (joint=1)", same, so, co, so - co, sc, pc, oc, "PASS" if good else "FAIL")); allok &= good
    import struct; hd = 8 * 14; a7, a107 = S("k1_grh8"), S("k1_seed107")
    N = int(struct.unpack("14d", a7[:hd])[1]); fr = hd + 32 * N; diff = a7[hd:fr] != a107[hd:fr]
    print("2. seed 107 against seed 7, the places at the start: %s: %s" % ("different" if diff else "the same", "PASS" if diff else "FAIL")); allok &= diff
    print("known answers 1 and 2:", "PASS" if allok else "FAIL")
