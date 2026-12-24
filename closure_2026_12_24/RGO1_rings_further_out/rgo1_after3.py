"""RGO1 after the word, no votes, third part: the points where the lane's after-looks might hang on one program, asked of both programs: blurred inner rings, small discs, one curve shared by old and new.
python3 -W ignore -B rgo1_after3.py   Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import rgo1_after as R; from rgo1_after import *
sys.path.insert(0, os.path.join(HERE, "second_program")); import rgo1b as B
TAU = json.load(open(B.LINES))["tau"]
def second(foot, k, **cut): F = B.build(foot, TAU, discs=k, **cut); b, e = F.full(B.seen(F)); return f"{F.nd:3d} discs {b[0]:+.3f} +- {e[0]:.3f}"
def first(D, foot, k, **kw): Z = table(sub(D, k), A0[foot], foot, **kw); f = fit(Z); return f"{len(Z['x']):3d} discs {f[0][0]:+.3f} +- {redraw(f)[0]:.3f}"
def main():
    D = get(); s = sets(D); mb = L10(10 ** D["ms"] + 10 ** D["mg"]); old, new, fr = s["OLD"], s["NEW"], D["src"] > 0
    for foot in A0:
        P(f"== {foot}: outward slope, first program | second program")
        for lab, k in (("old, all", old), ("old, Apertif and WALLABY", old & fr)):
            for b in (0., 1., 1.5, 2.): P(f"   {lab + f', rings from {b:g} beams':52s} {first(D, foot, k, beams=b)} | {second(foot, k, beams=b)}")
        for lab, k in (("old, SPARC", old & ~fr), ("new, below 10^9", new & (mb < 9)), ("new, above 10^9", new & (mb >= 9)), ("new, above 10^9.5", new & (mb >= 9.5)), ("old, 10^9 to 10^9.5", old & (mb < 9.5)), ("old, above 10^9.5", old & (mb >= 9.5)), ("all, above 10^9", s["ALL"] & (mb >= 9))): P(f"   {lab:52s} {first(D, foot, k)} | {second(foot, k)}")
        A_ = sub(D, s["ALL"]); Z = table(A_, A0[foot], foot); n = (A_["new"][good(A_, A0[foot], foot)] == 1)[:, None]; b, e = show(Z, [Z["w"] * n, Z["w"] * ~n]); F = B.build(foot, TAU, "all", extra=lambda p, x: [(~B.NEW)[B.ID] * x]); c, d = F.full(B.seen(F)); P(f"   {'new, one curve shared with the old':52s} {int(n.sum()):3d} discs {b[0]:+.3f} +- {e[0]:.3f} | {c[0]:+.3f} +- {d[0]:.3f}")
        F = B.build(foot, TAU, "all", discs=mb >= 9, extra=lambda p, x: [B.XG[B.ID] * x]); c, d = F.full(B.seen(F)); q = take(Z, Z["m"] >= 9); a = show(q, [q["x"][:, None] * q["w"], q["w"]]); P(f"   {'all above 10^9: gas share x outward beside outward':52s} {fmt(*a)} | {c[1]:+.3f} +- {d[1]:.3f}, {c[0]:+.3f} +- {d[0]:.3f}")
if __name__ == "__main__": Q.OUT.clear(); main(); P(END); open(os.path.join(HERE, "rgo1_after3.out"), "w").write("\n".join(Q.OUT) + "\n")
