"""LHL2B, after the fact, no vote: is the word's distance from its line larger than the noise of the made-up skies?  python3 -B after2.py
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
from ana import *; from real import hp, patches, read; from after import fview
if __name__ == "__main__":
    X = np.load(OUT + "/cat.npz")["P"] / 250; rm = np.minimum((X * 3).astype(int), 2) @ np.array([1, 3, 9]); d = dict(np.load(OUT + "/desi_main.npz")); H = hp(d, patches(d)); n = hs()["n"]["main"]; L = [read(Reader(n), H)]; P(f"page's box: t {L[0]['t']:+.2f}, n0 {L[0]['n0']:+.2f}, n1 {L[0]['n1']:+.2f}")
    for nm, ex, vs in (("one in five missed, new draw", (.2,) * 4, range(0, NV, 2)), ("one in five, the other 48 views", (.2,) * 4, range(1, NV, 2)), ("as DESI, first 48 views", (.16, .13, .11, .11), range(0, NV, 2)), ("as DESI, the other 48 views", (.16, .13, .11, .11), range(1, NV, 2)), ("one in nine missed", (.11,) * 4, range(0, NV, 2)), ("none missed", (0.,) * 4, range(0, NV, 2))):
        Hs = np.zeros((6, 27, 4, 4, NB), "f4")
        for v in vs: A = fview(v, ex); Hs += hist(Hs.shape, A[:, 1].astype(int), rm[A[:, 2].astype(int)], clas(A[:, 3]), ring(A[:, 4]), bins(A[:, 5]))
        hs()["x_room"] = Hs[None]; r = read(Reader(n, src="x_room"), H); P(f"{nm:34s}: t {r['t']:+.2f}, n0 {r['n0']:+.2f}, n1 {r['n1']:+.2f}, {r['word']}")
    P("LHL2 blind; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(HERE + "/after2.out", "w").write("\n".join(LG) + "\n")
