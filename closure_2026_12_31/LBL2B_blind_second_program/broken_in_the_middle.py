"""broken_in_the_middle.py NAME ... : the miss at ten radii over the last billion years with all mass, and with the broken bits left out;
where the broken bits lie at the end.  information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED"""
from lbl2b import *
for name in sys.argv[1:]:
    q = np.load(os.path.join(DATA, name + ".npz")); m = q["m"]; rad = q["radii"]; A = []; B = []
    for k in np.where(q["t"] >= 3.0 - 1e-6)[0]:
        x = q["x"][k].astype(float); l = q["lab"][k]
        c = star_middle(x[l == 0]); r = np.linalg.norm(x - c, axis=1)
        ms = np.array([m[(l == 0) & (r < a)].sum() for a in rad]); ma = np.array([m[r < a].sum() for a in rad]); mb = np.array([m[(l != 3) & (r < a)].sum() for a in rad])
        law = law_E(G * ms / rad ** 2 / A0) * A0 * rad ** 2 / G
        A.append(np.log10(ma / law)); B.append(np.log10(mb / law))
    b = l == 3
    print(name, "| broken at the end %d, their distance from the middle (kpc): %s" % (b.sum(), np.round(np.sort(r[b]), 1)[:30]))
    print("   radii              " + " ".join("%7.2f" % a for a in rad))
    print("   all mass           " + " ".join("%7.3f" % a for a in np.mean(A, 0)))
    print("   broken bits out    " + " ".join("%7.3f" % a for a in np.mean(B, 0)))
