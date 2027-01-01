"""grade.py NAME ... : reads the runs by the lines of FROZEN_CRITERIA.md.
information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("LBL2B_DATA", os.path.join(HERE, "..", "..", "_external_data", "lbl2b"))

def grade(name):
    q = np.load(os.path.join(DATA, name + ".npz")); R = q["rows"]; r = q["radii"]; t = R[:, 0]
    miss = R[:, 22:32]; n1, n2, nb = R[:, 10], R[:, 11], R[:, 12]
    print("==", name, "== to %.2f billion years" % t[-1])
    print("   energy strays, worst: by the letter %.4f, by the exact book %.5f of the binding; by the letter over the gravity alone %.4f" % (abs(R[:, 7]).max(), abs(R[:, 8]).max(), abs(R[:, 9]).max()))
    print("   largest D on the rim of the grid's active part, over D0: %.3f (must stay under 0.5)" % R[:, 16].max())
    if n2[0] == 0:                                            # the lone galaxy, K1
        w = [miss[(t > a - 1e-9) & (t < a + 0.2 + 1e-9)].mean(0) for a in np.arange(0, t[-1] - 0.19, 0.2)]
        w = np.abs(w); good = w.max() <= 0.05 and abs(R[:, 7]).max() < 0.01
        print("   K1 lone galaxy: worst mean miss of any window of 0.2 billion years at any radius %.4f dex; single snapshots, worst %.4f -> %s" % (w.max(), np.abs(miss).max(), "HOLDS" if good else "MISSED"))
        return
    last = t >= min(3.0, t[-1] - 0.6) - 1e-9                   # the last billion years; a run cut short: its last 0.6
    share = np.minimum(n1, n2) / np.maximum(n1 + n2, 1)
    sh = lambda x: share[np.argmin(abs(t - x))]
    print("   share of the smaller kind at 0.5, 1, 2, 3, 4: " + " ".join("%.4f" % sh(x) for x in (0.5, 1, 2, 3, 4) if x <= t[-1] + 1e-9) + "   kinds at the end: %d and %d" % (n1[-1], n2[-1]))
    over = np.where(share > 0.05)[0]
    fell = None if len(over) and over[-1] == len(t) - 1 else (t[over[-1] + 1] if len(over) else t[0])
    over1 = np.where(share > 0.01)[0]
    print("   stays at 0.05 or less from: %s; at 0.01 or less from: %s" % ("never" if fell is None else "%.2f" % fell, "never" if len(over1) and over1[-1] == len(t) - 1 else "%.2f" % (t[over1[-1] + 1] if len(over1) else 0)))
    print("   broken at the end: %d of %d = %.4f" % (nb[-1], n1[0] + n2[0] + nb[0], nb[-1] / (n1[0] + n2[0] + nb[0])))
    if last.sum():
        m = miss[last].mean(0); s = miss[last].std(0); k = np.abs(m).argmax()
        print("   radii  " + " ".join("%7.2f" % x for x in r)); print("   miss   " + " ".join("%7.3f" % x for x in m)); print("   swing  " + " ".join("%7.3f" % x for x in s))
        law = np.abs(m).max() <= 0.10; one = share[-1] <= 0.05; val = abs(R[:, 7]).max() < 0.05
        print("   worst miss %.3f dex at %.2f kpc" % (m[k], r[k]))
        print("   ON THE LAW: %s | ONE LABEL: %s | READING VALID: %s | %s" % ("yes" if law else "NO", "yes" if one else "NO", "yes" if val else "NO", "PASS" if law and one and val else "NOT PASS"))
if __name__ == "__main__":
    for n in sys.argv[1:]: grade(n)
