"""label_swap.py : is any label favoured by the program?  The same starts with the names of the two halos exchanged must give
the same galaxy as the winner (draw 1, 2, 3 of the 1e10 equal halves, to 0.7 billion years); and the repeat of a counted run.
information only; adopts nothing; moves no gate word; kappa = 1/2 and 5.41 FITTED"""
import lbl2b
from lbl2b import *
orig = lbl2b.pair
def swapped(*a):
    X, V, m, lab, org, info = orig(*a); l = lab.copy(); l[lab == 1] = 2; l[lab == 2] = 1
    return X, V, m, l, org, info
os.makedirs(os.path.join(DATA, "check"), exist_ok=True)
for seed in (1, 2, 3):
    lbl2b.pair = orig; a = run("check/plain_%d" % seed, 1e10, 0.5, seed, h=0.4, tend=0.7, quiet=1)[0]
    lbl2b.pair = swapped; b = run("check/swapped_%d" % seed, 1e10, 0.5, seed, h=0.4, tend=0.7, quiet=1)[0]
    k = [np.argmin(abs(a[:, 0] - t)) for t in (0.44, 0.5, 0.6, 0.7)]
    print("draw %d, kinds of galaxy 1 / galaxy 2 at 0.44, 0.5, 0.6, 0.7:  as named %s   names exchanged %s" % (seed, " ".join("%d/%d" % (a[i, 10], a[i, 11]) for i in k), " ".join("%d/%d" % (b[i, 11], b[i, 10]) for i in k)))
