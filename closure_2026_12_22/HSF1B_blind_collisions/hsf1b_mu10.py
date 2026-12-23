import sys, os; k = int(sys.argv[1]); sys.argv = ["x", "0"]; sys.path.insert(0, os.getcwd())
from hsf1b_run import *
SP = os.path.join(EXT, "spread"); J = [(f, 1e11, "10", i) for f in A0 for i in (2, 4, 5)]; j = J[k]
one(os.path.join(SP, name(*j)), *j, spread=1); a = verdict(np.load(os.path.join(SP, name(*j) + ".npz"))); b = verdict(np.load(os.path.join(OUT, name(*j) + ".npz"))); print(j, "with HSF1's choice", a, "own", b, flush=True)
