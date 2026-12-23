import sys, os; k = int(sys.argv[1]); sys.argv = ["x", "0"]; sys.path.insert(0, os.getcwd())
from hsf1b_run import *
J = [("canonical", 1e11, "10", i, sp) for sp in (0, 1) for i in (2, 4, 5)]; f, M, mu, i, sp = J[k]; D = os.path.join(EXT, "mu10fine"); os.makedirs(D, exist_ok=True); p = os.path.join(D, name(f, M, mu, i) + f"_sp{sp}")
one(p, f, M, mu, i, spread=sp, **FINE); z = np.load(p + ".npz"); q = np.cumsum(z["m"]); print((f, mu, i), "fine, HSF1's choice" if sp else "fine, own choice", verdict(z), "charge/M_b in 10 20 50 100:", np.round(np.interp([10, 20, 50, 100], z["R"], q) / M, 3), flush=True)
