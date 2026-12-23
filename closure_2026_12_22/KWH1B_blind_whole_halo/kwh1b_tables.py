"""KWH1B: light of the halos on CLF5's rings and mass grid, every mass solved directly. Tables go to _external_data/kwh1b, one file per part, restartable. No data.
python3 -B kwh1b_tables.py KIND FT MU  (KIND: WHOLE = core, gap, shell, theta 0.8; HALF = the same at theta 0.5, DEPARTURES D1; TERM = largest core alone; ONE = theta 0, charge from the centre)
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from kwh1b_halos import *; import time
sys.path.insert(0, os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock"))
STEPP = 6
def name(kind, ft, mu, k): return os.path.join(EXT, f"light_{kind}_{ft}_{mu:g}_{k:03d}.npz")
def shares(kind):
    import clf5_fit as F5; return XK if kind in ("WHOLE", "HALF") else F5.XF if kind == "ONE" else np.array([-1.])
def load(kind, ft, mu):
    import clf5_fit as F5; z = [np.load(name(kind, ft, mu, k)) for k in range(0, len(F5.LB), STEPP)]; return np.concatenate([a["o"] for a in z]), np.concatenate([a["q"] for a in z]), np.concatenate([a["inf"] for a in z])
if __name__ == "__main__":
    import clf5_fit as F5; kind, ft, mu = sys.argv[1], sys.argv[2], float(sys.argv[3]); use(dict(ONE=0, HALF=.5).get(kind, TH)); X = shares(kind)
    for k in range(0, len(F5.LB), STEPP):
        if os.path.exists(name(kind, ft, mu, k)): continue
        t = time.time(); O, Q, I = [], [], []
        for l in F5.LB[k:k + STEPP]:
            M = 10 ** l; xs = X
            if kind == "TERM": xs = [float(ell0(largest_core((mu / 1e3 * float(rM(M, ft))) ** 2)[0]) - 1)]
            o, q, inf = light(M, ft, mu, xs, F5.ED, kind == "ONE"); O.append(o); Q.append(q); J = inf["jumps"]; I.append([inf[v] for v in ("Xb", "xs", "several", "down", "miss", "Xmax", "off")] + [len(J)] + list(J[0] if J else (0, 0)))
        p = name(kind, ft, mu, k); np.savez(p + f".{os.getpid()}.npz", o=np.array(O), q=np.array(Q), inf=np.array(I)); os.replace(p + f".{os.getpid()}.npz", p); print(kind, ft, mu, k, f"{time.time()-t:.0f} s", flush=True)
