"""AFTER THE READING, exploratory, no word rests on it. MOND's usual form with the Galaxy's outside pull: the cluster's own pull about 1.45 times Newton's. What would the stream be (asked slopes made with READER/efe_ask.py, tag E145), and which fits better? Clusters drawn again 200 times. Then the axis with and without the made-up stretch taken out."""
import sys, os; LANE = os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."); sys.path.insert(0, LANE)
from tid1_flow import *
c, m = flowload(); C = c.set_index("id"); AV = {t: flowasked(t) for t in ("fore", "E145", "L2")}
CS = table()["CST"]
def look(f, lab, n=200, cst=None):
    z = np.load(os.path.join(BIG, f)); i = np.isin(z["id"], AV["E145"].index); ids, G, E = z["id"][i], z["G"][i], z["E"][i]; U = C.loc[ids]; D = U.distance_50.values; r = np.nan_to_num(U.radial_velocity_error.values, nan=5.) / D; k = (U.age.values > 8) & (D < 2000); q_ = CS[U.o.values].astype(float); k = k if cst is None else k & ((q_ >= 15) if cst else (q_ < 15)); H = {}; o = []
    for t in AV:
        S = Stack(G[k], E[k], AV[t].loc[ids[k]], r[k]); b, d = S.read(60); q = 1 / (S.v + .006 ** 2); y = S.y - .92 * (S.X[:, 0] + S.X[:, 1]); x = S.X[:, 2]; g = (q * x * y).sum() / (q * x).sum(); H[t] = np.minimum((y - g * x) ** 2 * q, 9); o.append(f"{t} F {b[0]:+.2f} +- {d[0]:.2f} H {b[1]:+.2f}")
    e = H["fore"] - H["E145"]; N = k.sum(); e = e.reshape(-1, N).sum(0) if len(e) % N == 0 else e; g = np.random.default_rng(3); B = [e[g.integers(0, len(e), len(e))].sum() for _ in range(n)]; print(f"{lab:16s} {' | '.join(o)} | misfit of Newton less that of 1.45 times {e.sum():+.1f} +- {np.std(B):.1f}", flush=True); return ids[k], G[k], E[k], r[k], U[k]
R = look("flow_read.npz", "REAL"); [look(f"flowmock_tide_{s}.npz", f"made-up tide {s}") for s in range(1, 9)]
print("only the clusters that stand out clearly (CST over 15)"); look("flow_read.npz", "REAL", cst=True); [look(f"flowmock_tide_{s}.npz", f"made-up tide {s}", cst=True) for s in range(1, 9)]
print("only the others"); look("flow_read.npz", "REAL", cst=False); [look(f"flowmock_tide_{s}.npz", f"made-up tide {s}", cst=False) for s in range(1, 5)]
ids, G, E, r, U = R; A = AV["fore"].loc[ids]; f = phi(U)
for lab, h in (("with the made-up stretch taken out (strength free)", True), ("without it", False)):
    y = G[:, 0]; w = 1 / (E[:, 0] ** 2 + r ** 2 + .012 ** 2); X = np.stack([np.ones(len(y)), np.cos(2 * f), np.sin(2 * f)] + ([(A.ll - A.fll).values] if h else []), 1)
    def fit(j):
        b = np.linalg.lstsq(X[j] * w[j, None] ** .5, y[j] * w[j] ** .5, rcond=None)[0]
        for _ in range(20): e = (y[j] - X[j] @ b) * w[j] ** .5; q = w[j] * np.where(abs(e) < 4, (1 - (e / 4) ** 2) ** 2, 0); b = np.linalg.lstsq(X[j] * q[:, None] ** .5, y[j] * q ** .5, rcond=None)[0]
        return b
    b = fit(np.arange(len(y))); g = np.random.default_rng(5); B = np.array([fit(g.integers(0, len(y), len(y))) for _ in range(200)]); an = np.degrees(.5 * np.arctan2(B[:, 2], B[:, 1])); print(f"axis {lab}: P {1e3 * b[1]:+.1f} +- {1e3 * B[:, 1].std():.1f}, Q {1e3 * b[2]:+.1f} +- {1e3 * B[:, 2].std():.1f} km/s per kpc, axis {np.degrees(.5 * np.arctan2(b[2], b[1])):+.0f} +- {an.std():.0f} degrees")
