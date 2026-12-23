"""KTP1 blind: move the whole box. python3 worlds.py name ... ; name = row:foot:mu, row in main R1 R2 R3 R4 R5 R6 rev X45 (mine: R5 and R4 together), mu = none or per Mpc; optional further fields: a number = step factor (0.5 = half steps); k1 = amendment A1's random kick, 1 km/s per axis (Gaussian, my seed 7122, the same for every world; n2, n3 = amendment A2's further throws, seeds 7123, 7124) given to all galaxies where the forward run starts. Order inside: backward 3.8 Gyr without slow fall (kept in back_*.npz), then forward 3.8 Gyr."""
from blib import *; import time
ROW = {"main": {}, "R1": dict(held=3.), "R2": {}, "R3": dict(grow=.8), "R4": dict(merge=1), "R5": {}, "X45": dict(merge=1), "R6": dict(reach=8000.), "rev": dict(sign=-1.)}; TB = 3.8
def world(name):
    f = name.split(":"); row, foot, mu, sf, kick = f[0], f[1], None if f[2] == "none" else float(f[2]), ([float(q) for q in f[3:] if q[0] not in "kn"] + [1.])[0], ([float(q[1:]) for q in f[3:] if q[0] == "k"] + [0.])[0]; throw = ([int(q[1:]) for q in f[3:] if q[0] == "n"] + [1])[0]; fn = "_".join(f).replace(".", "p")
    if os.path.exists(f"{OUT}/world_{fn}.npz"): return
    w, c = time.time(), time.process_time(); g = start(foot); kw = dict(H=.02 * sf, ni=4, scheme=1); p = par(mu=mu, foot=foot, skin=700., **ROW[row]); t = tnow(p); N = np.random.default_rng(7121 + throw).normal(size=(len(g["x"]), 3))[g["order"]] * kick * CV        # kick in the file's order, so that it does not hang on my sorting
    if row in ("R5", "X45"): x, u, d, i = move(g["x"], g["u"] + N * A1, g, p, t, TB, **kw); a = lib.scale_factor(ct.byref(p), t + TB)
    else:
        bn = f"{OUT}/back_{row if row in ('R3', 'R6') else 'main'}_{sf:g}.npz"
        if not os.path.exists(bn):
            try: os.mkdir(bn + ".lock"); mine = True
            except FileExistsError: mine = False                              # another worker is making it
            while not mine and not os.path.exists(bn): time.sleep(5)
        if not os.path.exists(bn):
            k = dict(ROW[row]); [k.pop(q, None) for q in ("merge", "held", "sign")]; x, u, d, i = move(g["x"], g["u"], g, par(skin=700., **k), t, -TB, **kw); np.savez(bn + ".tmp.npz", x=x, u=u); os.replace(bn + ".tmp.npz", bn); print(f"backward {bn.split('/')[-1]}: wall {time.time() - w:.0f} s, CPU {time.process_time() - c:.0f} s, {i}", flush=True)
        z = np.load(bn); x, u, d, i = move(z["x"], z["u"] + N * lib.scale_factor(ct.byref(p), t - TB), g, p, t - TB, TB, ton=.5 if row == "R2" else -1., **kw); a = A1
    store(fn, g, x, u, a, d); print(f"{name}: wall {time.time() - w:.0f} s, CPU {time.process_time() - c:.0f} s, all pairs {i[0]:.0f}, near {i[1]:.0f}, lists {i[2]:.0f}, taken out {i[3]:.0f}", flush=True)
if __name__ == "__main__":
    for q in sys.argv[1:]: world(q)
