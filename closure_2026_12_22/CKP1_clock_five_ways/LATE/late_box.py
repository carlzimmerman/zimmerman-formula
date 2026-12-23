"""LATE step 1b: KTP1's box (all 257,879 simulated galaxies) with the push switched on only for the last t Gyr. Law, masses, steps: KTP1's own (amendment A3).
python3 -B late_box.py trunk0 | trunk1 | trunk2 | twin | main <foot> <mu> <t> | R5twin | R5 <foot> <mu>. main = started 3.8 Gyr back from KTP1's back_b (kick 1 km/s, seed 11), R5 = forward from the simulated sky, the push on from the start. -> box/<name>.npz with s[seed][ring]"""
from late_common import *
TG = (.6, 1.2, 2.1); O = HERE + "/box"; os.makedirs(O, exist_ok=True); ST = dict(dt=.025, nsub=40)
def step(A, a, T, foot="canonical", mu=None, tag=""):
    k = dict(ST, T=T, astart=repr(a)); k.update({} if mu is None else dict(mu=mu)); B, s = KL.move(A, tag + str(os.getpid()), foot, **k); return B, float(s.split()[1])
def look(B, a, nm): D = KL.desi_shape_(); S = [ML.widths(q, ML.weights(q, D))[0][0] for q in (KL.sky(B, a, seed=k) for k in range(1, 6))]; np.savez(f"{O}/{nm}.npz", s=np.array(S), a=a); print(nm, f"a {a:.4f}", np.round(np.mean(S, 0), 1).tolist(), flush=True)
def _d(): z = np.load(XK + "/desi.npz"); return dict({k: z[k] for k in z.files}, W=1000.)
KL.desi_shape_ = _d; sv = lambda n, B, a: np.savez(f"{TMP}/{n}.npz", B=B, a=a); ld = lambda n: (lambda z: (z["B"], float(z["a"])))(np.load(f"{TMP}/{n}.npz"))
if __name__ == "__main__":
    c = sys.argv[1]
    if c == "trunk0": A = KL.kick(np.load(XK + "/out/back_b.npy"), 1., 11); B, a = step(A, float(np.load(XK + "/out/back_b.npz")["a"]), .85); sv("s_mid", B, a); print("a", a)
    elif c == "trunk1": B, a = step(*ld("s_mid"), .85); sv("s_2.1", B, a); print("a", a)
    elif c == "trunk2": B, a = step(*ld("s_2.1"), .9); sv("s_1.2", B, a); B, a = step(B, a, .6); sv("s_0.6", B, a); print("a", a)
    elif c == "twin": B, a = step(*ld("s_0.6"), .6); look(B, a, "main_none")
    elif c == "main": f, m, t = sys.argv[2], float(sys.argv[3]), sys.argv[4]; B, a = step(*ld("s_" + t), float(t), f, m); look(B, a, f"main_{f}_{m:g}_{t}")
    else:
        f, m = (("canonical", None) if c == "R5twin" else (sys.argv[2], float(sys.argv[3]))); B, a, t = KL.kick(KL.rows(ML.simbase()), 1., 11), KL.A1, 0.
        for x in TG: B, a = step(B, a, x - t, f, m); t = x; look(B, a, f"R5_{f}_{'none' if m is None else f'{m:g}'}_{x}")
