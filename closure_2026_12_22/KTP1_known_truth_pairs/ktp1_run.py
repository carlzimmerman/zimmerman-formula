"""KTP1 sections 3 and 4: every world and row, moved and put through MGP1's selection. python3 -B ktp1_run.py <worker name> ; several workers may run at once, each takes the next free job; finished jobs are kept.
Output per job: _external_data/ktp1/out/<job>.npz with s (10 seeds x 4 rings), pair tables of seeds 1 and 2 with the half of the box. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from ktp1_lib import *; import time
O = X + "/out"; os.makedirs(O, exist_ok=True); DT = .02; NS = 10
BACK = {"b": {}, "bgrow": dict(grow=1), "breach": dict(reach=8000), "bhalf": dict(dt=DT / 2)}
ROW = {"main": ("b", {}), "R1": ("b", dict(held=3)), "R2": ("b", dict(lag=.5)), "R3": ("bgrow", dict(grow=1)), "R4": ("b", dict(merge=1)), "R5": (None, {}), "R6": ("breach", dict(reach=8000)), "half": ("bhalf", dict(dt=DT / 2)), "mut": ("b", dict(sign=-1))}
SHARED = ("R1", "R2", "mut")                                       # their run without slow fall is the main one
def jobs():
    J = [("back", k, None, None) for k in BACK] + [("main", "canonical", None, None)] + [("main", f, m, None) for f in FT for m in MUS(f)] + [("half", "canonical", m, None) for m in (None, 0, 2)] + [("main", "canonical", 1000, None)]
    for r in ("R1", "R2", "R4", "R5", "R3", "R6"): J += ([] if r in SHARED else [(r, "canonical", None, None)]) + [(r, f, m, None) for m in (0, 2, .95, 3.5, 6.3) for f in FT for m in [WIN[f] if m == .95 else m]]
    return J + [("mut", f, 0, None) for f in FT]
name = lambda j: f"{j[0]}_{j[1]}" + ("" if j[0] == "back" else "_none" if j[2] is None else f"_{j[2]}")
def desi_shape():
    p = X + "/desi.npz"
    if not os.path.exists(p): D = ML.desi(); np.savez(p + ".tmp.npz", **{k: v for k, v in D.items() if k != "W"}); os.replace(p + ".tmp.npz", p)
    z = np.load(p); return dict({k: z[k] for k in z.files}, W=1000.)
def do(j, tag):
    r, f, m, _ = j; fn = f"{O}/{name(j)}.npz"; t = time.time(); A = rows(ML.simbase())
    if r == "back": B, s = move(A, tag, T=T8, back=1, **dict(dict(dt=DT), **BACK[f])); np.save(f"{O}/{name(j)}.npy", B); a = float(s.split()[1]); np.savez(fn, a=a); return f"{name(j)} {s} {time.time() - t:.0f} s"
    bk, kw = ROW[r]; kw = dict(dict(dt=DT), **kw); a0 = A1
    if bk: A = np.load(f"{O}/back_{bk}.npy"); a0 = float(np.load(f"{O}/back_{bk}.npz")["a"])
    if m is not None: kw["mu"] = m
    B, s = move(A, tag, f, T=T8, astart=a0, **kw); a = A1 if bk else float(s.split()[1]); D = desi_shape(); S = []; keep = {}
    for k in range(1, NS + 1):
        q = sky(B, a, seed=k); S.append(ML.widths(q, ML.weights(q, D))[0][0])
        if k < 3: x = B[B[:, 10] > .5, 0]; keep.update({f"{c}{k}": q[c] for c in ("R", "dv", "l1", "l2", "d")}); keep[f"half{k}"] = x[q["a"]] % LBOX > LBOX / 2
    np.savez(fn, s=np.array(S), a=a, info=s, x=B[:, :6].astype("f4"), alive=B[:, 10] > .5, **keep); return f"{name(j)} {s}; widths " + " ".join(f"{v:.0f}" for v in np.mean(S, 0)) + f"; {time.time() - t:.0f} s"
if __name__ == "__main__":
    w = sys.argv[1]; J = jobs()
    if not os.path.exists(X + "/desi.npz"): desi_shape()
    while True:
        left = [j for j in J if not os.path.exists(f"{O}/{name(j)}.npz")]; go = None
        if not left: break
        for j in left:
            bk = None if j[0] == "back" else ROW[j[0]][0]
            if bk and not os.path.exists(f"{O}/back_{bk}.npz"): continue
            try: os.mkdir(f"{O}/{name(j)}.lock"); go = j; break
            except FileExistsError: continue
        if go is None: time.sleep(10); continue
        try: print(do(go, "w" + w), flush=True)
        finally: os.rmdir(f"{O}/{name(go)}.lock")
