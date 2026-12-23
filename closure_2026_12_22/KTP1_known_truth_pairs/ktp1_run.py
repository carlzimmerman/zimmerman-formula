"""KTP1 sections 3 and 4: every world and row, moved and put through MGP1's selection. python3 -B ktp1_run.py <worker name> ; several workers may run at once, each takes the next free job; finished jobs are kept.
Output per job: _external_data/ktp1/out/<job>.npz with s (10 seeds x 4 rings), pair tables of seeds 1 and 2 with the half of the box. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from ktp1_lib import *; import time
O = X + "/out"; os.makedirs(O, exist_ok=True); DT = .025; NSUB = 40; NS = 10          # amendment A3: long step and the short steps in it; "half" halves both
BACK = {"b": {}, "bgrow": dict(grow=1), "breach": dict(reach=8000), "bhalf": dict(dt=DT / 2)}
ROW = {"main": ("b", {}), "R1": ("b", dict(held=3)), "R2": ("b", dict(lag=.5)), "R3": ("bgrow", dict(grow=1)), "R4": ("b", dict(merge=1)), "R5": (None, {}), "R6": ("breach", dict(reach=8000)), "half": ("bhalf", dict(dt=DT / 2)), "mut": ("b", dict(sign=-1)), "exact": ("b", {}), "kick10": ("b", {})}
KICK = {"exact": 0., "kick10": 10.}                                  # amendment A1: all others 1 km/s per axis
SHARED = ("R1", "R2", "mut")                                       # their run without slow fall is the main one
def jobs(full=None):
    """amendment A3, point 4: three kicks for the main worlds and two for the rows if the first three twins agree within 2 per cent, else amendment A2's six and three"""
    V = lambda f: (0, 2, WIN[f]); J = [("back", k, None, None) for k in ("b", "bhalf", "bgrow")]; n1, n2 = (6, 3) if full else (3, 2)
    for k in range(3): J += [("main", "canonical", None, k)] + ([("exact", "canonical", None, None)] if k == 0 else [])
    for k in range(3): J += [("main", "canonical", m, k) for m in (0, 2)] + [("half", "canonical", m, k) for m in (None, 0, 2)]
    for k in range(3): J += [("main", f, m, k) for f in FT for m in V(f) if (f, m) not in (("canonical", 0), ("canonical", 2))]
    J += [("main", "canonical", 1000, None)] + [("mut", f, 0, None) for f in FT]
    for k in range(n2): J += [(r, "canonical", None, k) for r in ("R5", "R4", "R3")] + [(r, f, V(f)[i], k) for i in range(3) for r in ("R5", "R1", "R4", "R3", "R2") for f in FT]
    for k in range(3): J += [("kick10", "canonical", m, k) for m in (None, 0, 2)]
    for k in range(3, n1): J += [("main", "canonical", None, k)] + [("main", f, m, k) for f in FT for m in V(f)]
    return [(a, b, c, d or None) for a, b, c, d in J + [("main", f, 3.5, None) for f in FT] + [("kick10", f, m, k) for k in range(3) for f in FT for m in V(f) if (f, m) not in (("canonical", 0), ("canonical", 2))]]
def wild():
    """True if the first three twins scatter by 2 per cent or more in some ring, None if not all are there"""
    p = [f"{O}/main_canonical_none{k}.npz" for k in ("", "@1", "@2")]
    if not all(map(os.path.exists, p)): return None
    s = np.array([np.load(x)["s"][:3].mean(0) for x in p]); return bool((s.std(0, ddof=1) / s.mean(0)).max() >= .02)
name = lambda j: f"{j[0]}_{j[1]}" + ("" if j[0] == "back" else "_none" if j[2] is None else f"_{j[2]}") + (f"@{j[3]}" if j[3] else "")
def desi_shape():
    p = X + "/desi.npz"
    if not os.path.exists(p): D = ML.desi(); np.savez(p + ".tmp.npz", **{k: v for k, v in D.items() if k != "W"}); os.replace(p + ".tmp.npz", p)
    z = np.load(p); return dict({k: z[k] for k in z.files}, W=1000.)
def do(j, tag):
    r, f, m, kk = j; fn = f"{O}/{name(j)}.npz"; t = time.time(); A = rows(ML.simbase())
    if r == "back": B, s = move(A, tag, T=T8, back=1, **dict(dict(dt=DT, nsub=NSUB), **BACK[f])); np.save(f"{O}/{name(j)}.npy", B); a = float(s.split()[1]); np.savez(fn, a=a); return f"{name(j)} {s} {time.time() - t:.0f} s"
    bk, kw = ROW[r]; kw = dict(dict(dt=DT, nsub=NSUB), **kw); a0 = A1
    if bk: A = np.load(f"{O}/back_{bk}.npy"); a0 = float(np.load(f"{O}/back_{bk}.npz")["a"])
    if m is not None: kw["mu"] = m
    A = kick(A, KICK.get(r, 1.), 11 + (kk or 0)) if KICK.get(r, 1.) else A; B, s = move(A, tag, f, T=T8, astart=repr(a0), **kw); a = A1 if bk else float(s.split()[1]); D = desi_shape(); S = []; keep = {}
    for k in range(1, (3 if kk else NS) + 1):
        q = sky(B, a, seed=k); S.append(ML.widths(q, ML.weights(q, D))[0][0])
        if k < 3: x = B[B[:, 10] > .5, 0]; keep.update({f"{c}{k}": q[c] for c in ("R", "dv", "l1", "l2", "d")}); keep[f"half{k}"] = x[q["a"]] % LBOX > LBOX / 2
    np.savez(fn, s=np.array(S), a=a, info=s, **({} if kk else dict(x=B[:, :6].astype("f4"), alive=B[:, 10] > .5)), **keep); return f"{name(j)} {s}; widths " + " ".join(f"{v:.0f}" for v in np.mean(S, 0)) + f"; {time.time() - t:.0f} s"
if __name__ == "__main__":
    w = sys.argv[1]
    if not os.path.exists(X + "/desi.npz"): desi_shape()
    while True:
        J = jobs(wild()); left = [j for j in J if not os.path.exists(f"{O}/{name(j)}.npz")]; go = None
        if not left: break
        for j in left:
            bk = None if j[0] == "back" else ROW[j[0]][0]
            if bk and not os.path.exists(f"{O}/back_{bk}.npz"): continue
            try: os.mkdir(f"{O}/{name(j)}.lock"); go = j; break
            except FileExistsError: continue
        if go is None: time.sleep(10); continue
        try: print(time.strftime("%H:%M"), do(go, "w" + w), flush=True)
        finally: os.rmdir(f"{O}/{name(go)}.lock")
