#!/usr/bin/env python3
"""WBM9, by the checker, own code, after the reading, no vote: (1) how the speed of strong-pull pairs hangs on redness, by median regression; (2) the matched comparison with 1 to 300 partners; (3) in place of partners a smooth middle line through ALL strong pairs, read at the weak pairs,
with one group of properties left out in turn: which property separates few partners from many?
  python3 -B wbm9_second.py     -> wbm9_second.out (by redirect).  Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode=True
import numpy as np, os; from scipy.spatial import cKDTree; from scipy.optimize import linprog
R=os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..",".."))+"/"; sys.path.insert(0,R+"closure_2026_12_23/WBJ4_hidden_share_from_motion_changes"); import wbj4 as C4
z=np.load(R+"_external_data/wbm_shared/pairs.npz"); A0={"can":9.3603e-11,"alt":1.1303e-10}; rng=np.random.default_rng(5)
def load(s):
    g=lambda k:z[f"{s}_main|{k}"]; S=np.load(os.path.join(C4.W.EXT[s],"stage_A.npz")); sid=S["source_id"]; o=np.argsort(sid)
    f=lambda c: np.stack([S[c][o[np.searchsorted(sid[o],g("source_id"+t))]].astype(float) for t in "12"],1)
    d=g("d_pc"); G=f("phot_g_mean_mag"); C=f("bp_rp"); MG=G-5*np.log10(d/10)[:,None]; i=np.argsort(MG,1); MG=np.take_along_axis(MG,i,1); C=np.take_along_axis(C,i,1)
    M=g("M1_msun")+g("M2_msun"); s_=g("sep_kAU"); u=g("v_perp_kms")/(29.7847*np.sqrt(M/(s_*1e3))); gN=6.6743e-11*M*1.98892e30/(s_*1e3*1.495978707e11)**2
    e=np.log(np.sqrt((f("pmra_error")**2+f("pmdec_error")**2).sum(1)/2)); return dict(MG=MG,C=C,d=d,u=u,gN=gN,e=e,ru=f("ruwe").max(1),s=s_,M=M,ok=np.isfinite(C).all(1))
P={s:load(s) for s in "UR"}
# running middle colour at each brightness, both samples together, my own track
mg=np.concatenate([P[s]["MG"].ravel() for s in "UR"]); cc=np.concatenate([P[s]["C"].ravel() for s in "UR"]); k=np.isfinite(cc); o=np.argsort(mg[k]); a,b=mg[k][o],cc[k][o]; n=301; ce=np.arange(150,len(a)-150,40); tr=np.array([np.median(b[i-150:i+151]) for i in ce])
for s in "UR": P[s]["x"]=P[s]["C"]-np.interp(P[s]["MG"],a[ce],tr)

NEWT, LAW = {"can": .017, "alt": .021}, {"can": .101, "alt": .118}            # WBM5's skies, near and far together, for 3 partners
def lad(X, y, w=None, it=60):
    """median regression by reweighting"""
    b = np.linalg.lstsq(X, y, rcond=None)[0]; w = np.ones(len(y)) if w is None else w
    for _ in range(it): r = w / np.maximum(abs(y - X @ b), 1e-3); b = np.linalg.solve((X * r[:, None]).T @ X, (X * r[:, None]).T @ y)
    return b
G = {"brightness": lambda p: [p["MG"][:, 0] - 5, p["MG"][:, 1] - 6.5, (p["MG"][:, 0] - 5) ** 2, (p["MG"][:, 1] - 6.5) ** 2], "colour": lambda p: [np.clip(p["x"][:, 0], -.3, .3), np.clip(p["x"][:, 1], -.3, .3)], "distance": lambda p: [np.log(p["d"] / p["d0"])], "error of motion": lambda p: [p["e"] + 3.5, (p["e"] + 3.5) ** 2], "RUWE": lambda p: [p["ru"] - 1]}
def design(p, m, leave=()): return np.stack([np.ones(m.sum())] + [np.where(np.isfinite(c), c, 0)[m] for k, f in G.items() if k not in leave for c in f(p)], 1)
for s in "UR": P[s]["d0"] = np.median(P[s]["d"])
def wmed(x, w): i = np.argsort(x); c = np.cumsum(w[i]); return x[i][np.searchsorted(c, c[-1] / 2)]
print("1. strong pairs (canonical): ln speed per mag of colour excess, brighter and fainter star; doubled = ln mass")
for s, nm in (("U", "near"), ("R", "far")):
    p = P[s]; m = (p["gN"] > 4 * A0["can"]) & p["ok"]; X = design(p, m); y = np.log(p["u"][m]); b = lad(X, y); B = np.array([lad(X, y, rng.exponential(size=m.sum()), 25)[5:7] for _ in range(60)]); print(f"   {nm}: {b[5]:+.2f} +- {B[:, 0].std():.2f}, {b[6]:+.2f} +- {B[:, 1].std():.2f}   sum {b[5] + b[6]:+.2f} +- {B.sum(1).std():.2f}")
def together(v, e): h = 1 / np.array(e) ** 2; return (np.array(v) * h).sum() / h.sum(), h.sum() ** -.5
print("2. matched comparison (all five properties), by number of partners: ln ratio and share of the boost read with WBM5's skies")
for f, a0 in A0.items():
    for K in (1, 3, 10, 30, 100, 300):
        v, e = [], []
        for s, unit in (("U", 30), ("R", 50)):
            p = P[s]; X = np.concatenate([p["MG"] / .3, p["C"] / .1, (p["d"] / unit)[:, None], (p["e"] / .15)[:, None], (p["ru"] / .1)[:, None]], 1); A, B = np.flatnonzero((p["gN"] < a0) & p["ok"]), np.flatnonzero((p["gN"] > 4 * a0) & p["ok"]); j = B[cKDTree(X[B]).query(X[A], k=K)[1].reshape(len(A), K)]; z = []
            for q in range(101):
                ra, rb = (rng.exponential(size=len(A)), rng.exponential(size=len(p["u"]))) if q else (np.ones(len(A)), np.ones(len(p["u"]))); z.append(np.log(wmed(p["u"][A], ra) / wmed(p["u"][j].ravel(), (ra[:, None] * rb[j]).ravel())))
            v.append(z[0]); e.append(np.std(z[1:]))
        t = together(v, e); print(f"   {f} {K:3d} partners, no limit on likeness: near {v[0]:+.3f} far {v[1]:+.3f} together {t[0]:+.3f} +- {t[1]:.3f}   share {(t[0] - NEWT[f]) / (LAW[f] - NEWT[f]):+.2f} +- {t[1] / (LAW[f] - NEWT[f]):.2f}", flush=True)
print("3. weak pairs over a smooth middle line through all strong pairs (statistical errors only)")
for f, a0 in A0.items():
    for leave in ((), ("brightness",), ("colour",), ("distance",), ("error of motion",), ("RUWE",), tuple(G)):
        v, e = [], []
        for s in "UR":
            p = P[s]; q, w = (p["gN"] > 4 * a0) & p["ok"], (p["gN"] < a0) & p["ok"]; X, Y, y, yw = design(p, q, leave), design(p, w, leave), np.log(p["u"][q]), np.log(p["u"][w]); z = [np.median(yw - Y @ lad(X, y))]
            for _ in range(60): r = rng.exponential(size=w.sum()); z.append(wmed(yw - Y @ lad(X, y, rng.exponential(size=q.sum()), 20), r))
            v.append(z[0]); e.append(np.std(z[1:]))
        t = together(v, e); print(f"   {f} {'all properties' if not leave else 'no property at all' if len(leave) == 5 else 'without ' + leave[0]:24s} near {v[0]:+.3f} far {v[1]:+.3f} together {t[0]:+.3f} +- {t[1]:.3f}   share {(t[0] - NEWT[f]) / (LAW[f] - NEWT[f]):+.2f} +- {t[1] / (LAW[f] - NEWT[f]):.2f}", flush=True)
