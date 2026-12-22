"""LDR3 halo-line check: samples made by hl_pairs.py joined over axes and noise draws, with errors from redrawn galaxies (a galaxy seen along three axes is redrawn as one). kappa = 1/2, 5.41 and L* FITTED; footings never pooled"""
from hl_lib import *
def joined(sim, nm, no=0., seeds=(7,)):
    D = [dict(np.load(os.path.join(CA, f"p_{sim}_{nm}_{x}_{no:g}{'' if s == 7 else f'_s{s}'}.npz"))) for s in seeds for x in range(3)]; off = np.cumsum([0] + [len(d["lm"]) for d in D]); S = {k: np.concatenate([d[k] for d in D]) for k in D[0] if k != "i"}; S["i"] = np.concatenate([d["i"] + o for d, o in zip(D, off)]); S["mv"] = S["mv"].astype(float); S["rv"] = S["rv"].astype(float); S["gal"] = np.unique(np.c_[S["mv"], S["rv"]], axis=0, return_inverse=True)[1].ravel()
    if sim == "simba": S["mv"] = tovir(S["mv"], "200c", .192)
    S["lmt"] = S["lm"]; return ready(S)
def pairs_only(S, u):
    """keep some pairs; a host counts only if it still has one"""
    X = dict(S); [X.__setitem__(k, S[k][u]) for k in ("i", "R", "dv", "dl", "c", "r3", "same", "vr") if k in S]; return ready(X)
def line_id(S, nm, foot="canonical", nb=0, seed=5):
    """the line, first row, and redraws of whole galaxies"""
    g = S["gal"]; G = np.unique(g[S["i"]]); rng = np.random.default_rng(seed); M = [np.ones(len(g))]
    for b in range(nb): M.append(np.bincount(G[rng.integers(0, len(G), len(G))], minlength=g.max() + 1)[g].astype(float))
    npf = places(S, weights(S)); return peak(surface(S, held(nm, S, foot), foot, nm, np.array(M), npf, f"{id(S)}{rng.random()}"))
