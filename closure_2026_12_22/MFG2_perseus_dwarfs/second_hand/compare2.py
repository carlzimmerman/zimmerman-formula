#!/usr/bin/env python3
"""MFG2 second hand: which world fits the 59 radii? One start rule for every world: ln s = a + p ln(R_e/1.9) + q ln(M/3e8) [+ c ln(M/3e8)^2], scatter t.
  python3 compare2.py FOOT power           made-up samples only, true starts 1.6 R_e / 3 kpc; no measured radius is used but its published relative error
  python3 compare2.py FOOT words           the real radii
Options: quiet=70 (spread of the made-up skies 0.7 times) stack=1 (true radii held near the paper's stacks) smax=400 (no usual start beyond 4 R_e) tmin=30 (starts scatter by 0.3 at least) cutoff=55 (no radius under 0.55 kpc gets published; the least of the 78 is 0.58) var=base age=10 read=0 (0 counts, 1 even, 2 arrived clusters are one source) quad=1 full=1 (made-up skies' own spread and the chance to get a radius, instead of published errors) stud=1 drop=ID,ID plain=1 only=nuc n=200
-2 ln L everywhere; D(A over B) = value of B minus value of A. kappa = 1/2 FITTED. Information only, adopts nothing."""
import json, os, sys
import numpy as np; np.seterr(all="ignore")
from predict2 import sample, SS, ED, H
W = "LEHS"; LS = np.linspace(np.log(0.3), np.log(10), 47); C_ = 0.5 * (ED[1:] + ED[:-1]); PAIRS = [("L", "H"), ("L", "S"), ("E", "H"), ("E", "S"), ("L", "E"), ("H", "S")]
class Fit:
    def __init__(s, foot, var="base", age=10, read=0, quad=0, full=0, stud=0, drop=(), plain=0, only=None, fine=0, cutoff=0, smax=0, tmin=0, stack=0, quiet=0):
        z = np.load(os.path.join(H, "cache", f"tab_{foot}_{var}.npz")); S = sample(); assert [g["id"] for g in S] == list(z["ids"]); R = json.load(open(os.path.join(H, "..", "mfg2_data.json")))["R"]; ia = 1 if age == 10 else 0
        kp = np.array([g["id"] not in drop and (only is None or (g["nuc"] if only == "nuc" else g["NGC"] >= 15 if only == "rich" else g["logM"] >= 8 if only == "heavy" else g["logM"] < 8 if only == "light" else g["flag"] == 0)) for g in S]); S = [g for g, k in zip(S, kp) if k]; s.S = S; Re = np.array([g["Re"] for g in S]); s.x, s.z = np.log(Re / 1.9), np.array([g["logM"] for g in S]) * np.log(10) - np.log(3e8)
        r = np.array([R[g["id"]] for g in S]); s.y = np.log(r[:, 0] / Re); s.sg = np.hypot(0.5 * (r[:, 1] + r[:, 2]) / r[:, 0], 0.15); s.full, s.stud = full, stud; h = z["hist"][:, kp][:, :, :, ia, read].astype(float); d = z["det"][:, kp][:, :, :, ia, read]; 
        if cutoff: k0 = ED[None, :-1] >= np.log(0.01 * cutoff / Re)[:, None]; t0 = h.sum(3); h = h * k0[None, :, None]; d = d * h.sum(3) / np.maximum(t0, 1)   # radii below cutoff/100 kpc never get published
        mu = np.full(h.shape[:3], np.nan); l0 = np.log(SS)
        if plain: mu = np.log(np.maximum(z["true"][:, kp][:, :, :, ia], 0.05))
        else:
            n = h.sum(3); cs = np.cumsum(h, 3)
            for i in np.ndindex(*mu.shape):
                if n[i] >= 10: mu[i] = np.interp(0.5 * n[i], cs[i], ED[1:])
        s.mu = np.empty(mu.shape[:2] + (len(LS),)); s.det = np.empty_like(s.mu); s.pdf = None
        for w, i in np.ndindex(*mu.shape[:2]): ok = np.isfinite(mu[w, i]); s.mu[w, i] = np.interp(LS, l0[ok], mu[w, i][ok]); s.det[w, i] = np.interp(LS, l0, d[w, i])
        if quiet:                                                                             # the skies' spread about their median made smaller, quiet/100 times
            for i in np.ndindex(*h.shape[:3]):
                n = h[i].sum()
                if n >= 10: md = np.interp(0.5 * n, h[i].cumsum(), ED[1:]); h[i] = np.diff(np.interp(md + (ED - md) / (0.01 * quiet), ED, np.r_[0, h[i].cumsum()]))
        if full:
            K = np.exp(-0.5 * ((C_[:, None] - C_[None]) / 0.15) ** 2); K /= K.sum(1, keepdims=True); q = (h + 0.0) @ K; q = q + 0.02 / len(C_) * q.sum(3, keepdims=True) + 1e-3; q /= q.sum(3, keepdims=True) * 0.1; s.pdf = np.stack([[[np.interp(LS, l0, q[w, i, :, b]) for b in range(len(C_))] for i in range(len(S))] for w in range(4)]).transpose(0, 1, 3, 2)
        a = np.linspace(np.log(0.35), np.log(9), 27 if fine else 14); p = np.linspace(-1.5, 1.5, 13 if fine else 7); q = np.linspace(-0.9, 0.9, 25 if fine else 13); t = [0.1, 0.2, 0.3, 0.45, 0.6, 0.9] if fine else [0.1, 0.3, 0.5, 0.8]; c = np.linspace(-0.3, 0.3, 7) if quad else [0.0]
        s.G = np.array(np.meshgrid(a, p, q, t, c, indexing="ij")).reshape(5, -1).T.astype(np.float32); m = s.G[:, :1] + s.G[:, 1:2] * s.x + s.G[:, 2:3] * s.z + s.G[:, 4:5] * s.z ** 2; s.G = s.G[s.G[:, 3] >= 0.01 * tmin - 1e-6]; m = s.G[:, :1] + s.G[:, 1:2] * s.x + s.G[:, 2:3] * s.z + s.G[:, 4:5] * s.z ** 2; s.top = np.log(0.01 * smax) if smax else LS[-1]; s.m = np.clip(m, LS[0], s.top); s.W = np.exp(-0.5 * ((LS[None, None] - s.m[..., None]) / s.G[:, 3][:, None, None]) ** 2).astype(np.float32); s.W /= s.W.sum(2, keepdims=True); lt = np.log(np.maximum(z["true"][:, kp][:, :, :, ia], 0.05)); s.pen = [np.zeros(len(s.G)) for _ in range(4)]
        if stack:                                                                              # information: the paper's stacks (its table 1, half-number radius over mean R_e) as the true radii, 0.25 in ln
            for w in range(4):
                e = np.einsum("gik,ik->gi", s.W, np.array([np.interp(LS, l0, lt[w, i]) for i in range(len(S))], dtype=np.float32)); lm = np.array([g["logM"] for g in S])
                for c, v in ((7.5, 1.10), (8.5, 1.67), (9.0, 1.70)): s.pen[w] = s.pen[w] + ((e[:, abs(lm - c) < 0.5].mean(1) - np.log(v)) / 0.25) ** 2
        s.nd = [np.einsum("gik,ik->gi", s.W, s.det[w].astype(np.float32)) for w in range(4)] if full else None
    def like(s, w, y):
        """for every rule and galaxy: -2 ln of the chance of y"""
        if s.full: b = np.clip(((y - ED[0]) / 0.1).astype(int), 0, len(C_) - 1); f = s.pdf[w][np.arange(len(y)), :, b] * s.det[w]; return -2 * np.log(np.einsum("gik,ik->gi", s.W, f.astype(np.float32)) / np.maximum(s.nd[w], 1e-4) + 1e-12)
        d = (y[:, None] - s.mu[w]) / s.sg[:, None]
        if s.stud: from scipy.stats import t as T; f = T.pdf(d, 4) / s.sg[:, None]
        else: f = np.exp(-0.5 * d * d) / (2.5066282746 * s.sg[:, None])
        return -2 * np.log(np.einsum("gik,ik->gi", s.W, f.astype(np.float32)) + 1e-12)
    def draw(s, w, rule, rng):
        a, p, q, t, c = rule; m = np.clip(a + p * s.x + q * s.z + c * s.z ** 2, LS[0], s.top); l = np.clip(rng.normal(m, t), LS[0], LS[-1]); k = np.clip(np.searchsorted(LS, l), 1, len(LS) - 1); f = (l - LS[k - 1]) / (LS[k] - LS[k - 1]); i = np.arange(len(l))
        if s.full: P = s.pdf[w][i, k] * 0.1; cs = P.cumsum(1); b = (cs < rng.random((len(l), 1)) * cs[:, -1:]).sum(1).clip(0, len(C_) - 1); return ED[b] + 0.1 * rng.random(len(l))
        return s.mu[w][i, k - 1] * (1 - f) + s.mu[w][i, k] * f + rng.normal(size=len(l)) * s.sg
def opts(a): 
    o = dict(x.split("=") for x in a if "=" in x); return {k: (tuple(v.split(",")) if k == "drop" else v if k in ("var", "only", "grade") else int(v)) for k, v in o.items()}
def words(foot, o, n=300, boot=1000, verbose=True, gof=True):
    F = Fit(foot, **o); A = [F.like(w, F.y) for w in range(4)]; tot = np.array([(a.sum(1) + q).min() for a, q in zip(A, F.pen)]); kb = [int((a.sum(1) + q).argmin()) for a, q in zip(A, F.pen)]; rng = np.random.default_rng(7); N = len(F.y); B = rng.multinomial(N, np.full(N, 1 / N), boot).astype(np.float32); mb = np.stack([(a.astype(np.float32) @ B.T + q[:, None].astype(np.float32)).min(0) for a, q in zip(A, F.pen)]); out = dict(tot=dict(zip(W, tot)), p={}, D={}, share={}, best={}, start={})
    for w in range(4):
        ru = F.G[kb[w]]; lt = F.z < np.log(1e8 / 3e8); out["best"][W[w]] = [round(float(np.exp(ru[0])), 2)] + [round(float(q), 2) for q in ru[1:]]; out["start"][W[w]] = (float(np.exp(np.median(F.m[kb[w]][lt]))) if lt.any() else np.nan, float(np.exp(np.median(F.m[kb[w]][~lt]))))
        if gof: x = [(F.like(w, F.draw(w, ru, rng)).sum(1) + F.pen[w]).min() for _ in range(n)]; out["p"][W[w]] = float(np.mean(np.array(x) >= tot[w]))
    for a, b in PAIRS: i, j = W.index(a), W.index(b); d = mb[j] - mb[i]; D = tot[j] - tot[i]; out["D"][a + b] = float(D); out["share"][a + b] = float(np.mean(np.sign(d) == np.sign(D)))
    out["gal"] = {a + b: [(F.S[i]["id"], round(float(v), 2)) for i, v in sorted(enumerate(A[W.index(b)][kb[W.index(b)]] - A[W.index(a)][kb[W.index(a)]]), key=lambda t: -abs(t[1]))[:8]] for a, b in PAIRS}; return out, F, A, kb
def word(D, sh, a, b): return "CANNOT TELL" if abs(D) < 6 else (a if D > 0 else b) + (" PREFERRED" if sh >= 0.95 else " LEANS")
def show(foot, o, n=300, gof=True, tag=""):
    r, F, A, kb = words(foot, o, n, gof=gof)
    print(f"== {foot} {tag or o} ({len(F.y)} galaxies)")
    for w in W: print("   %s -2lnL %.1f%s best: s %.2f, p %.2f, q %.2f, scatter %.1f, bend %.2f | usual start, galaxies below/above 1e8 Msun: %.2f / %.2f R_e" % (w, r["tot"][w], "  p %.3f" % r["p"][w] if gof else "", *r["best"][w], *r["start"][w]))
    print("   " + " | ".join("%s over %s %+.1f (%.2f) %s" % (a, b, r["D"][a + b], r["share"][a + b], word(r["D"][a + b], r["share"][a + b], a, b)) for a, b in PAIRS), flush=True); return r
if __name__ == "__main__":
    foot, mode = sys.argv[1:3]; o = opts(sys.argv[3:]); n = o.pop("n", 300)
    if mode == "power":
        F = Fit(foot, **o); rng = np.random.default_rng(3); print(f"== made-up samples, {foot} {o}, {n} each; share in which the true world leads by 6 or more / is beaten by 6 or more, and the median lead")
        for nm, ru in (("1.6 R_e", (np.log(1.6), 0, 0, 0.3, 0)), ("3 kpc", (np.log(3 / 1.9), -1, 0, 0.3, 0)), ("as mass^0.2", (np.log(1.6), 0, 0.2, 0.3, 0)), ("1.6 R_e, scatter 0.5", (np.log(1.6), 0, 0, 0.5, 0))):
            for w in range(4):
                X = np.array([[F.like(v, y).sum(1).min() for v in range(4)] for y in (F.draw(w, ru, rng) for _ in range(n))]); d = X - X[:, w:w + 1]; print("  starts %-20s truth %s: " % (nm, W[w]) + " | ".join("over %s %.2f / %.2f (%+.1f)" % (W[v], (d[:, v] >= 6).mean(), (d[:, v] <= -6).mean(), np.median(d[:, v])) for v in range(4) if v != w), flush=True)
    else:
        r = show(foot, o, n)
        for k in ("LH", "LS", "EH", "ES"): print("   weigh most in", k, r["gal"][k])
