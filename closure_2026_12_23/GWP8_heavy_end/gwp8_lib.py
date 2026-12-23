"""GWP8 library: GWP4's fast galaxy program at the weights and cold supplies of LDR1's six bins (FROZEN_CRITERIA.md 4dcaa7a34c). x = switch over v*(z); x = 0: no push at all (ordinary halos).
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, math, os, sys, ctypes as C; sys.dont_write_bytecode = True; HERE8 = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE8, "..", "GWP4_switch_from_an_action"))
import gwp4_lib as W4, numpy as np; Q, FT = W4.Q, W4.FT; ROOT = W4.T.ROOT; BIG = ROOT + "/_external_data/gwp8/gal"; os.makedirs(BIG, exist_ok=True); LDR = ROOT + "/closure_2026_12_22/LDR1_weighed_ladder/"
END = "GWP8; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
XS = {"canonical": (.7071, .577, .5), "alt": (.7071, .5, .4)}; XV = lambda x: 1 / math.sqrt(2) if x == .7071 else x
_m, _h = json.load(open(LDR + "ldr1.json"))["lone by star mass"], json.load(open(LDR + "tmp/a4_2650/rival.json"))
HB = {f: _m[f]["H"] for f in FT}; LM = _m["lm"]; MB = {f: [h * 10 ** l for h, l in zip(HB[f], LM)] for f in FT}; COLD = [10 ** v["halo"] * 5.41 / 6.41 for v in _h]; NSIM = {f: [v["N"][i] for v in _h] for i, f in enumerate(FT)}
SUP, WS = (.45, 1., 2.24), (1 / 6, 2 / 3, 1 / 6); HIST = ((.5, (1.5, .3)), (.5, (3., 1.5)), (1., (1.5, .3)), (1., (3., 1.5))); RW = np.geomspace(2., 3000., 64)
def path(f, x, b, s, h): return BIG + "/%s_%g_b%d_s%d_h%d.json" % (f, x, b, s, h)
def galaxy(f, x, b, s, h, tau=W4.TAU, y0=.08, j=.35):
    M, W = MB[f][b], COLD[b] * SUP[s] / MB[f][b]; W4.fall(True); r, t = Q.grown(f, M, "HUBBLE", (W, *HIST[h]), streams=True, j=j, y0=y0, each=6); r.p.Ec, r.p.sc, r.p.form = 1e30, W4.SC["OWN", f] * math.sqrt(2) * XV(x) if x else 1e-3, 1; r.met, r.gone = np.zeros(len(r.R)), np.zeros(1)
    def go(ta, tb): r.steps += W4.NEW[1].slow(C.byref(r.p), ta, tb, r.R, r.v, r.m, r.reg, r.TD, r.Tw, r.E, r.L2, r.j, tau / Q.TU, .05, r.met, r.gone); assert np.isfinite(r.R).all()
    te = Q.T0 - .5 / Q.TU
    for tt in np.append(np.arange(1., te * Q.TU, 1.) / Q.TU, te): go(t, tt); t = tt
    g = [r.sample(RW, t)[3]]
    for tt in np.linspace(te, Q.T0, 26)[1:]: go(t, tt); t = tt; g.append(r.sample(RW, t)[3])
    g = np.mean(g, 0); R = Q.edge(M, f, y0); return dict(M=M, X=W, R=R, d=np.log10(g / (Q.A0[f] * Q.law(Q.gb(M, RW) / Q.A0[f]))).tolist())
def up(f, x, b, shift=0.):
    """pull over the law's at RW, mean over the runs of a bin with the frozen weights; shift: dex by which every supply is moved (parabola in the log of the supply through the three)"""
    u = np.array([np.mean([10 ** np.array(json.load(open(path(f, x, b, s, h)))["d"]) for h in range(4)], 0) for s in range(3)]); w = np.array(WS)
    if shift: l = np.log10(np.array(SUP)); u = np.array([sum(u[i] * np.prod([(q - l[k]) / (l[i] - l[k]) for k in range(3) if k != i]) for i in range(3)) for q in l + shift])
    return (w[:, None] * u).sum(0)
