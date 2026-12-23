#!/usr/bin/env python3
"""ACW1, step 2: the least power any cold component can leave to light, from the maps of acw1_box.py.
    ACW1_OUT=<folder> python3 -B acw1_least.py <off|canonical|alt> <L> <N> <M> <seed> [a=0.500,0.667,0.800]  -> $ACW1_OUT/acw1_<web>_L.._s..._a....json
With the word bins at the end (web off only): every band on its own -> $ACW1_OUT/bins_off_...json
Needs the off maps of the same box (power of Newton's web). Rules: FROZEN_CRITERIA.md. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math, json, time
sys.dont_write_bytecode = True
import numpy as np, torch
DEV = torch.device("mps" if torch.backends.mps.is_available() else "cpu"); HERE = os.path.dirname(os.path.abspath(__file__)); OUTD = os.environ["ACW1_OUT"]; FB = 1 / 6.41; FC = 1 - FB; Om = 0.315; FOOT = ("canonical", "alt"); t0 = time.time()
web, L, N_, M_, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); NM = f"L{L:g}_N{N_}_M{M_}_s{seed}"; AA = next((q[2:].split(",") for q in sys.argv if q.startswith("a=")), ["0.667", "0.800", "0.500"]); EDG = np.exp(np.arange(math.log(2 * math.pi / L * 0.99), math.log(0.45 * math.pi * N_ / L) + 0.25, 0.25)); EDG = EDG[EDG <= 0.45 * math.pi * N_ / L * 1.0001]
class Grid:
    def __init__(s, m):
        k = 2 * math.pi / L * np.fft.fftfreq(m, 1 / m); kz = 2 * math.pi / L * np.fft.rfftfreq(m, 1 / m); t = lambda q, sh: torch.tensor(q.reshape(sh), dtype=torch.float32, device=DEV); s.m = m; s.k2z = t(kz, (1, 1, -1)); s.k2 = t(k, (-1, 1, 1)) ** 2 + t(k, (1, -1, 1)) ** 2 + s.k2z ** 2
    F = lambda s, f: torch.fft.rfftn(f)
    I = lambda s, f: torch.fft.irfftn(f, s=(s.m,) * 3)
class Least:
    """minimise sum s_b max(R_b - 1, 0) (or, sb None, the plain power per wave) over C >= 0 with mean fc, by splitting (ADMM): light's map l is solved wave by wave in closed form, C by the nearest allowed map.
    low = certificate, a number that NO allowed C can beat (lean/ACW1.lean, every_cold, taken at the map l - F): J(l) + <g, F - l> + min(g) x total of C, g the slope at l"""
    def __init__(s, G, Fk, PN):
        s.G, s.F_k = G, Fk.clone(); s.F_k[0, 0, 0] = 0; s.F = G.I(s.F_k); k = torch.sqrt(G.k2); s.nb = len(EDG) - 1; q = torch.bucketize(k.cpu(), torch.tensor(EDG, dtype=torch.float32)) - 1; q[(q < 0) | (q >= s.nb)] = s.nb; s.bin = q.to(DEV); s.w2 = torch.where(G.k2z > 0, 2.0, 1.0).expand(G.k2.shape).contiguous(); w = s.w2.cpu().flatten().double()
        s.n = torch.bincount(q.flatten(), w, minlength=s.nb + 1)[:s.nb].numpy(); s.kb = torch.bincount(q.flatten(), w * k.cpu().flatten().double(), minlength=s.nb + 1)[:s.nb].numpy() / s.n; s.Mv = s.F.numel(); s.nrm = s.n * np.asarray(PN) * s.Mv ** 2; s.fb = s.bin.flatten()
    def R(s, lk): p = (s.w2 * (lk.real ** 2 + lk.imag ** 2)).flatten(); return torch.zeros(s.nb + 1, device=DEV).index_add_(0, s.fb, p)[:s.nb].cpu().numpy().astype(float) / s.nrm
    @staticmethod
    def proj(Y, mean, neg=False, t=None):
        """nearest map with that mean and nothing below zero"""
        if neg: return Y - Y.mean() + mean, None
        N = Y.numel(); t = float(Y.mean()) - mean if t is None else t
        for _ in range(60):
            on = Y > t; n, q = torch.stack([on.sum().float(), torch.where(on, Y - t, torch.zeros_like(Y)).sum()]).cpu().tolist()
            if n == 0: t = float(Y.max()) - mean; continue
            d = (q - mean * N) / n; t += d
            if abs(d) < 1e-6 * mean: break
        return torch.clamp(Y - t, min=0), t
    def run(s, sb, its=int(os.environ.get("ACW1_ITS", "800")), neg=False, amount=1.0, floor=None, tol=0.04, tiny=0.002, warm=False):
        mean = FC * amount; base = torch.zeros_like(s.F) if floor is None else floor; free = mean - float(base.mean()); Mv = s.Mv; th = None
        fac = lambda rho: 2 / (rho * Mv) if sb is None else 2 * sb * Mv / (rho * s.nrm)
        Sig = float(s.F.std()) + 1e-12; rho = 2 / Mv if sb is None else 0.06 * Mv * float(np.exp(np.mean(np.log((sb / s.nrm)[sb > 0])))); C = base + free; U = torch.zeros_like(C); best = None
        if warm: C, U, rho, th = s.state
        for it in range(its):
            v = s.G.F(s.F + C - U)
            if sb is None: L = v / (1 + fac(rho)); L[0, 0, 0] = v[0, 0, 0]
            else:
                rv = s.R(v); al = 1 / (1 + fac(rho)); al = np.where(rv <= 1, 1.0, np.where(rv * al ** 2 >= 1, al, 1 / np.sqrt(np.maximum(rv, 1)))); L = v * torch.tensor(np.r_[al, 1.0], dtype=torch.float32, device=DEV)[s.bin]; L[0, 0, 0] = v[0, 0, 0]
            l = s.G.I(L); g = rho * (s.F + C - U - l); lr = 1.7 * l + (1 - 1.7) * (s.F + C); Cn, th = s.proj(lr - s.F + U - base, free, neg, th); Cn = base + Cn; U = U + lr - s.F - Cn; C = Cn
            if it % 25 == 24 or it == its - 1:
                lk = s.F_k + s.G.F(C); lk[0, 0, 0] = 0; L[0, 0, 0] = 0; e2 = lambda z: float((s.w2 * (z.real ** 2 + z.imag ** 2)).sum()) / Mv ** 2
                if sb is None: r, J, JL = None, e2(lk), e2(L)
                else: r = s.R(lk); J = float((sb * np.maximum(r - 1, 0)).sum()); JL = float((sb * np.maximum(s.R(L) - 1, 0)).sum())
                l0 = s.G.I(L); low = JL + float((g * (s.F - l0 + base)).double().sum() if DEV.type == "cpu" else (g * (s.F - l0 + base)).sum()) + float(g.min()) * free * Mv; top = low if best is None else max(low, best["low"]); keepC = C.clone() if best is None or J < best["J"] else keepC; best = dict(best if best is not None and J >= best["J"] else dict(R=None if r is None else r.tolist(), J=J), low=top, its=it + 1); best["gap"] = best["J"] - top
                if neg or best["J"] < tiny or best["gap"] < max(tol * best["J"], 0.004 if best["J"] < 0.02 else 0): break
        s.C = keepC; s.state = (C, U, rho, th); return best
def bins():
    """kinder than any one cold component: every band of wavelengths gets its own best one. What is kept per band is the proven bound (no allowed cold can leave less there), not the map found"""
    Q = Grid(min(128, M_)); T = lambda x: torch.tensor(x, device=DEV)
    for key in AA:
        Zo = np.load(os.path.join(OUTD, f"maps_off_{NM}_a{key}.npz")); a = float(Zo["a"]); one = np.ones(len(EDG) - 1); q = Least(Q, T(FB * Zo["b"] + FC * Zo["c"]), one); PN = q.R(q.F_k); fn = os.path.join(OUTD, f"bins_{web}_{NM}_a{key}.json"); r = json.load(open(fn)) if os.path.exists(fn) else {}
        for foot in FOOT:
            if foot in r: continue
            q = Least(Q, FB * T(Zo["b"]) - T(Zo["u_" + foot]) * Q.k2 * a / (1.5 * Om), PN); lo, hi = np.ones(len(one)), np.ones(len(one))
            for b in range(len(one)):
                v = q.run(np.eye(len(one))[b], tol=0.05, its=400); lo[b], hi[b] = 1 + max(v["low"], 0), 1 + v["J"]
            r[foot] = dict(k=q.kb.tolist(), A_bins=lo.tolist(), found=hi.tolist()); print(f"{web} {NM} a {key} {time.time() - t0:.0f} s {foot} bands: proven {np.round(lo, 2).tolist()}, found {np.round(hi, 2).tolist()}", flush=True); json.dump(r, open(fn, "w"))
if __name__ == "__main__" and "bins" in sys.argv: bins()
elif __name__ == "__main__":
    Q = Grid(min(128, M_)); T = lambda x: torch.tensor(x, device=DEV)
    for key in AA:
        Zo = np.load(os.path.join(OUTD, f"maps_off_{NM}_a{key}.npz")); Zw = Zo if web == "off" else np.load(os.path.join(OUTD, f"maps_{web}_{NM}_a{key}.npz")); a = float(Zw["a"]); one = np.ones(len(EDG) - 1); q = Least(Q, T(FB * Zo["b"] + FC * Zo["c"]), one); PN = q.R(q.F_k); r = {}; bk, ck = T(Zw["b"]), T(Zw["c"]); dq = Q.I(bk); own = FC * ck
        ph = lambda b, u, w=1.0: FB * b - w * T(u) * Q.k2 * a / (1.5 * Om); kc = 0.5 * (EDG[1:] + EDG[:-1]); SB = {"flat": one, "low": kc ** -0.5, "high": kc ** 0.5}; SB = {n: v / v.sum() for n, v in SB.items()}; say = lambda n, v: print(f"{web} {NM} a {key} {time.time() - t0:.0f} s {n}: J {v['J']:.4f}, none can beat {v['low']:.4f}, its {v['its']}", flush=True)
        if web == "off": q = Least(Q, FB * bk, PN); r["noL"] = dict(q.run(SB["flat"]), k=q.kb.tolist())                                              # check 2: no law
        for foot in (FOOT if web == "off" else (web,)):
            q = Least(Q, ph(bk, Zw["u_" + foot]), PN); F = q.F; o = dict(err=Zw["err_" + foot].tolist(), asis=q.R(q.F_k + own).tolist(), smooth_cold=q.R(q.F_k).tolist(), k=q.kb.tolist(), settled_raw=float(Zw["settled_raw"]))
            def three(q, nm):
                for n, sb in SB.items():
                    o[nm + n] = o[nm + "flat"] if n != "flat" and o[nm + "flat"]["J"] < 0.002 else q.run(sb, warm=n != "flat"); say(foot + " " + nm + n, o[nm + n])
                    if nm == "A_" and n == "flat": c = q.C; o["where"] = dict(below_mean=float(c[dq < 0].sum() / c.sum()), empty=float((c <= 0).float().mean()), corr=float(((c - c.mean()) * dq).mean() / (c.std() * dq.std())), dense=float(c[dq > 10].sum() / c.sum()), volume_below_mean=float((dq < 0).float().mean()))
            three(q, "A_")
            if L < 100: hi = one * (kc > 0.4); o["A_top"] = o["A_flat"] if o["A_flat"]["J"] < 0.002 else q.run(hi / hi.sum(), warm=True); say(foot + " A_top", o["A_top"])                       # beside: the small box asked for nothing on its longest waves
            if key == "0.667":
                if web == "off" and seed == 1: w0 = q.run(None, its=600, tol=0.005); Lw = F + Least.proj(-F, FC)[0]; o["fill"] = dict(found=w0["J"], exact=float(((Lw - Lw.mean()) ** 2).mean()))                          # check 3: water filling
                if web == "off": o["neg"] = q.run(SB["flat"], neg=True, its=100); o["two"] = q.run(SB["flat"], amount=2.0); o["half"] = Least(Q, ph(bk, Zw["u_" + foot], 0.5), PN).run(SB["flat"]); [say(foot + " " + n, o[n]) for n in ("neg", "two", "half")]
                if L < 100: fl = T(Zw["held"]); o["held_share"] = float(fl.mean() / FC); o["A_held"] = q.run(SB["flat"], floor=fl); say(foot + " A_held", o["A_held"])
            qs = Least(Q, ph(T(Zw["bs"]), Zw["us_" + foot]), PN); o["smooth"] = qs.run(SB["flat"]); say(foot + " smooth", o["smooth"])
            if "uq_" + foot in Zw: qb = Least(Q, ph(bk, Zw["uq_" + foot]), PN); o["B_asis"] = qb.R(qb.F_k + own).tolist(); three(qb, "B_")
            r[foot] = o; json.dump(r, open(os.path.join(OUTD, f"acw1_{web}_{NM}_a{key}.json"), "w"))
