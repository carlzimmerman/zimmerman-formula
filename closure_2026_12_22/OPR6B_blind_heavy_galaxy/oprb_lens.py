#!/usr/bin/env python3
"""OPR6B, lensing and the joint word (criteria sections 4 and 6; PLAN.md steps 3 and 4).
  python3 -B oprb_lens.py tables  -> model ring tables, arms' added ESD, controls (oprb_lens_tables.out, oprb_lens_added.json; cache in scratch)
  python3 -B oprb_lens.py mocks   -> forecast and 400 mocks; the real profile is not fitted (oprb_lens_mocks.out)
  python3 -B oprb_lens.py known   -> NWT32R's law without an edge on the data (oprb_lens_known.out)
  python3 -B oprb_lens.py cache canonical|alt -> rebuilds one footing's model table in scratch (OPRB_SCRATCH), about a minute
  python3 -B oprb_lens.py fit     -> every row, the word (oprb_lens_fit.out, .json)
  python3 -B oprb_lens.py wrong   -> sabotage 2 (oprb_lens_planted_wrong.out)
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import json, os, sys, time
import oprb_halo as H
import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.stats import chi2 as CHI2
from oprb_words import word, GA
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(HERE, "..", ".."); B21 = os.path.join(REPO, "real_research", "data", "lensing_rar", "brouwer2021_rar")
SCR = os.environ.get("OPRB_SCRATCH", HERE); GRID, FOOTS = H.GRID, H.FOOTS; T0 = time.time()
EDGE = np.geomspace(30.0, 3000.0, 16)                                             # kpc
MASS = {"published": (10.775, 10.953), "gate": (10.868, 11.042), "gate + early types": (10.971, 11.161)}; NR = 9
# ---------------- data
def data():
    prof = {b: np.loadtxt(os.path.join(B21, f"Fig-3_Lensing-rotation-curves_Massbin-{b}.txt")) for b in (1, 2, 3, 4)}; c = np.loadtxt(os.path.join(B21, "Fig-3_Lensing-rotation-curves_Massbins_covmatrix.txt"))
    lo = np.unique(c[:, 0]); rr = np.unique(c[:, 2].round(9)); C = np.full((4, 15, 4, 15), np.nan)                # placed by the file's own labels, not by order
    C[np.searchsorted(lo, c[:, 0]), np.searchsorted(rr, c[:, 2].round(9) - 1e-9), np.searchsorted(lo, c[:, 1]), np.searchsorted(rr, c[:, 3].round(9) - 1e-9)] = c[:, 4] / c[:, 6]; assert np.isfinite(C).all()
    D = np.array([prof[b][:, 1] / prof[b][:, 4] for b in (1, 2, 3, 4)]); E = np.array([prof[b][:, 3] / prof[b][:, 4] for b in (1, 2, 3, 4)]); return prof[3][:, 0], D, E, C
# ---------------- ring ESD of shells, closed form in R
def Jf(x): s = np.sqrt(np.clip(1 - x * x, 0, 1)); return np.where(x < 1, np.log1p(s) - s - np.log(2) + 1, 1 - np.log(2) + np.log(np.maximum(x, 1)))
def Pf(x): return 1 - np.sqrt(np.clip(1 - x * x, 0, 1))
def kernel(r, R1, R2): return (2 * (Jf(R2 / r) - Jf(R1 / r)) - (Pf(R2 / r) - Pf(R1 / r))) / (np.pi * (R2 ** 2 - R1 ** 2)) / 1e6     # Msun/pc^2 per Msun, kpc in
def ring_esd(r, m, nr=NR):
    """r (.., n) kpc rising, m mass inside; the first value sits at the centre, nothing beyond the last radius. -> (.., nr)"""
    mid = np.sqrt(r[..., 1:] * r[..., :-1]); dm = np.diff(m, axis=-1); out = []
    for i in range(nr):
        a, b = EDGE[i], EDGE[i + 1]; out.append((dm * kernel(mid, a, b)).sum(-1) + m[..., 0] * 2 * np.log(b / a) / (np.pi * (b * b - a * a)) / 1e6)
    return np.stack(out, -1)
# ---------------- neighbours (arm N)
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_nb_iso.npz")
def counts():
    z = np.load(ISO); ln = np.load(os.path.join(REPO, "real_research", "data", "lensing_rar", "lr_lenses.npz")); ex = z["ex230"].astype(float); Ng = z["Ng"]; gM = (np.arange(len(Ng)) // 16) % 15; ed = [8.5, 10.3, 10.6, 10.8, 11.0]; n = []
    for b in range(4):
        s = (ln["logM"] >= ed[b]) & (ln["logM"] < ed[b + 1]); j = np.clip(np.floor((np.log10(ln["Mgal"][s]) - 9.6) / 0.1).astype(int), 0, 14); w = np.bincount(j, minlength=15) / s.sum()
        n.append(sum(w[k] * ex[gM == k].sum(0) / Ng[gM == k].sum() for k in range(15) if w[k] > 0 and Ng[gM == k].sum() > 0))
    return np.concatenate([[0.0], z["RHO"]]), z["ME"][:-1] + 0.05, np.array(n)
class Spread:
    """mean fraction of a circle of radius rho round a neighbour that lies inside the lens's disc R; neighbours even in area over each distance bin"""
    def __init__(self, se, rho_max, nq=10, ns=8, nrho=150, nr=NR):
        self.re = np.geomspace(0.5, rho_max, nrho + 1); rm = np.sqrt(self.re[1:] * self.re[:-1]); x, w = np.polynomial.legendre.leggauss(nq); self.nr, self.nq, self.w = nr, nq, w
        R = np.concatenate([np.exp((np.log(EDGE[i]) + np.log(EDGE[i + 1])) / 2 + x * np.log(EDGE[i + 1] / EDGE[i]) / 2) for i in range(nr)] + [EDGE[:nr + 1]]); s1, s2 = se[:-1], se[1:]
        self.K = np.zeros((len(R), len(s1), nrho))
        for q in range(ns):
            s = np.sqrt(s1 ** 2 + (q + 0.5) / ns * (s2 ** 2 - s1 ** 2)); self.K += np.arccos(np.clip((rm[None, None] ** 2 + s[None, :, None] ** 2 - R[:, None, None] ** 2) / (2 * rm[None, None] * s[None, :, None]), -1, 1)) / np.pi / ns
        self.P = np.clip((R[:, None] ** 2 - s1[None] ** 2) / (s2 ** 2 - s1 ** 2)[None], 0, 1)
    def m2(self, r, m):
        """projected mass of each body inside the edges self.re"""
        mid = np.sqrt(r[:, 1:] * r[:, :-1]); dm = np.diff(m, axis=1); return m[:, :1] + np.stack([(dm * np.where(mid <= e, 1.0, Pf(np.minimum(e / mid, 1)))).sum(1) for e in self.re], 1)
    def esd(self, n, r, m):
        M2 = self.m2(r, m); pt = M2[:, 0]; ring = np.diff(M2, axis=1); S = n @ ring; t = np.einsum("Rsp,sp->R", self.K, S) + self.P @ (n @ pt); k = self.nr * self.nq; q = t[:k].reshape(self.nr, self.nq); e = t[k:]
        lnw = np.log(EDGE[1:self.nr + 1] / EDGE[:self.nr]); return (2 * (q * self.w).sum(1) * lnw / 2 - np.diff(e)) / (np.pi * (EDGE[1:self.nr + 1] ** 2 - EDGE[:self.nr] ** 2)) / 1e6
# ---------------- rule 6's layout outside R_3 (arm E)
def layout_extra(f, lm):
    """radii (kpc) from R_3 outwards and the mass added there; linear in log M between the stored nodes, z 0.3, variant c"""
    L = np.load(os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule", "rgk1_layout.npz")); fi = list(L["foots"]).index(f); vi = list(L["variants"]).index("c"); zi = int(np.abs(L["ZG"] - 0.3).argmin()); i = int(np.floor((lm - L["LMG"][0]) / 0.05 + 1e-9)); t = (lm - L["LMG"][i]) / 0.05
    R = float(H.R3(10 ** lm)); r = R * np.exp(np.linspace(0, np.log(60), 1500)); nf = lambda y: np.log1p(y) - y / (1 + y); tot = 0; info = []
    for k, w in ((i, 1 - t), (i + 1, t)):
        q = {n: float(L[n][fi, vi, k, zi]) for n in ("X", "xs", "xta", "rM", "mt", "xset", "Cin", "CRs", "t", "mode")}; assert q["mode"] == 1; rM = q["rM"] / H.KPC
        def M3(x): x = np.asarray(x, float); return np.where(x <= q["xset"], np.minimum(np.sqrt(0.25 + x * x) - 0.5, q["X"]), q["Cin"] + q["t"] * (q["X"] * nf(np.minimum(x, q["xta"]) / q["xs"]) / q["mt"] - q["CRs"]))
        tot = tot + w * (M3(r / rM) - M3(R / rM)); info.append((q["xset"] * rM, q["xta"] * rM))
    return r, 10 ** lm * tot, R, info
# ---------------- statistic
DG = np.linspace(-0.6, 0.6, 1201)
class Lens:
    def __init__(self, tab, mass, add, C, idx, prior):
        """tab: (lm nodes, ESD (mu, lm, ring)); add (mu, 2, NR); idx: list of (bin 0/1, ring); C among idx"""
        lm, T = tab; self.pr = prior; self.n = len(idx); self.W = np.linalg.inv(np.linalg.cholesky(C)); m = np.zeros((len(GRID), len(DG), self.n)); sp = CubicSpline(lm, T, axis=1)
        for a, (b, i) in enumerate(idx): m[:, :, a] = sp(mass[b] + DG)[:, :, i] + add[:, b, i][:, None]
        self.m = m; self.wm = m @ self.W.T; self.m2 = (self.wm ** 2).sum(-1) + (DG / prior) ** 2
    def model(self, j, d=0.0): i = int(np.argmin(np.abs(DG - d))); return self.m[j, i]
    def chi2(self, D):
        """D (.., n) -> least chi2 and its d, per mu_K: (.., mu)"""
        D = np.atleast_2d(D); w = D @ self.W.T; c = (w ** 2).sum(-1)[:, None, None] - 2 * np.einsum("an,mdn->amd", w, self.wm) + self.m2[None]; k = np.clip(c.argmin(-1), 1, len(DG) - 2); g = lambda o: np.take_along_axis(c, (k + o)[..., None], -1)[..., 0]
        a, b, e = g(-1), g(0), g(1); den = a - 2 * b + e; x = np.where(den > 0, (a - e) / (2 * np.where(den > 0, den, 1)), 0); x = np.clip(x, -1, 1); return b - (a - e) * x / 4, DG[k] + x * (DG[1] - DG[0])
def curves(stem="oprb_curves_fit"): return json.load(open(os.path.join(HERE, stem + ".json")))
def judge(f, L, D, DSv, s, use_p=True):
    """D the data vector (or None: curves alone)"""
    tfS = np.zeros(len(GRID)) if s is None else np.array([0.0] + [1 / x ** 2 for x in s]); dS = np.zeros(len(GRID)) if DSv is None else np.asarray(DSv)
    if L is None: return word(dS, tfS, f), None, None, None
    c, d = L.chi2(D); c, d = c[0], d[0]; cf = L.chi2(L.model(0))[0][0]; p = CHI2.sf(c, L.n); return word(c - c[0] + dS, cf - cf[0] + tfS, f, lambda i: p[i]), c, d, p

if __name__ == "__main__":
    mode = sys.argv[1]; LOG = []; J = {}
    def P(s): print(s, flush=True); LOG.append(s)
    P(f"OPR6B lensing, step '{mode}'. Information only; adopts nothing; footings never pooled."); RR, DD, EE, CC = data()
    IDX = [(b, i) for b in (0, 1) for i in range(7)]; cov = lambda idx: np.array([[CC[2 + a, i, 2 + b, j] for (b, j) in idx] for (a, i) in idx]); vec = lambda idx: np.array([DD[2 + b, i] for (b, i) in idx])
    if mode == "tables":
        e = np.abs(np.sqrt(np.einsum("aiai->ai", CC)) / EE - 1).max(); P(f"published row: covariance diagonal against the released errors, all 60 points, largest difference {e:.1e} -> {'PASS' if e < 0.02 else 'FAIL'}"); mid = np.sqrt(EDGE[1:] * EDGE[:-1]); P(f"ring centres against the released radii: {np.abs(RR / 1e-3 / mid - 1).max():.3f}")
        r = 100.0 * np.exp(np.linspace(np.log(1e-4), 0, H.NIN + 1)); M = 1e12; e1 = ring_esd(r[None], np.full((1, len(r)), M))[0]; want = M * np.log(EDGE[1:NR + 1] / EDGE[:NR]) * 2 / (np.pi * (EDGE[1:NR + 1] ** 2 - EDGE[:NR] ** 2)) / 1e6; e2 = ring_esd(r[None], M * (r / 100.0)[None])[0]
        def m2(R): return M if R >= 100 else M / 100 * (100 - np.sqrt(1e4 - R * R) + R * np.arccos(R / 100))
        w2 = np.array([(2 * quad(lambda R: m2(R) / R, EDGE[i], EDGE[i + 1], points=[100] if EDGE[i] < 100 < EDGE[i + 1] else None, epsrel=1e-10)[0] - m2(EDGE[i + 1]) + m2(EDGE[i])) / (np.pi * (EDGE[i + 1] ** 2 - EDGE[i] ** 2)) / 1e6 for i in range(NR)])
        a, b = np.abs(e1 / want - 1).max(), np.abs(e2 / w2 - 1).max(); P(f"control 2: point mass {a:.1e}, cut isothermal sphere {b:.1e} -> {'PASS' if max(a, b) < 0.005 else 'FAIL'}")
        lm = np.arange(10.17, 11.775, 0.02); se, ml, n = counts(); sp = Spread(se, 400.0); q = np.zeros((90, 1)); q[np.searchsorted(se, 200.0) - 1] = 1; e3 = sp.esd(q, r[None] / 1e3, np.full((1, len(r)), M)); s_ = se[np.searchsorted(se, 200.0)]; far = EDGE[:NR] > s_
        P(f"neighbour projection, a point at 200 kpc: rings outside it {np.abs(e3[far] / want[far] - 1).max():.1e}, rings well inside {np.abs(e3[EDGE[1:NR + 1] < 180]).max() / want[4]:.1e}"); P(f"neighbours per lens (all distances, ordinary mass, Msun): bin 3 {(n[2] * 10 ** ml).sum():.2e}, bin 4 {(n[3] * 10 ** ml).sum():.2e}")
        add = {}
        for f in FOOTS:
            T = np.zeros((len(GRID), len(lm), NR)); AN = np.zeros((len(GRID), 2, NR)); AE = np.zeros((2, NR))
            for j, g in enumerate(GRID):
                rr, m, _, _ = H.solve(10 ** lm, g, f); T[j] = ring_esd(rr, m); rn, mn, _, _ = H.solve(10 ** ml, g, f); fin = np.isfinite(mn[:, -1]); k = np.where(fin)[0].max()
                if not fin.all(): P(f"   {f} mu_K {g:g}: neighbour bins without a static halo, log M_b {ml[~fin].round(2).tolist()}: {[float(n[b][:, ~fin].sum().round(5)) for b in (2, 3)]} neighbours per lens; shape of {ml[k]:.2f} used"); mn[~fin] = mn[k] / 10 ** ml[k] * 10 ** ml[~fin][:, None]
                for b in (0, 1): AN[j, b] = sp.esd(n[2 + b], rn, mn)
            chk = [abs(CubicSpline(lm, T[j], axis=0)(x) / ring_esd(*H.solve(10 ** x, GRID[j], f)[:2])[0] - 1).max() for j in (0, 6, 12, 14) for x in (10.7777, 11.3131)]; P(f"control 4 {f}: table against a direct solution {max(chk):.1e} -> {'PASS' if max(chk) < 0.003 else 'FAIL'}")
            for b in (0, 1):
                r_, m_, R_, inf = layout_extra(f, MASS["published"][b]); AE[b] = ring_esd(r_[None], m_[None])[0]; P(f"arm E {f} bin {b + 3}: R_3 {R_:.1f} kpc, layout's own {inf[0][0]:.1f} and {inf[1][0]:.1f} at its nodes, outer end {inf[0][1]:.0f} kpc, mass added {m_[-1] / 10 ** MASS['published'][b]:.1f} M_b")
            add[f] = dict(N=AN.tolist(), E=AE.tolist()); np.savez(os.path.join(SCR, f"oprb_lens_cache_{f}.npz"), lm=lm, T=T)
            for b in (0, 1):
                er = EE[2 + b, :NR]; P(f"   {f} bin {b + 3}: added ESD over the point's error, 9 rings. N at 0: " + " ".join(f"{x:.2f}" for x in AN[0, b] / er) + " | N at 3.5: " + " ".join(f"{x:.2f}" for x in AN[9, b] / er) + " | N at 6.3: " + " ".join(f"{x:.2f}" for x in AN[12, b] / er) + " | E: " + " ".join(f"{x:.2f}" for x in AE[b] / er)); P(f"   {f} bin {b + 3}: model at d = 0 over the error. 0: " + " ".join(f"{x:.2f}" for x in CubicSpline(lm, T[0], axis=0)(MASS['published'][b]) / er) + " | 3.5: " + " ".join(f"{x:.2f}" for x in CubicSpline(lm, T[9], axis=0)(MASS['published'][b]) / er))
        json.dump(dict(units="Msun/pc^2; arm N: footing > mu_K on the grid > bin 3, 4 > ring; arm E: bin > ring", mu_K=GRID, edges_kpc=EDGE[:NR + 1].tolist(), **add), open(os.path.join(HERE, "oprb_lens_added.json"), "w")); stem = "oprb_lens_tables"
    elif mode in ("mocks", "fit", "wrong"):
        aj = json.load(open(os.path.join(HERE, "oprb_lens_added.json"))); Z_ = {}
        for f in FOOTS: q = np.load(os.path.join(SCR, f"oprb_lens_cache_{f}.npz")); Z_.update({"lm": q["lm"], f: q["T"], f + "_N": np.array(aj[f]["N"]), f + "_E": np.repeat(np.array(aj[f]["E"])[None], len(GRID), 0)})
        z0 = np.zeros((len(GRID), 2, NR)); J25 = GRID.index(2.5)
        def lens(f, idx=IDX, mass="published", add=None, prior=0.2, C=None): return Lens((Z_["lm"], Z_[f]), MASS[mass], z0 if add is None else Z_[f"{f}_{add}"], cov(idx) if C is None else C, idx, prior)
    if mode == "known":                                                           # NWT32R row noE+0.0, law alone; its neighbours inside the lens's outer end are ordinary matter only
        se, ml, n = counts(); mids = np.sqrt(np.maximum(se[:-1], se[1] / 4) * se[1:]); sp = Spread(se, 1e5, nrho=220); Ly = np.load(os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule", "rgk1_layout.npz")); zi = int(np.abs(Ly["ZG"] - 0.3).argmin()); ML = (10.13, 10.57, 10.78, 10.96)
        for fi, (f, want) in enumerate((("canonical", (0.133, 0.184, 0.192)), ("alt", (0.094, 0.145, 0.152)))):
            r = np.geomspace(1e-2, 1e5, 3000); lw = lambda M: H.law(H.gm(M, f) / r ** 2) * r ** 2 / H.gm(1.0, f); own = ring_esd(np.tile(r, (4, 1)), np.array([lw(10 ** x) for x in ML])); hal = np.array([lw(10 ** (x + 0.095)) for x in ml]); pts = np.repeat(10 ** (ml + 0.095)[:, None], len(r), 1); rt = np.tile(r, (len(ml), 1))
            for lab, near in (("near neighbours as ordinary matter only, as in the source", True), ("all neighbours with halos (first reading, wrong for this row)", False)):
                nb = []
                for b in range(4):
                    k = int(np.abs(Ly["LMG"] - ML[b]).argmin()); rta = float(Ly["xta"][fi, 0, k, zi] * Ly["rM"][fi, 0, k, zi]) / H.KPC; ins = (mids < rta)[:, None] & near; nb.append(sp.esd(n[b] * ~ins, rt, hal) + sp.esd(n[b] * ins, rt, pts))
                mod = own + np.array(nb); got = []
                for lo, hi in ((0.08, 0.13), (0.15, 0.25), (0.28, 0.45)):
                    ii = [(b, i) for b in range(4) for i in range(NR) if lo <= RR[i] <= hi]; C = np.array([[CC[a, i, b, j] for (b, j) in ii] for (a, i) in ii]); m = np.array([mod[b, i] for b, i in ii]); y = np.array([DD[b, i] for b, i in ii]); Ci = np.linalg.inv(C); got.append(float(np.log10((m @ Ci @ y) / (m @ Ci @ m))))
                P(f"{f}, {lab}: " + " ".join(f"{g:+.3f} ({w:+.3f})" for g, w in zip(got, want)) + f" -> {'PASS' if all(abs(g - w) <= 0.03 for g, w in zip(got, want)) else 'FAIL'}")
        stem = "oprb_lens_known"
    if mode == "cache":                                                           # rebuilds the model table of one footing; the arms' added ESD is read from oprb_lens_added.json
        f = sys.argv[2]; lm = np.arange(10.17, 11.775, 0.02); np.savez(os.path.join(SCR, f"oprb_lens_cache_{f}.npz"), lm=lm, T=np.array([ring_esd(*H.solve(10 ** lm, g, f)[:2]) for g in GRID])); print("cache written"); sys.exit(0)
    if mode == "mocks":
        cs = curves("oprb_curves_power")
        for f in FOOTS:
            L = lens(f); s = np.array(cs[f]["s"]); m25 = np.array(cs[f]["mean25"]); cf, dfc = L.chi2(L.model(0)); cf, dfc = cf[0], dfc[0]; Tf = cf + np.concatenate([[0], 1 / s ** 2]); P(f"== {f}: forecast, data = the law at d = 0"); P("   mu_K        " + " ".join(f"{g:6g}" for g in GRID)); P("   Zf lensing  " + " ".join(f"{x:6.2f}" for x in np.sqrt(np.maximum(cf, 0)))); P("   Zf together " + " ".join(f"{x:6.2f}" for x in np.sqrt(np.maximum(Tf, 0)))); P("   d taken     " + " ".join(f"{x:+6.2f}" for x in dfc))
            rng = np.random.default_rng(20261222); ch = np.linalg.cholesky(cov(IDX))
            for nm, j0, j1, mean in (("0", 0, J25, 0 * s), ("2.5", J25, 0, m25)):
                d = np.clip(rng.normal(0, 0.2, 400), -0.6, 0.6); D = np.array([L.model(j0, x) for x in d]) + rng.standard_normal((400, 14)) @ ch.T; e = rng.standard_normal(400); c, _ = L.chi2(D); dS = np.array([[0] + [(1 - 2 * (m + x * q)) / q ** 2 for m, q in zip(mean, s)] for x in e])
                for lab, T in (("together", c - c[:, :1] + dS), ("lensing alone", c - c[:, :1])):
                    Z = np.sqrt(np.maximum(T - T.min(1)[:, None], 0)); P(f"   planted {nm}, {lab}: {GRID[j1]:g} put at 3: {(Z[:, j1] >= 3).mean():.3f}, at 5: {(Z[:, j1] >= 5).mean():.3f}; planted value itself at 3: {(Z[:, j0] >= 3).mean():.4f} -> {'PASS' if (Z[:, j0] >= 3).mean() <= 0.02 else 'FAIL'}")
        stem = "oprb_lens_mocks"
    if mode in ("fit", "wrong"):
        cs = curves()
        for f in FOOTS:
            s, dS = cs[f]["s"], cs[f]["DS"]
            if mode == "wrong":
                L0 = lens(f); w0 = judge(f, L0, vec(IDX), dS, s)[0]["word"]; pj = GRID.index(3.5) if w0 == "HEAVY GALAXIES SHUT IT" else 0; L = lens(f, C=cov(IDX) / 100); w, c, d, p = judge(f, L, L0.model(pj), None, None); P(f"== {f}: real word {w0}; planted mu_K = {GRID[pj]:g}, errors a tenth, no curves -> {w['word']} {w['tag']} (Z at the floor {w['Z'][GRID.index(H.FLOOR[f])]:.1f}): {'CHANGED, PASS' if w['word'] != w0 else 'DID NOT CHANGE, FAIL'}"); continue
            L = lens(f); w, c, d, p = judge(f, L, vec(IDX), dS, s); P(f"== {f}, main arm"); P("   mu_K    chi2_L      p       d      D_S       T       Z      Zf   grade")
            for i, g in enumerate(GRID): P(f"   {g:5g}  {c[i]:7.2f}  {p[i]:.4f}  {d[i]:+.3f}  {dS[i]:+7.2f} {w['T'][i]:+8.2f}  {w['Z'][i]:6.2f}  {w['Zf'][i]:6.2f}  {w['grades'][i]}")
            V = {}; alln = cs[f]["loo"]
            def add(nm, q): V[nm] = dict(word=q[0]["word"], tag=q[0]["tag"], tie=q[0]["tie"], best=q[0]["best"], allowed=q[0]["allowed"], Z=q[0]["Z"].tolist(), Zf=q[0]["Zf"].tolist(), T=q[0]["T"].tolist(), chi2=None if q[1] is None else q[1].tolist(), d=None if q[2] is None else q[2].tolist(), p_best=q[0]["p_best"])
            add("main", (w, c, d, p)); sub = lambda ix, **k: judge(f, lens(f, idx=ix, **k), vec(ix), dS, s)
            add("arm N", sub(IDX, add="N")); add("arm E", sub(IDX, add="E")); add("bin 3 alone", sub([x for x in IDX if x[0] == 0])); add("bin 4 alone", sub([x for x in IDX if x[0] == 1])); add("mass: gate", sub(IDX, mass="gate")); add("mass: gate + early types", sub(IDX, mass="gate + early types")); add("prior 0.1", sub(IDX, prior=0.1))
            add("lensing alone", judge(f, L, vec(IDX), None, None)); add("curves alone", judge(f, None, None, dS, s))
            for x in IDX: add(f"out: bin {x[0] + 3} at {RR[x[1]]:.3f} Mpc", sub([y for y in IDX if y != x]))
            for g, v in alln.items(): add(f"out: {g}", judge(f, L, vec(IDX), [0] + [(1 - 2 * a) / q ** 2 for a, q in zip(v["A"], v["s"])], v["s"]))
            wd = V["main"]["word"]; arms = {V[k]["word"] for k in ("main", "arm N", "arm E")}
            if wd != "NO POWER" and "HEAVY GALAXIES SHUT IT" in arms and "GAP LEFT" in arms: wd = "CANNOT TELL"; w["tag"] = ""
            turn = [f"{k} ({v['word']})" for k, v in V.items() if k != "main" and v["word"] != wd]; frag = bool(turn) or w["tie"]; P(f"   WORD {f}: {wd} {w['tag']}{' FRAGILE' if frag else ''}; best mu_K {w['best']:g} (p {w['p_best']:.4f}); tie {w['tie']}; allowed from the floor up {[(round(a, 2), round(b, 2)) for a, b in w['allowed']]}"); P("   word turns with: " + ("; ".join(turn) or "nothing"))
            info = {}; ix9 = [(b, i) for b in (0, 1) for i in range(9)]; keep = dict(V); V.clear(); add("9 radii", sub(ix9)); add("prior 0.3", sub(IDX, prior=0.3)); add("arms N and E at 9 radii: N", sub(ix9, add="N")); add("E, 9 radii", sub(ix9, add="E")); ci = os.path.join(HERE, "oprb_curves_info.json")
            if os.path.exists(ci): k = json.load(open(ci))[f]; add("all curve radii inside R_3", judge(f, L, vec(IDX), k["DS"], k["s"]))
            info = dict(V); P("   row                          word            best   p(best)  chi2_L(0)  d(0)   chi2_L(best) d(best)  Z at floor / 3.5 / 5 / 6.3   allowed"); jf, j35, j5, j6 = [GRID.index(x) for x in (H.FLOOR[f], 3.5, 5, 6.3)]
            for k, v in list(keep.items()) + [("(info) " + a, b) for a, b in info.items()]:
                if k.startswith("out: ") and not k.startswith("out: bin") and k not in ("out: UGC09133",) and v["word"] == wd: continue
                jb = GRID.index(v["best"]); P(f"   {k:28s} {v['word'] + ('*' if v['tag'] else ''):15s} {v['best']:4g}   " + (f"{v['p_best']:.4f}   {v['chi2'][0]:7.2f}   {v['d'][0]:+.3f}   {v['chi2'][jb]:7.2f}   {v['d'][jb]:+.3f}" if v["chi2"] else " " * 48) + f"   {v['Z'][jf]:.2f} / {v['Z'][j35]:.2f} / {v['Z'][j5]:.2f} / {v['Z'][j6]:.2f}   {[(round(a, 2), round(b, 2)) for a, b in v['allowed']]}")
            P("   * = [NO TEST THERE]; galaxies left out are listed only where they turn the word, and UGC09133"); J[f] = dict(word=wd, tag=w["tag"], fragile=frag, turns=turn, rows=keep, info=info)
        stem = {"fit": "oprb_lens_fit", "wrong": "oprb_lens_planted_wrong"}[mode]
    P(f"done [{time.time() - T0:.0f} s]"); open(os.path.join(HERE, stem + ".out"), "w").write("\n".join(LOG) + "\n")
    if J: json.dump(J, open(os.path.join(HERE, stem + ".json"), "w"), indent=1)
