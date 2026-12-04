#!/usr/bin/env python3
"""DR4TD2 second path (criteria FROZEN_CRITERIA.md, 263c937920, section 7): the matched wide profile's slope B, its L1
zero-distance limit and the line + step S, written anew.
Shared with the main path only as inputs: the catalogues' raw columns (parallaxes, angles, proper-motion differences,
magnitudes) through fa2_lib.load, the builder's mass-luminosity relation and physical constants (wbp), ASX1's STORED Newton
reference skies (float32 files; the main path regenerates them), and the pseudo-data skies' vtilde arrays.
Own arithmetic for d, s, M, M_abs, g_N and the data's vtilde; own np.percentile edges and np.digitize cells; own common-cell
rule implementation; per-cell sigma = median error 1.2533 SD / sqrt(n) / ref (+) SD of the 64 per-sky medians / ref / 8;
np.polyfit / weighted lstsq fits.  No bootstrap.
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import math, os, warnings
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_04", "DR4FA2_near_far_difference_replication"))
import fa2_lib as L  # noqa: E402  (load() and the stored-sky paths only)
sys.path.pop(0)
wbp, PZ = L.wbp, L.PZ
EDGES9 = [0, 100, 150, 200, 250, 300, 350, 400, 450, 500]


class Second:
    def __init__(self, smp):
        self.q = {}
        for t in ("U", "V"):
            r = smp[t]["raw"]
            p1, p2 = np.asarray(r["p1"], float), np.asarray(r["p2"], float)
            d = 500.0 / p1 + 500.0 / p2
            s_au = 1000.0 / p1 * np.asarray(r["th"], float)
            g1, g2 = np.asarray(r["g1"], float), np.asarray(r["g2"], float)
            dm = 5 * np.log10(d / 10.0)
            Mt = wbp.mass_of_MG(g1 - dm) + wbp.mass_of_MG(g2 - dm)
            v_ms = 4.74047e3 * np.hypot(np.asarray(r["dE"], float), np.asarray(r["dN"], float)) * d / 1000.0
            s_m = s_au / 1000.0 * wbp.KAU
            vt = v_ms / np.sqrt(wbp.G * Mt * wbp.MSUN / s_m)
            gN = wbp.G * Mt * wbp.MSUN / s_m ** 2
            self.q[t] = dict(d=d, s_au=s_au, vt=vt, lg=np.log10(gN), Mabs=np.maximum(g1, g2) - dm,
                             wide=(s_au >= 2000.0) & (s_au < 30000.0))
            z = np.load(PZ.SKY_IN[t])
            self.q[t]["REF"] = np.asarray(z["H0_v"], float)
        wl = np.concatenate([self.q[t]["lg"][self.q[t]["wide"]] for t in ("U", "V")])
        wa = np.concatenate([self.q[t]["Mabs"][self.q[t]["wide"]] for t in ("U", "V")])
        eg = np.percentile(wl, [100 * i / 6 for i in range(1, 6)])
        ea = np.percentile(wa, [100 * i / 5 for i in range(1, 5)])
        for t in ("U", "V"):
            qq = self.q[t]
            qq["cell"] = np.where(qq["wide"], np.digitize(qq["lg"], eg) * 5 + np.digitize(qq["Mabs"], ea), -1)
            qq["slice"] = np.digitize(qq["d"], EDGES9) - 1
        cnt = np.zeros((9, 30), int); npool = np.zeros(9, int)
        for j in range(9):
            t = "U" if EDGES9[j + 1] <= 250 else "V"
            m = (self.q[t]["slice"] == j) & (self.q[t]["cell"] >= 0)
            cnt[j] = np.bincount(self.q[t]["cell"][m], minlength=30); npool[j] = m.sum()
        best = None
        for i in range(9):
            for k in range(i + 1, 9):
                com = (cnt[i:k + 1] >= 20).all(0)
                if com.sum() < 4:
                    continue
                kept = cnt[i:k + 1][:, com].sum(1)
                if (kept / npool[i:k + 1]).min() < 0.15:
                    continue
                key = (k - i + 1, kept.sum())
                if best is None or key > best[0]:
                    best = (key, i, k, com)
        _, i, k, com = best
        self.js = list(range(i, k + 1))
        self.cells = np.flatnonzero(com)
        p = cnt[i:k + 1][:, com].sum(0).astype(float)
        self.p = p / p.sum()
        self.ent, self.x = [], []
        for j in self.js:
            t = "U" if EDGES9[j + 1] <= 250 else "V"
            qq = self.q[t]
            row = []
            alli = []
            for c in self.cells:
                idx = np.flatnonzero((qq["slice"] == j) & (qq["cell"] == c))
                alli.append(idx)
                Y = qq["REF"][:, idx]
                Ym = np.where(Y < 6.0, Y, np.nan)
                ref = float(np.median(Ym[np.isfinite(Ym)]))
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    per = np.nanmedian(Ym, axis=1)
                row.append((idx, ref, float(np.nanstd(per / ref, ddof=1) / 8.0)))
            self.ent.append((t, row))
            self.x.append(float(np.median(qq["d"][np.concatenate(alli)])))
        self.x = np.array(self.x)

    def data_vt(self):
        return {t: self.q[t]["vt"] for t in ("U", "V")}

    def evaluate(self, vt):
        l, s = [], []
        for t, row in self.ent:
            Dv, Sv = [], []
            for idx, ref, sm in row:
                x = vt[t][idx]
                x = x[x < 6.0]
                Dv.append(np.median(x) / ref - 1)
                Sv.append(math.hypot(1.2533 * np.std(x, ddof=1) / math.sqrt(len(x)) / ref, sm))
            Dv, Sv = np.array(Dv), np.array(Sv)
            l.append(float(np.dot(self.p, Dv))); s.append(float(math.sqrt(np.dot(self.p ** 2, Sv ** 2))))
        l, s = np.array(l), np.array(s)
        cB = np.polyfit(self.x / 100.0, l, 1, w=1 / s)
        inV = np.array([EDGES9[j] >= 250 for j in self.js], float)
        X = np.stack([np.ones(len(l)), self.x, inV], 1)
        sol = np.linalg.lstsq(X / s[:, None], l / s, rcond=None)[0]
        return dict(B=float(cB[0]), L1=float(cB[1]), S=float(sol[2]), js=self.js, ncell=len(self.cells))
