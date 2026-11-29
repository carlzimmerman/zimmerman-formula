#!/usr/bin/env python3
"""CLA4 reported-only diagnostic (AMENDMENTS.md A1, written before any graded number): the float32 force error of CLA3's
torch kernel (expansion |xi|^2 - 2 xi.xj + |xj|^2, then s[:3] - xi s[3]) on CLA3's own snapshots, emulated on the CPU in
float32 numpy for 1500 target particles inside R_3, against float64 direct differences. CPU only.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); C3 = os.path.join(HERE, "..", "CLA3_clumpy_dwarf_delivery", "runs"); OUT = []
def P(s): print(s, flush=True); OUT.append(s)
for f in ("cla3_H_T9.4_s8_N44_e1.npz", "cla3_H_T9.4_s8_N58_e0.444444.npz", "cla3_H_T9.4_s16_N58_e0.444444.npz"):
    z = np.load(os.path.join(C3, f), allow_pickle=True); meta = z["meta"].item(); m = meta["mass"].astype(np.float32)
    for zz in ("z0.3", "z0.0"):
        s = z["snaps"].item()[zz]; x = s["x"].astype(np.float32); c = s["c"]; e2 = np.float32(s["eps"] ** 2)
        r = np.sqrt(((x - c) ** 2).sum(1)); tg = np.where(r < 33.0)[0]; rng = np.random.default_rng(0); tg = rng.choice(tg, min(1500, tg.size), replace=False)
        x2 = (x * x).sum(1); xa = np.c_[x, np.ones(len(x), np.float32), x2].astype(np.float32); mx = np.c_[m[:, None] * x, m[:, None]].astype(np.float32)
        xi = x[tg]; xi2 = x2[tg][:, None]; Lm = np.c_[-2 * xi, xi2 + e2, np.ones_like(xi2)].astype(np.float32)
        w = np.maximum(Lm @ xa.T, np.float32(1e-3) * e2).astype(np.float32) ** np.float32(-1.5); sx = (w @ mx).astype(np.float32)
        a32 = sx[:, :3] - xi * sx[:, 3:4]
        x64 = x.astype(np.float64); d = x64[None, :, :] - x64[tg][:, None, :]; r2 = (d ** 2).sum(2) + float(e2)
        a64 = (m.astype(np.float64)[None, :, None] * d / r2[:, :, None] ** 1.5).sum(1)
        er = np.linalg.norm(a32 - a64, axis=1) / np.linalg.norm(a64, axis=1)
        P(f"{f} {zz}: |centre| {np.linalg.norm(c):.1f} kpc, eps {s['eps']:.3f} kpc; torch-kernel relative force error inside 33 kpc: median {np.median(er):.2e}, p90 {np.percentile(er, 90):.2e}, p99 {np.percentile(er, 99):.2e}")
open(os.path.join(HERE, "cla4_forcecheck.out"), "w").write("\n".join(OUT) + "\n")
