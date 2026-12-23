#!/usr/bin/env python3
"""DOR1 recomputation 1: NWT33's floor under every rule "the galaxy law on ordinary matter + a share (0 to 1) of the counted cold lump", on gate G11a (KRR, line 73.68), with the lens masses put right.
NWT33 found: no share that never falls with mass gets below 75.4 (canonical) / 77.1 (alt). That used the gate's stored lens masses, which NWT32R found 0.08 to 0.09 dex too heavy for the published bins.
One input is changed: the lens file (NWT32R's own settings). The response matrix is NWT14's, written out again from the harness's arrays; the floor is NWT33's own (lsq_linear, nnls).
    nice -n 10 python3 -B dor1_lensfloor.py SETTING    SETTING: stored | A | B | nb32 | gas32 | A_own | B_own | A_own-0.1 | A_own+0.1     -> $DOR1_TMP/floor_SETTING.json   (scratch)
    python3 -B dor1_lensfloor.py table                  -> dor1_lensfloor.out / .json
stored = the gate as it stands (known answer: 127.03 / 95.08 and 75.4 / 77.1); A = published cut and mass, early types + 0.15 kept (187.2 / 137.8); B = published cut and mass as in the paper (252.1 / 192.5);
gas32 = A with NWT32's gas (179.3 / 131.8); nb32 = gas32 with the neighbours counted round the lens list itself, as NWT32 did (171.5 / 124.6). The stored neighbour counts belong to the gate's wrong list, so
A_own and B_own = A and B with the neighbours of their own list (NWT32's count) are the fully repaired settings; they have no number on record. +-0.1: the pull 0.1 dex heavier or lighter, neighbours kept. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import lsq_linear, nnls
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..")); NWT = os.path.join(REPO, "closure_2026_12_21", "NWT_new_ways_to_a_theory"); TMP = os.environ.get("DOR1_TMP", os.path.join(HERE, "cache"))
SET = {"stored": ("gate", 1, 0, 0), "A": ("pub", 1, 0, 0), "B": ("pub", 0, 0, 0), "gas32": ("pubgas", 1, 0, 0), "nb32": ("pubgas", 1, 0, 1), "A_own": ("pub", 1, 0, 1), "B_own": ("pub", 0, 0, 1), "A_own-0.1": ("pub", 1, -0.1, 1), "A_own+0.1": ("pub", 1, 0.1, 1)}; FEET = ("canonical", "alt"); PUFFS = (1.0, 1.25, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0)
KNOWN = {"stored": (127.03, 95.08), "A": (187.2, 137.8), "B": (252.1, 192.5), "gas32": (179.3, 131.8), "nb32": (171.5, 124.6)}; LINE = 73.68


def response(NS, feet):
    """NWT14's matrix (nwt14_response.py, lines of its main part), from the harness's arrays"""
    RG, RMID, RS, UU, RO, RN, PG, SC, MJ, RR, HC = (np.asarray(NS[k]) for k in ("RG", "RMID", "RS", "UU", "RO", "RN", "PG", "SC", "MJ", "RR", "HC")); BINS = NS["BINS"]; n = len(RG); lr = np.log(RMID); K = np.zeros((len(RS), n - 1))
    for i, R in enumerate(RS):
        u = UU * math.acosh(max(RG[-1] / R, 1.0)); r = R * np.cosh(u); w = np.zeros(len(u)); w[1:] += 0.5 * np.diff(u); w[:-1] += 0.5 * np.diff(u); w *= 2 * r
        x = np.log(r); j = np.clip(np.searchsorted(lr, x, side="right") - 1, 0, n - 3); t = (x - lr[j]) / (lr[j + 1] - lr[j]); t = np.where(x < lr[0], 0.0, t); keep = x <= lr[-1]
        K[i] = np.bincount(j[keep], (w * (1 - t))[keep], n - 1) + np.bincount(j[keep] + 1, (w * t)[keep], n - 1)
    Sig = K / (4 * math.pi * RMID ** 2 * np.diff(RG)); g = Sig * RS[:, None] ** 2
    cum = np.vstack([np.zeros((1, n - 1)), np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(np.log(RS))[:, None], 0)]) * 2 * math.pi; M2 = np.hstack([np.ones((len(RS), 1)), math.pi * RS[0] ** 2 * Sig[:1] + cum])

    def ip(xq, xp, A): xq = np.log(xq); xp = np.log(xp); j = np.clip(np.searchsorted(xp, xq, side="right") - 1, 0, len(xp) - 2); t = np.clip((xq - xp[j]) / (xp[j + 1] - xp[j]), 0, 1)[:, None]; return A[j] * (1 - t) + A[j + 1] * t
    def esd(A, grid): return ip(RR, grid, (A / (math.pi * grid[:, None] ** 2) - np.gradient(A, np.log(grid), axis=0) / (2 * math.pi * grid[:, None] ** 2)) / 1e12)
    L15 = esd(ip(RO, RS, M2), RO); CP = ip(PG, RS, M2); dC = np.diff(CP, axis=0); FP, FT = NS["FP"], NS["FT"]; dall, dimf = 0.095, NS["FIMF"]["central"]; dnb = dall + 0.5 * dimf; lens = {}; R60 = {}; PT = {f: np.zeros((4, 15)) for f in feet}

    def add(f, lg, ib, m): a = R60.setdefault((f, round(float(lg), 4)), np.zeros((4, 15, n))); a[ib] += m
    for ib, b in enumerate(BINS):
        for t in (0, 1):
            for j in np.where(b["h"][t][0] > 0)[0]: lens.setdefault(round(HC[j] + dall + (dimf if t else 0.0), 4), np.zeros(4))[ib] += b["h"][t][0][j]
        lgm = b["lmG_med"] + dall + b["fe"] * dimf; Mg = 10 ** lgm; Rh = min(3.0, math.sqrt(NS["G"] * Mg * NS["MS"] / 1e-15) / NS["MPC"]); s = 0.68 * Rh; Ft = NS["frac"](RN[:, None], s, NS["PM"][None, :]); host = 0.013 * esd((RN > s)[:, None] * CP[:1] + Ft @ dC, RN)
        for f in feet:
            add(f, math.log10(3 * Mg), ib, host); ins = SC < NS["r_ta"](f, lgm, "c"); nn = NS["NCNT"][ib]; pm = np.zeros(len(RN))
            for j in range(len(MJ)):
                no = nn[:, j] * ~ins
                if np.any(no): add(f, math.log10(MJ[j]) + dnb, ib, esd((FP @ no)[:, None] * CP[:1] + np.einsum("rsp,s->rp", FT, no) @ dC, RN))
                pm += MJ[j] * 10 ** dnb * (FP @ (nn[:, j] * ins))
            PT[f][ib] = esd(pm[:, None], RN)[:, 0]
    for lg, w in lens.items():
        for f in feet:
            for ib in range(4): add(f, lg, ib, w[ib] * L15)
    return RG, {f: (np.array([k[1] for k in sorted(R60) if k[0] == f]), np.array([R60[k].reshape(60, n) for k in sorted(R60) if k[0] == f]), PT[f].reshape(60)) for f in feet}


def run(name):
    sys.path.insert(0, os.path.join(NWT, "NWT32R_blind_review")); sys.path.insert(0, os.path.join(NWT, "NWT33_wanted_share")); import r32_grade as Q
    Q.C = os.path.join(TMP, "r32c"); kind, early, sh, own = SET[name]; p = Q.lensfile(kind, sh) if kind != "gate" else os.path.join(Q.DATA, "lr_lenses.npz"); NS = Q.harness(os.path.join(Q.DATA, "lr_lenses.npz"))
    if kind != "gate": NS["ISO_NB"] = os.path.join(NWT, "NWT32_random_points", "cache", "nb_V8.npz") if own else Q.NBF; Q.relens(NS, Q.lensfile(kind, 0.0)); keep = NS["NCNT"]; Q.relens(NS, p); NS["NCNT"] = keep
    if not early: NS["FIMF"].update(central=0.0, top=0.0)
    RG, R = response(NS, FEET); print("matrix written", name, flush=True)
    import nwt33_lib as L
    assert np.allclose(RG, L.RG); W = np.linalg.cholesky(L.PK).T; out = {}
    for f in FEET:
        lga, R60, pt = R[f]; M = 10 ** lga; LL = L.lump_gal(M); LUMP = np.array([L.lump(m, RG * 1e3, 0.3, coldf=1.0) for m in LL]); m0 = pt + sum(R60[a] @ np.diff(L.base(M[a], RG * 1e3, f, True) * np.ones(len(RG)), prepend=0.0) for a in range(len(M))); o = dict(share0=L.krr(m0), puff={})
        for p in PUFFS:
            a = L.ev(L.puffed(lambda M_, k: 1.0, p), LL[:, None], np.maximum(RG, 1e-9)[None] * 1e3, "lens") * L.COLDF * LUMP; V = np.einsum("aik,ak->ai", R60, np.diff(a, prepend=0.0, axis=1)); n = len(V); T = np.tril(np.ones((n, n))); A = W @ V[:, L.IX].T; q = {}
            for lev in (1.0, 0.95):
                y = W @ (lev * L.DK - m0)[L.IX]; r = lsq_linear(A, y, (0, 1)); x, _ = nnls(np.r_[np.c_[A @ T, np.zeros(len(y))], 1e3 * np.ones((1, n + 1))], np.r_[y, 1e3], maxiter=20000); s = T @ x[:-1]
                q[str(lev)] = dict(free=float(2 * r.cost), rising=float(((A @ s - y) ** 2).sum()), one=float(L.krr(m0 + V.sum(0), lev * L.DK)), share={f"{g:.1f}": float(np.interp(g, lga, s)) for g in (10.0, 10.5, 11.0, 11.4)})
            o["puff"][str(p)] = q; print(f, p, q["1.0"], flush=True)
        out[f] = o
        np.savez(os.path.join(TMP, f"resp_{name}_{f}.npz"), RG=RG, lga=lga, R60=R60, m0=m0)
    json.dump(out, open(os.path.join(TMP, f"floor_{name}.json"), "w"), indent=1)


def table():
    O = []; P = lambda s="": (print(s), O.append(s)); J = {k: json.load(open(os.path.join(TMP, f"floor_{k}.json"))) for k in SET if os.path.exists(os.path.join(TMP, f"floor_{k}.json"))}; ok = True
    P("DOR1: lowest G11a score (KRR, 48 points, line 73.68) of 'the law on ordinary matter + any share 0 to 1 of the counted cold lump', data as published. Changed input: the lens masses. Footings never pooled.")
    for k, j in J.items():
        for i, f in enumerate(FEET):
            u = j[f]["puff"]; g = lambda w, lev="1.0": min((u[p][lev][w], float(p)) for p in u); c = k not in KNOWN or abs(j[f]["share0"] - KNOWN[k][i]) < 0.15; ok &= c; fr, ri, on = g("free"), g("rising"), g("one"); s = u[str(ri[1])]["1.0"]["share"]
            P(f"[{f:9s}] {k:9s} law alone {j[f]['share0']:6.1f} ({('known ' + str(KNOWN[k][i]) + ': ' + ('PASS' if c else 'FAIL')) if k in KNOWN else 'no number on record'}) | share never falling {ri[0]:5.1f} at puff {ri[1]:g} | free at every mass {fr[0]:5.1f} at puff {fr[1]:g} | the whole lump {on[0]:.1f} at puff {on[1]:g} | share there at log Mb 10, 10.5, 11, 11.4: " + " ".join(f"{v:.2f}" for v in s.values()) + f" | data 5 per cent lower: {g('rising', '0.95')[0]:.1f}, {g('free', '0.95')[0]:.1f}")
    if "stored" in J:
        for f, w in (("canonical", 75.4), ("alt", 77.1)): b = min(v["1.0"]["rising"] for v in J["stored"][f]["puff"].values()); c = abs(b - w) < 0.06; ok &= c; P(f"known answer, NWT33's own floor {f}: {b:.2f} against {w}: {'PASS' if c else 'FAIL'}")
    P("Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED."); open(os.path.join(HERE, "dor1_lensfloor.out"), "w").write("\n".join(O) + "\n"); json.dump(J, open(os.path.join(HERE, "dor1_lensfloor.json"), "w"), indent=1); sys.exit(0 if ok else 1)


if __name__ == "__main__": table() if sys.argv[1] == "table" else run(sys.argv[1])
