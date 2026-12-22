#!/usr/bin/env python3
"""NWT14 step 1: the exact response of the G11a harness (KRR B2_ISO1, loaded as nwt4_g11a.py loads it) to a thin shell of mass.
The harness only ever reads M(<r) on its own grid RG (3000 radii), and everything after that is linear. So its whole answer is a matrix acting on
the mass steps dm_k = M(RG_k) - M(RG_k-1) (dm_0 = the point mass). The matrix is written out from the harness's own arrays and then compared with
the harness itself on the law, dust and random step profiles.
    nice -n 10 python3 -B nwt14_response.py    -> cache/response.npz (not committed), nwt14_response.out / .json
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import sys, json, math
os.environ.pop("MUTATE", None)
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
FC = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_10", "FREECOLD", "fc_model.py")
src = open(FC).read(); cut = src.index("# ===================================================================== 2. K0")
NS0 = {"__file__": os.path.abspath(__file__), "__name__": "fc_model_exec"}
exec(compile(src[:cut], FC, "exec"), NS0)
np = NS0["np"]; NS = NS0["NS"]; FOOTS = NS0["FOOTS"]; P = NS0["P"]; check = NS0["check"]
nfw_pars, m_nfw, M3_BASE, NCNT, vec, g_krr = (NS0[k] for k in ("nfw_pars", "m_nfw", "M3_BASE", "NCNT", "vec", "g_krr"))
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}; X = 5.41; ZMOD = 0.3
QU = lambda f: A0[f] * NS0["MPC"] ** 2 / (NS0["G_SI"] * NS0["MSUN"])          # a0 r^2 / G in Msun, r in Mpc (as nwt4_g11a.py)
law = lambda M, r, f: 0.5 * M + np.sqrt(0.25 * M ** 2 + M * QU(f) * r ** 2)
def build(f, M3):
    NS["NCNT"] = NCNT["B2_ISO1"]; NS["M3_formB"] = M3; NS["_cache"].clear()
    try: return NS["components"]("B", f, 3, "central", "R6cX")
    finally: NS["M3_formB"] = M3_BASE; NS["_cache"].clear()
def m3(fun): return lambda f_, Mb, z, k=3, sup="R6cX", mult_=1.0, t1=False: (lambda r: fun(f_, Mb, np.asarray(r, float)))
if __name__ == "__main__":
    RG, RMID, RS, UU, RO, RN, PG, SC, MJ, RR, BINS, HC = (np.asarray(NS[k]) if k != "BINS" else NS[k] for k in ("RG", "RMID", "RS", "UU", "RO", "RN", "PG", "SC", "MJ", "RR", "BINS", "HC"))
    n = len(RG); lr = np.log(RMID); K = np.zeros((len(RS), n - 1))
    for i, R in enumerate(RS):                                             # Sigma(R) = 2 int rho(r) r du, rho interpolated in ln r exactly as np.interp does
        u = UU * math.acosh(max(RG[-1] / R, 1.0)); r = R * np.cosh(u); w = np.zeros(len(u)); w[1:] += 0.5 * np.diff(u); w[:-1] += 0.5 * np.diff(u); w *= 2 * r
        x = np.log(r); j = np.clip(np.searchsorted(lr, x, side="right") - 1, 0, n - 3); t = (x - lr[j]) / (lr[j + 1] - lr[j]); lo = x < lr[0]; t = np.where(lo, 0.0, t); keep = x <= lr[-1]
        K[i] = np.bincount(j[keep], (w * (1 - t))[keep], n - 1) + np.bincount(j[keep] + 1, (w * t)[keep], n - 1)
    Sig = K / (4 * math.pi * RMID ** 2 * np.diff(RG)); lrs = np.log(RS); g = Sig * RS[:, None] ** 2
    cum = np.vstack([np.zeros((1, n - 1)), np.cumsum(0.5 * (g[1:] + g[:-1]) * np.diff(lrs)[:, None], 0)]) * 2 * math.pi
    M2 = np.hstack([np.ones((len(RS), 1)), math.pi * RS[0] ** 2 * Sig[:1] + cum])          # rows RS, columns mass steps
    def ip(xq, xp, A):                                                    # np.interp along axis 0
        xq = np.log(xq); xp = np.log(xp); j = np.clip(np.searchsorted(xp, xq, side="right") - 1, 0, len(xp) - 2); t = np.clip((xq - xp[j]) / (xp[j + 1] - xp[j]), 0, 1)[:, None]; return A[j] * (1 - t) + A[j + 1] * t
    def esd(A, grid): return ip(RR, grid, (A / (math.pi * grid[:, None] ** 2) - np.gradient(A, np.log(grid), axis=0) / (2 * math.pi * grid[:, None] ** 2)) / 1e12)
    L15 = esd(ip(RO, RS, M2), RO); CP = ip(PG, RS, M2); dC = np.diff(CP, axis=0); FP, FT = NS["FP"], NS["FT"]
    dall, dimf = 0.095, NS["FIMF"]["central"]; dnb = dall + 0.5 * dimf; lens = {}; HOST = []; HM = []; NB = {}; PT = {}; RTA = {}
    for ib, b in enumerate(BINS):
        for t in (0, 1):
            for j in np.where(b["h"][t][0] > 0)[0]: lens.setdefault(round(HC[j] + dall + (dimf if t else 0.0), 4), np.zeros(4))[ib] += b["h"][t][0][j]
        lgm = b["lmG_med"] + dall + b["fe"] * dimf; Mg = 10 ** lgm; Rh = min(3.0, math.sqrt(NS["G"] * Mg * NS["MS"] / 1e-15) / NS["MPC"]); s = 0.68 * Rh
        Ft = NS["frac"](RN[:, None], s, NS["PM"][None, :]); HOST.append(0.013 * esd((RN > s)[:, None] * CP[:1] + Ft @ dC, RN)); HM.append(math.log10(3 * Mg))
        for f in FOOTS:
            ins = SC < NS["r_ta"](f, lgm, "c"); nn = NCNT["B2_ISO1"][ib]; pm = np.zeros(len(RN))
            for j in range(len(MJ)):
                no = nn[:, j] * ~ins
                if np.any(no): NB[(f, ib, j)] = esd((FP @ no)[:, None] * CP[:1] + np.einsum("rsp,s->rp", FT, no) @ dC, RN)
                pm += MJ[j] * 10 ** dnb * (FP @ (nn[:, j] * ins))
            PT[(f, ib)] = esd(pm[:, None], RN)[:, 0]
    jj = sorted({k[2] for k in NB}); lgl = np.array(sorted(lens)); WL = np.array([lens[k] for k in lgl]); lgn = np.log10(MJ[jj]) + dnb
    NBA = np.array([[[NB.get((f, ib, j), np.zeros((15, n))) for ib in range(4)] for j in jj] for f in FOOTS]); PTA = np.array([[PT[(f, ib)] for ib in range(4)] for f in FOOTS])
    HOST = np.array(HOST); HM = np.array(HM)
    lga = np.array(sorted({round(float(v), 4) for v in list(lgl) + list(lgn) + list(HM)}))
    rta = np.array([[NS["r_ta"](f, float(v), "c") for v in lga] for f in FOOTS])
    def pred(f, fun):                                                      # fun(Mb, r) = enclosed mass -> 60 numbers, through the matrix
        q = FOOTS.index(f) if isinstance(FOOTS, (list, tuple)) else list(FOOTS).index(f); st = lambda lg: np.diff(fun(f, 10 ** float(lg), RG), prepend=0.0); o = PTA[q].copy()
        for k, lg in enumerate(lgl): o += WL[k][:, None] * (L15 @ st(lg))[None, :]
        for k, lg in enumerate(lgn): d = st(lg); o += NBA[q, k] @ d
        for ib in range(4): o[ib] += HOST[ib] @ st(HM[ib])
        return o.reshape(60)
    def dust(Mb, r): c, R2 = nfw_pars((1 + X) * Mb, ZMOD); return X * Mb * m_nfw(np.minimum(r, R2) * c / R2) / float(m_nfw(c))
    rng = np.random.default_rng(5); sr = np.sort(10 ** rng.uniform(-2, 1.5, 12)); sa = rng.uniform(0, 1, 12)
    ARM = {"LAW": lambda f, Mb, r: law(Mb, r, f), "DL": lambda f, Mb, r: law(Mb + dust(Mb, r), r, f), "DB": lambda f, Mb, r: law(Mb, r, f) + dust(Mb, r),
           "steps": lambda f, Mb, r: law(Mb, r, f) + Mb * (Mb / 1e11) ** 0.3 * (sa[:, None] * (r[None, :] >= sr[:, None])).sum(0)}
    RES = {}; REF = {"LAW": (127.03, 95.08), "DL": (1831.81, 2514.45), "DB": (130.7, 149.1)}
    for a, fun in ARM.items():
        for q, f in enumerate(FOOTS):
            h = vec(build(f, m3(fun))); m = pred(f, fun); rel = float(np.max(np.abs(m - h)) / np.max(np.abs(h))); c = float(g_krr(m)["chi2"]); RES[f"{a}|{f}"] = dict(rel=rel, chi2=c, harness=float(g_krr(h)["chi2"]))
            check(f"matrix_{a}_{f}", rel <= 1e-8 and (a not in REF or abs(c - REF[a][q]) < 0.2), f"rel {rel:.1e}; chi2 {c:.4f}, harness {RES[f'{a}|{f}']['harness']:.4f}", "rel <= 1e-8 and the stored chi2")
    for f, ref in zip(FOOTS, (199.11175882823207, 195.8266541520)): c = g_krr(vec(build(f, M3_BASE)))["chi2"]; check(f"K0_{f}", abs(c / ref - 1) < 1e-9, f"{c:.6f}", f"{ref:.6f}")
    os.makedirs(os.path.join(HERE, "cache"), exist_ok=True)
    np.savez(os.path.join(HERE, "cache", "response.npz"), RG=RG, RR=RR, L15=L15, WL=WL, lgl=lgl, lgn=lgn, NBA=NBA, PTA=PTA, HOST=HOST, HM=HM, lga=lga, rta=rta, d=NS["dvec"], COV=NS["COV"], IX=NS["ALLIDX"], QU=np.array([QU(f) for f in FOOTS]), **{"G_" + k: v for k, v in NS["GIDX"].items()})
    P(f"lens masses {len(lgl)} ({lgl[0]:.2f} to {lgl[-1]:.2f}), neighbour masses {len(lgn)} ({lgn[0]:.2f} to {lgn[-1]:.2f}), hosts {np.round(HM, 3)}, distinct {len(lga)}")
    ok = all(v["pass_"] for v in NS0["CHECKS"].values()); json.dump(RES, open(os.path.join(HERE, "nwt14_response.json"), "w"), indent=1); open(os.path.join(HERE, "nwt14_response.out"), "w").write("\n".join(NS0["OUT"]) + "\n"); sys.exit(0 if ok else 1)
