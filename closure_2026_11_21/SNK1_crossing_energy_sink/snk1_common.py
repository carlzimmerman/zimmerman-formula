"""SNK1 shared helpers: run tags, loading, CLA4's analyse (copied), v_f per footing.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RUNS = os.path.join(HERE, "runs"); CLA4R = os.path.join(HERE, "..", "CLA4_relaxation_or_physics", "runs")
S = json.load(open(os.path.join(HERE, "cla4_setup.json"))); C = S["cosmo"]
FB, XS = S["FB_ref"], S["XS"]; G, H0, Om, OL, rhoc0 = C["G"], C["H0"], C["Om"], C["OL"], C["rhoc0"]
CFG = {"R2": (58, "0.444444", 58, "fix"), "E3": (66, "0.296296", 58, "fix")}
LIN = {9.4: 9.224, 9.0: 8.824, 10.45: 10.274}
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
KPC, MYR = 3.0856775814913673e19, 3.15576e13
A0K = {f: a * MYR ** 2 / KPC for f, a in A0.items()}          # kpc / Myr^2
FOOTS = ("canonical", "alt"); ZS = (0.0, 0.3); KS = (2, 3)
GRID = (8.0, 9.0, 9.4, 10.0, 10.45, 10.7, 10.9, 11.2, 11.5)
RRG = json.load(open(os.path.join(REPO, "closure_2026_11_21", "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
def tag(T, s, cid, sink=None, k=2, pref="snk1"):
    Ng, e, modes, mp = CFG[cid]
    return f"{pref}_H_T{T:g}_s{s}_N{Ng}_e{float(e):g}_m{modes}_fix" + (f"_sk{sink:g}_k{k}" if sink is not None else "")
def path(T, s, cid, sink=None, k=2):
    return os.path.join(RUNS, tag(T, s, cid, sink, k) + ".npz")
def cla4_path(T, s, cid): return os.path.join(CLA4R, tag(T, s, cid, pref="cla4") + ".npz")
def control_path(T, s, cid):
    return cla4_path(T, s, cid) if T == 9.4 else path(T, s, cid)
def loadf(f):
    if not os.path.exists(f): return None
    z = np.load(f, allow_pickle=True); return z["meta"].item(), z["snaps"].item()
def rowval(ft, z, k, lMb):
    rr = [RRG[f"{ft}|z{z}|k{k}|{g}"] for g in GRID]
    Rk = 10 ** float(np.interp(lMb, GRID, [math.log10(r["R_k_kpc"]) for r in rr]))
    return Rk, float(np.interp(lMb, GRID, [r["demand"] for r in rr]))
def Xlaw(x): return (-1 + math.sqrt(1 + 4 * x * x)) / 2
def own_mass(run, z):
    meta, sn = run; s = sn[f"z{z}"]; m = meta["mass"]
    r = np.sqrt(((s["x"] - s["c"]) ** 2).sum(1)); o = np.argsort(r); rs = r[o]
    Mp = np.cumsum(m[o]); M = Mp + s["Mbt"]; dens = M / (4 * math.pi / 3 * rs ** 3)
    i = np.where(dens >= S["rho_ta"][str(z)])[0].max()
    return math.log10((1 - FB) * M[i] / XS), r, rs, Mp, i
def vf2(ft, lMb): return math.sqrt(G * 10 ** lMb * A0K[ft])     # kpc^2 / Myr^2
def analyse(run, z):
    """CLA4's analyse (D_k, f_k at the run's own mass) plus D(R_k / 2) and Esink in M_b v_f^2."""
    meta, sn = run; s = sn[f"z{z}"]; m = meta["mass"]
    lMb, r, rs, Mp, i = own_mass(run, z); Cta = Mp[i]
    A = dict(lMb=lMb, rta=float(rs[i]), Nta=int(i + 1), cells={})
    Es = float(s.get("Esink", 0.0)) if isinstance(s, dict) else 0.0
    for ft in FOOTS:
        A[f"E_{ft}"] = Es / (10 ** lMb * vf2(ft, lMb))
        for k in KS:
            Rk, dem = rowval(ft, z, k, lMb); ins = r < Rk
            F = float(m[ins].sum() / Cta); fk = float(m[ins & (s["nperi"] >= k)].sum() / m[ins].sum()) if ins.any() else float("nan")
            xk = math.sqrt(dem * dem + dem); Xh = Xlaw(xk / 2); Fh = float(m[r < Rk / 2].sum() / Cta)
            A["cells"][(ft, k)] = dict(Rk=Rk, F=F, D=XS * F / dem, f=fk, Dhalf=XS * Fh / Xh, nin=int(ins.sum()))
    return A
