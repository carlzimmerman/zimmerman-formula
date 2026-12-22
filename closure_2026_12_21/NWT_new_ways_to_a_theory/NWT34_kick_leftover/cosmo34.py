"""NWT34 section 4: CK4's own solver and gates (ck4.py and ck4_geb.py executed read-only up to their known answers) with other sources
of escaped bits.  usage: cosmo34.py K1|K2|K3|KA   (NWT34_MUTATE=1: kick speeds read as v_k/3)."""
import os, sys, json, math, io, contextlib, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../../.."))
KIND = sys.argv[1]; MUT = os.environ.get("NWT34_MUTATE", "0") == "1"; TAG = "_MUTATE" if MUT else ""; sys.argv = ["x"]
CK = os.path.join(REPO, "closure_2026_11_07", "CK4_kicked_carrier_cosmology")
def load(fn, stop):
    p = os.path.join(CK, fn); s = open(p).read(); n = {"__file__": p, "__name__": "ck4_reused"}
    with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index(stop)], p, "exec"), n)
    return n
C = load("ck4.py", "# ---------------------------------------------------------------- known answers")
Gb = load("ck4_geb.py", "# sigma convergence on the primary halo")
trap = C["trap"]; lnM, Mg, solve3, vesc, lna_s, Fcoll = (C[k] for k in ("lnM", "Mg", "solve3", "vesc", "lna_s", "Fcoll")); hh = C["hh"]
VKS = [200., 300., 400., 500., 550., 600., 700., 800., 1000.]
LG = np.linspace(math.log(C["ai"]), 0.0, 6001); SP = C["CubicSpline"](lna_s[::-1], Fcoll[::-1], axis=0)
Hl = np.exp(np.interp(LG, C["lna_t"], C["lnH_t"])) * C["CKM"]                       # km/s/Mpc
tG = np.concatenate([[0], np.cumsum(0.5 * (1 / Hl[1:] + 1 / Hl[:-1]) * np.diff(LG))]) * 977.792; tG += 2 / 3 / Hl[0] * 977.792   # Gyr
VG = np.array([vesc(Mg, max(1 / math.exp(x) - 1, 0.0)) for x in LG]) / C["VESC_FAC"]  # v_vir(lna, M)
MU = (np.arange(400) + .5) / 200 - 1
def esc(vk, v, rule, where):
    """share that leaves a lump of circular speed v, and the mean square speed left (of all bits, zero for the held)."""
    if rule == "A": return np.ones_like(v), np.full_like(v, vk ** 2)
    if rule == "B": q = np.clip(vk ** 2 - (2.69 * v) ** 2, 0, None); return (q > 0) * 1.0, q
    if where == "edge": q = vk ** 2 + 2 * vk * v[..., None] * MU - v[..., None] ** 2
    else: q = vk ** 2 + 2 * vk * 1.05 * v[..., None] * MU + (1.05 ** 2 - 2.6 ** 2) * v[..., None] ** 2
    return (q > 0).mean(-1), np.clip(q, 0, None).mean(-1)
def finish(q, qesc, S):
    cum = lambda y: np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(LG))]); a = np.exp(LG); F = cum(qesc)
    return dict(lg=LG, Fesc=np.minimum(F, 1.0), Fconv=np.minimum(cum(q), 1.0), qesc=qesc, sig2=np.where(F > 0, cum(qesc * S / 3 * a ** 2) / np.maximum(F, 1e-300) / a ** 2, 0.0))
lo = LG < lna_s.min(); cl = np.clip(LG, lna_s.min(), lna_s.max())
dFx = SP.derivative()(cl); dFx[lo] = 0; FcL = np.clip(SP(cl), 0, 1); FcL[lo] = 0
def prod(kind, vk, par, rule):
    if MUT: vk = vk / 3
    if kind == "K1":
        if rule in "AB": return C["production"](vk, par, rule)
        im = int(np.searchsorted(lnM, math.log(par))); q = np.clip(np.array([np.interp(math.log(par), lnM, r) for r in dFx]), 0, None)
        w = np.clip(-np.gradient(dFx, lnM, axis=1), 0, None); w[:, :im] = 0; tot = trap(w, lnM, axis=1); P, V = esc(vk, VG, rule, "edge")
        ok = tot > 0; f = np.where(ok, trap(w * P, lnM, axis=1) / np.where(ok, tot, 1), 0); s = np.where(ok, trap(w * V, lnM, axis=1) / np.where(ok, tot, 1), 0)
        return finish(q, q * f, np.where(f > 0, s / np.maximum(f, 1e-30), 0))
    if kind == "K2": x0 = math.log(1 / (1 + par)); q = np.exp(-0.5 * ((LG - x0) / 0.005) ** 2); q /= trap(q, LG)
    else: q = np.exp(-tG / par) / par / Hl * 977.792; q[0] += (1 - math.exp(-tG[0] / par)) / (0.5 * (LG[1] - LG[0]))
    f = -np.gradient(FcL, lnM, axis=1); field = 1 - trap(f, lnM, axis=1); P, V = esc(vk, VG, rule, "in")
    pe = field + trap(f * P, lnM, axis=1); s = field * vk ** 2 + trap(f * V, lnM, axis=1); return finish(q, q * pe, s / np.maximum(pe, 1e-30))
kF, kgrid, zgrid = C["kF"], C["kgrid"], C["zgrid"]; zF = np.array([0., 2., 3., 4.]); PF = np.array([[C["MF"].pk_lin(k, z) for z in zF] for k in kF]); P1 = C["p1d"](PF); dref = solve3(kF, zF)
# GEB with suppressed power
zg = np.concatenate([np.linspace(0, 10, 11), np.linspace(12, 44, 17)]); KG = Gb["KG"][::6]; PG = np.array([[Gb["ME"].pk_lin(float(k), float(z)) for z in zg] for k in KG])
Rl = Gb["R_of_M"](Gb["PRIMARY"]["seed"] * 10 * (1 + Gb["ratio_dm"])); W2 = Gb["W"](KG * Rl) ** 2; kg2 = np.logspace(-2, math.log10(KG[-1]), 90); gref = solve3(kg2, zg)
def geb(pr):
    R = 1.0 if pr is None else np.array([np.interp(np.log(KG), np.log(kg2), r) for r in (solve3(kg2, zg, pr) / gref).T]).T
    s = np.sqrt(trap((KG ** 3 / (2 * math.pi ** 2) * W2)[:, None] * PG * R ** 2, np.log(KG), axis=0)); ls = C["CubicSpline"](np.log1p(zg), np.log(s)); out = []
    for lm in (7.7, 6.9):
        ts = Gb["t_obs"] - Gb["T_SAL"] * 0.1 / 0.9 * math.log(10 ** lm / 1e5); req = None; zc = None
        for nu in Gb["NUS"]:
            g = lambda z: math.log(nu / Gb["DELTA_C"]) + float(ls(math.log1p(z)))
            if g(0) < 0: continue
            zc = brentq(g, 0, 44) if g(44) < 0 else 44.
            if Gb["t_MC"](zc) <= ts: req = nu; break
        out.append(dict(logM=lm, nu_req=req, z_coll=zc, label=Gb["label"](req, ts)))
    return dict(rows=out, pass_=all(r["label"] in ("EASY", "RARE") for r in out))
geb0 = geb(None)
def grade(kind, vk, par, rule):
    pr = prod(kind, vk, par, rule); Rr = solve3(kgrid, zgrid, pr) / C["ref"]; rf, s8r, s80 = C["fs8_ratio"](Rr); gf = C["fs8_gate"](rf); RF = solve3(kF, zF, pr) / dref
    rat = C["p1d"](PF * RF ** 2) / P1; fz = lambda z: float(np.interp(math.log(1 / (1 + z)), LG, pr["Fesc"])); f7 = fz(7.0451); gb = geb0 if f7 <= 1e-3 else geb(pr)
    fo = float(rat[:, 1:].min()); gl = C["glc_of"](Rr)
    return dict(kind=kind, vk=vk, par=par, rule=rule, forest=[float(rat[:, j].min()) for j in (1, 2, 3)], forest_max=float(rat[:, 1:].max()), GFo=bool(np.all(np.abs(1 - rat[:, 1:]) <= 0.10)), Rf=[r["Rf"] for r in gf["rows"]], GF=gf["pass_"], GEB=gb["pass_"],
                nu_req=[r["nu_req"] for r in gb["rows"]], Fesc={str(z): fz(z) for z in (0, 1, 2, 3, 7)}, s8=s80, Pk={k: float(np.interp(math.log(k * hh), np.log(kF), RF[:, 0]) ** 2) for k in (0.1, 1., 5.)}, GLc_dchi2=gl["dchi2"],
                survives=bool(np.all(np.abs(1 - rat[:, 1:]) <= 0.10) and gf["pass_"] and gb["pass_"]))
if __name__ == "__main__":
    t0 = time.time()
    if KIND == "KA":
        MUT = False; ref = json.load(open(os.path.join(CK, "ck4.json")))["rows"]; bad = 0
        for r_ in ("A", "B"):
            for vk in (550., 600.):
                g = grade("K1", vk, 1e11, r_); rk = f"{r_}_{vk:g}_" + ("1e11" if r_ == "B" else "1e+11"); f = ref[rk]["GFo"]["ratio_min"]; d = abs(min(g["forest"]) - f); bad += d > 2e-3; print(f"KA CK4 {r_} v_k {vk:g}: forest min {min(g['forest']):.4f} record {f:.4f} sigma8 {g['s8']:.4f} record {ref[rk]['sigma8_ratio_z0']:.4f}")
        print("KA GEB no kick:", [(r["logM"], r["nu_req"], round(r["z_coll"], 3)) for r in geb0["rows"]], "record 14.616, 9.397"); bad += abs(geb0["rows"][0]["z_coll"] - 14.616) > .03
        g = grade("K1", 1e-3, 1e11, "E"); print("KA v_k 0:", g["forest"], g["s8"]); bad += abs(g["s8"] - 1) > 1e-9
        g = grade("K3", 600., 1e6, "A"); print("KA tau 1e6 Gyr:", g["forest"], g["s8"]); bad += abs(g["s8"] - 1) > 1e-2
        print("KA", "PASS" if not bad else "FAIL"); sys.exit(int(bad > 0))
    P = {"K1": [1e10, 1e11, 1e12], "K2": [.3, .5, 1., 1.5, 2., 3.], "K3": [3., 5., 10., 15., 20., 30., 50.]}[KIND]; rows = []
    for par in P:
        for vk in VKS:
            for rule in "EBA":
                g = grade(KIND, vk, par, rule); rows.append(g)
                print(f"{KIND} par {par:<6g} v_k {vk:<5g} {rule}: forest {' '.join('%.3f' % x for x in g['forest'])} {'ok ' if g['GFo'] else 'X  '} Rf {' '.join('%.3f' % x for x in g['Rf'])} {'ok ' if g['GF'] else 'X  '} GEB {g['nu_req']} {'ok ' if g['GEB'] else 'X  '} s8 {g['s8']:.3f} P(.1,1,5) {' '.join('%.3f' % x for x in g['Pk'].values())} Fesc(0,1,3,7) {g['Fesc']['0']:.3f} {g['Fesc']['1']:.3f} {g['Fesc']['3']:.3f} {g['Fesc']['7']:.1e} lens d {g['GLc_dchi2']:+.2f} -> {'SURVIVES' if g['survives'] else '-'}", flush=True)
    json.dump(rows, open(os.path.join(HERE, "cache", f"cosmo_{KIND}{TAG}.json"), "w")); print(f"{time.time() - t0:.0f} s")
