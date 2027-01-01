#!/usr/bin/env python3
"""OKZ1 part A: forecast (FROZEN_CRITERIA.md, committed alone before this program).

Can our own Gaia vertical-force measurement separate ODF1's flattened shape from the round reading RM-v, and where does
LCDM's halo predicted in advance sit? Models from ODF1's frozen tables (five baryon rows) and from KZD1's frozen LCDM
machinery; measurement errors from KZD1's printed per-cell stat errors and systematic shifts (kzd1_dr4.out), under three
budgets. No K_z is computed from any star. The only data column read is tentative_parallax_bias of KZD1's seen rows
(its median, to scale the parallax-bias shift per microarcsecond).
kappa = 1/2, 5.41 and L* FITTED; footings never pooled. Information only; adopts nothing.
Run: nice -n 10 python3 -B okz1_forecast.py            (OKZ1_SABOTAGE=X1|X2|X3 for the sabotage runs)
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, re, json, glob, math, io, contextlib, hashlib
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
ODF1 = os.path.join(ROOT, "closure_2026_12_31", "ODF1_off_disc_field")
KZD1 = os.path.join(ROOT, "closure_2026_12_02", "KZD1_vertical_force_self_built")
EXT = os.path.abspath(os.path.join(ROOT, "..", "_external_data", "kzd1_dr4"))
SAB = os.environ.get("OKZ1_SABOTAGE", "")
INTERP = os.environ.get("OKZ1_INTERP", "linear")      # "cubic": DEPARTURES.md D1, POST_HOC, information only
TABLE_SHA = {"canonical": "106e57863c5513e1c0fe7ff9bab19046d34d3ae4d8816016bcc870b3f2754138",
             "alt": "d678bc998865fc0513edbf525cda07ac93505744472d5211f7f3661beb7305ec"}
FOOTS = ("canonical", "alt")
ROWS = ("mcmillan2017", "low", "middle1", "middle2", "high")
R0 = 8.122
G_SI, MSUN, PC = 6.6743e-11, 1.98841e30, 3.0856775814913673e16
U = 2 * math.pi * G_SI * MSUN / PC ** 2          # m/s^2 per (Msun/pc^2) of K_z/2piG
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


CHECKS = []


def check(ok, msg):
    CHECKS.append(bool(ok)); P(f"  [{'PASS' if ok else 'FAIL'}] {msg}")


P("=" * 110)
P(f"OKZ1 part A forecast   sabotage: {SAB or 'none'}   interpolation in R: {INTERP}" + ("  (D1, POST_HOC, information only)" if INTERP != "linear" else ""))
P("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; information only; adopts nothing")
P("criteria sha256 " + sha(os.path.join(HERE, "FROZEN_CRITERIA.md")))
P("=" * 110)

# ------------------------------------------------------------------------------------------------ ODF1 models
T = {}
for f in FOOTS:
    p = os.path.join(ODF1, f"ODF1_TABLE_{f}.csv")
    check(sha(p) == TABLE_SHA[f], f"ODF1 table {f} is the frozen file")
    T[f] = pd.read_csv(p, comment="#")
COLS = {"ODF1": "total", "RMv": "round_reading_RMv", "alg": "algebraic_law", "newton": "newton_baryons"}
if SAB == "X1":
    COLS["ODF1"] = "round_reading_RMv"


class TabModel:
    """One ODF1 column on one baryon row; K_z/2piG and g_R in Msun/pc^2 units (positive = towards the plane / centre)."""

    def __init__(self, df, row, col, sub=None):
        d = df[df.baryon_row == row]
        self.Rg = np.sort(d.R_kpc.unique()); self.zg = np.sort(d.z_kpc.unique())
        def grid(name):
            a = d.pivot(index="R_kpc", columns="z_kpc", values=name).loc[self.Rg, self.zg].values
            return a
        self.gz = -grid(f"gz_{col}") / U; self.gR = -grid(f"gR_{col}") / U
        if sub is not None:
            self.gz = self.gz + grid(f"gz_{sub}") / U; self.gR = self.gR + grid(f"gR_{sub}") / U

    def _iz(self, z):
        j = int(np.argmin(np.abs(self.zg - z))); assert abs(self.zg[j] - z) < 1e-9, z; return j

    def _atR(self, arr, R):
        return np.array([np.interp(R, self.Rg, arr[:, j]) for j in range(arr.shape[1])])

    def _i(self, R, col):
        if INTERP == "cubic":
            from scipy.interpolate import CubicSpline
            return float(CubicSpline(self.Rg, col)(R))
        return float(np.interp(R, self.Rg, col))

    def Kz(self, R, z):
        return self._i(R, self.gz[:, self._iz(z)])

    def gRin(self, R, z):
        return self._i(R, self.gR[:, self._iz(z)])

    def column(self, R, z):
        """Sigma(<z) of this field's sources, Msun/pc^2: [K_z(z) - int_0^z (1/R) d(R g_R)/dR dz'] (g_R outward-signed)."""
        gRo = -self.gR                                           # outward-positive, as g_R of the table
        RgR = self.Rg[:, None] * gRo
        dRgR = np.gradient(RgR, self.Rg, axis=0) / self.Rg[:, None]   # central differences on the 0.5 kpc grid
        prof = np.array([self._i(R, dRgR[:, j]) for j in range(len(self.zg))])
        m = self.zg <= z + 1e-9
        return self.Kz(R, z) - float(np.trapz(prof[m], self.zg[m]))


def model_stats(M, Mb):
    """M: total-field model; Mb: Newtonian baryons; cold = M - Mb."""
    k11, k20 = M.Kz(R0, 1.1), M.Kz(R0, 2.0)
    e11, e20 = k11 - Mb.Kz(R0, 1.1), k20 - Mb.Kz(R0, 2.0)
    c11 = M.column(R0, 1.1) - Mb.column(R0, 1.1); c20 = M.column(R0, 2.0) - Mb.column(R0, 2.0)
    s = dict(S1=k11, S2=k20 / k11, S3=e11, S4=c11, S5=(c20 - c11) / 1800.0, S7=e20 / e11)
    for z in (1.1, 2.0):
        for R in (6.0, 10.0, 12.0):
            if z == 1.1 and R == 12.0:
                continue
            s[f"S6_R{R:g}_z{z}"] = M.Kz(R, z) / M.Kz(8.0, z)
    s["S8_z1.1"] = M.gRin(R0, 1.1) / M.gRin(R0, 0.0); s["S8_z2.0"] = M.gRin(R0, 2.0) / M.gRin(R0, 0.0)
    return s


MOD = {f: {} for f in FOOTS}
for f in FOOTS:
    for row in ROWS:
        Mb = TabModel(T[f], row, "newton_baryons")
        for name in ("ODF1", "RMv", "alg"):
            MOD[f].setdefault(name, {})[row] = model_stats(TabModel(T[f], row, COLS[name]), Mb)
        MOD[f].setdefault("baryons", {})[row] = dict(Kb11=Mb.Kz(R0, 1.1), Kb20=Mb.Kz(R0, 2.0))
P("\nK1: ODF1's K_z(R0, 1.1)/2piG, McMillan row, against its RESULT (92.7 / 97.3 ODF1, 74.9 / 76.3 RM-v)")
for f, a, b in (("canonical", 92.7, 74.9), ("alt", 97.3, 76.3)):
    x, y = MOD[f]["ODF1"]["mcmillan2017"]["S1"], MOD[f]["RMv"]["mcmillan2017"]["S1"]
    if SAB == "X1":
        a = b
    check(abs(x - a) <= 0.1 and abs(y - b) <= 0.1, f"{f}: ODF1 {x:.2f}, RM-v {y:.2f}")

# ------------------------------------------------------------------------------------------------ LCDM halo (KZD1 machinery)
src = open(os.path.join(KZD1, "kzd1_predict.py")).read()
head = src.split("\nLOG, CHK = [], []")[0]
NS = {"__file__": os.path.join(KZD1, "kzd1_predict.py"), "__name__": "kzd1_head"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(head, "kzd1_head", "exec"), NS)
LCDMPred, quantities, MASSES, CENSUS, KZU = NS["LCDMPred"], NS["quantities"], NS["MASSES"], NS["CENSUS"], NS["KZ_UNIT"]
assert abs(NS["R0"] - R0) < 1e-9
PJ = json.load(open(os.path.join(KZD1, "kzd1_predictions.json")))["predictions"]["footing_independent"]["LCDM_predicted"]
halo, dev = [], 0.0
for i, Mh in enumerate(MASSES):
    for var in CENSUS:
        pm = LCDMPred(Mh, var); q = quantities(pm); ref = PJ[f"M{i}"][var]
        for k in ("Kz11_R0", "Kz20_R0", "Sigma11_dark"):
            dev = max(dev, abs(q[k] / ref[k] - 1))
        def Kz(R, z): return float(pm.Kz(np.array([R]), np.array([z]))[0] / KZU)
        def Kb(R, z): return float(sum(c * b.m.gRz(np.array([R]), np.array([z]))[1] for b, c in pm.mix.parts)[0] / KZU)
        def gR(R, z): return float(pm.gRz(np.array([R]), np.array([z]))[0][0])
        k11, k20 = Kz(R0, 1.1), Kz(R0, 2.0); e11, e20 = k11 - Kb(R0, 1.1), k20 - Kb(R0, 2.0)
        s = dict(S1=k11, S2=k20 / k11, S3=e11, S4=q["Sigma11_dark"], S5=q["rho_dark_slab_Msun_pc3"], S7=e20 / e11)
        for z in (1.1, 2.0):
            for R in (6.0, 10.0, 12.0):
                if z == 1.1 and R == 12.0:
                    continue
                s[f"S6_R{R:g}_z{z}"] = Kz(R, z) / Kz(8.0, z)
        s["S8_z1.1"] = gR(R0, 1.1) / gR(R0, 1e-4); s["S8_z2.0"] = gR(R0, 2.0) / gR(R0, 1e-4)
        s["Kb11"], s["Kb20"] = Kb(R0, 1.1), Kb(R0, 2.0)
        halo.append(s)
check(dev < 1e-6, f"K2b: LCDM halo reproduces KZD1's frozen Kz11_R0, Kz20_R0, Sigma11_dark (max rel dev {dev:.1e})")

# ------------------------------------------------------------------------------------------------ KZD1 per-cell budget
cells = {}
pat = re.compile(r"R\s+([\d.]+) \|z\| ([\d.]+):\s+([\d.]+) \+-\s+([\d.]+) \(stat\) \+-\s+([\d.]+) \(total\)\s+\[(.*?)\]")
for line in open(os.path.join(KZD1, "kzd1_dr4.out")):
    m = pat.search(line)
    if m:
        sh = {t[0]: float(t[1:]) for t in m.group(6).split()}
        cells[(round(float(m.group(1)), 3), float(m.group(2)))] = dict(K=float(m.group(3)), stat=float(m.group(4)),
                                                                     tot=float(m.group(5)), sh=sh)
P(f"\nKZD1 cells parsed: {len(cells)}")
c0 = cells[(8.122, 1.1)]
k3 = math.sqrt(c0["stat"] ** 2 + sum(v ** 2 for v in c0["sh"].values()))
check(abs(k3 - 14.10) <= 0.05, f"K3: KZD1 total on K_z(R0, 1.1) from its printed parts {k3:.2f} (printed 14.10)")

bias = []
for p in sorted(glob.glob(os.path.join(EXT, "kzd1_dr4_chunk*.csv"))):
    bias.append(pd.read_csv(p, usecols=["tentative_parallax_bias"]).tentative_parallax_bias.values)
bias = np.concatenate(bias); mb = float(np.nanmedian(bias))
P(f"tentative_parallax_bias over KZD1's {len(bias)} rows: median {mb * 1e3:.1f} uas, 16-84 % "
  f"{np.nanpercentile(bias, 16) * 1e3:.1f} to {np.nanpercentile(bias, 84) * 1e3:.1f} uas")

BUD = {
    "B-KZD1": dict(a=1.0, b=1.0, rest=1.0, diseq=0.0, sb=4.0, rot=1.3),
    "B-honest": dict(a=0.015 / abs(mb), b=0.5, rest=1.0, diseq=0.03, sb=4.0, rot=1.3),
    "B-best": dict(a=0.005 / abs(mb), b=0.25, rest=0.5, diseq=0.02, sb=2.5, rot=0.7),
}
S8_REL = {"B-KZD1": 0.08, "B-honest": 0.05, "B-best": 0.03}
if SAB == "X2":
    for B in BUD.values():
        B.update(a=0.0, b=0.0, rest=0.0, diseq=0.0, sb=0.0, rot=0.0, statx=0.1)
for k, B in BUD.items():
    P(f"  budget {k}: a x {B['a']:.3f}, b x {B['b']}, c..g x {B['rest']}, diseq {B['diseq']:.0%}, "
      f"sigma baryon column {B['sb']}, rotation term {B['rot']}")

# baryon reference for the propagation (census s = 1, M1 halo row's mix; only its value enters, not its error)
KB11, KB20 = halo[5 * 1 + 2]["Kb11"], halo[5 * 1 + 2]["Kb20"]
ROT11 = -1.7; ROT20 = ROT11 * 2.0 / 1.1           # KZD1's measured rotation term at 1.1 (Sigma11_true - K_z), scaled


def meas_stat(name, v, b):
    """Statistic from cell values v (dict), baryon/rotation vector b (dict)."""
    m = re.match(r"S6_R([\d.]+)_z([\d.]+)", name)
    if m:
        R, z = float(m.group(1)), float(m.group(2))
        return v[(R, z)] / v[(8.0, z)]
    k11, k20 = v[(8.122, 1.1)], v[(8.122, 2.0)]
    if name == "S1": return k11
    if name == "S2": return k20 / k11
    if name == "S3": return k11 - b["Kb11"]
    if name == "S4": return k11 + b["rot11"] - b["Kb11"]
    if name == "S5": return ((k20 + b["rot20"] - b["Kb20"]) - (k11 + b["rot11"] - b["Kb11"])) / 1800.0
    if name == "S7": return (k20 - b["Kb20"]) / (k11 - b["Kb11"])
    raise KeyError(name)


def used_cells(name):
    if name.startswith("S6"):
        m = re.match(r"S6_R([\d.]+)_z([\d.]+)", name); R, z = float(m.group(1)), float(m.group(2))
        return [(R, z), (8.0, z)]
    return [(8.122, 1.1), (8.122, 2.0)]


def sigma(name, B):
    cs = used_cells(name)
    if any(c not in cells for c in cs):
        return None
    v0 = {c: cells[c]["K"] for c in cs}
    b0 = dict(Kb11=KB11, Kb20=KB20, rot11=ROT11, rot20=ROT20)
    f0 = meas_stat(name, v0, b0); var = 0.0
    for k in "abcdefgh":
        sc = B["a"] if k == "a" else B["b"] if k == "b" else B["rest"]
        if SAB == "X3" and name in ("S2", "S7") or (SAB == "X3" and name.startswith("S6")):
            num = cs[0] if name.startswith("S6") else (8.122, 2.0)
            v = {c: v0[c] + (sc * cells[c]["sh"].get(k, 0.0) if c == num else 0.0) for c in cs}
        else:
            v = {c: v0[c] + sc * cells[c]["sh"].get(k, 0.0) for c in cs}
        var += (meas_stat(name, v, b0) - f0) ** 2
    for c in cs:
        for amp in (cells[c]["stat"] * B.get("statx", 1.0), B["diseq"] * v0[c]):
            v = dict(v0); v[c] += amp; var += (meas_stat(name, v, b0) - f0) ** 2
    if name in ("S3", "S4", "S5", "S7"):
        db = dict(b0); db["Kb11"] += B["sb"]; db["Kb20"] += B["sb"]; var += (meas_stat(name, v0, db) - f0) ** 2
        db = dict(b0); db["Kb20"] += 1.0 if B["sb"] > 0 else 0.0; var += (meas_stat(name, v0, db) - f0) ** 2
    if name in ("S4", "S5"):
        db = dict(b0); db["rot11"] += B["rot"]; db["rot20"] += B["rot"] * 2.4 / 1.3; var += (meas_stat(name, v0, db) - f0) ** 2
    return math.sqrt(var), f0


RELATIVE = lambda n: n in ("S2", "S7") or n.startswith("S6")
NAMES = ["S1", "S2", "S3", "S4", "S5", "S7", "S6_R6_z1.1", "S6_R10_z1.1", "S6_R6_z2.0", "S6_R10_z2.0", "S6_R12_z2.0",
         "S8_z1.1", "S8_z2.0"]
LAB = {"S1": "K_z(R0,1.1)/2piG", "S2": "H = K_z(R0,2.0)/K_z(R0,1.1)", "S3": "E = K_z - K_z,b at (R0,1.1)",
       "S4": "Sigma_cold(<1.1)", "S5": "rho_cold slab 1.1-2.0 [Msun/pc^3]", "S7": "E(2.0)/E(1.1)"}


def band(vals):
    return (min(vals), max(vals))


def gap(a, b):
    return max(0.0, a[0] - b[1], b[0] - a[1])


hb = {n: band([h[n] for h in halo]) for n in NAMES}
WORD, BEST = {}, {}
for f in FOOTS:
    P("\n" + "=" * 110); P(f"FOOTING {f}"); P("=" * 110)
    best = (0.0, None, None)
    for n in NAMES:
        bo = band([MOD[f]["ODF1"][r][n] for r in ROWS]); br = band([MOD[f]["RMv"][r][n] for r in ROWS])
        ba = band([MOD[f]["alg"][r][n] for r in ROWS]); bh = hb[n]
        g_or, g_oh, g_rh = gap(bo, br), gap(bo, bh), gap(br, bh)
        fmt = (lambda x: f"{x:.4f}") if n == "S5" else (lambda x: f"{x:.3f}") if (RELATIVE(n) or n.startswith("S8")) else (lambda x: f"{x:.1f}")
        P(f"\n{n} {LAB.get(n, '')}")
        P(f"  ODF1 {fmt(bo[0])}-{fmt(bo[1])}   RM-v {fmt(br[0])}-{fmt(br[1])}   halo (census baryons) {fmt(bh[0])}-{fmt(bh[1])}"
          f"   [algebraic law {fmt(ba[0])}-{fmt(ba[1])}, information]")
        P("  per row ODF1 / RM-v: " + ", ".join(f"{r} {fmt(MOD[f]['ODF1'][r][n])}/{fmt(MOD[f]['RMv'][r][n])}" for r in ROWS))
        P(f"  gaps: ODF1-RMv {fmt(g_or)}, ODF1-halo {fmt(g_oh)}, RMv-halo {fmt(g_rh)}")
        for bn, B in BUD.items():
            if n.startswith("S8"):
                ref = 0.5 * (min(bo[1], br[1]) + max(bo[0], br[0])); s = S8_REL[bn] * ref; tag = "ESTIMATED"
            else:
                r = sigma(n, B)
                if r is None:
                    P(f"  {bn:9s}: NOT FORECASTABLE (a cell KZD1 did not measure)"); continue
                s, f0 = r
                if RELATIVE(n):
                    ref = 0.5 * (min(bo[1], br[1]) + max(bo[0], br[0])); s = s / f0 * ref
                tag = ""
            nor, noh, nrh = g_or / s, g_oh / s, g_rh / s
            need = g_or / 3.0
            P(f"  {bn:9s}: sigma {fmt(s)} {tag}  n(ODF1,RMv) {nor:.2f}  n(ODF1,halo) {noh:.2f}  n(RMv,halo) {nrh:.2f}"
              f"   sigma needed for n=3: {fmt(need) if need > 0 else 'none (bands overlap)'}")
            if bn == "B-honest" and not n.startswith("S8") and nor > best[0]:
                best = (nor, n, noh)
    BEST[f] = best
    WORD[f] = "FORECAST POWER" if best[0] >= 3.0 else "NO POWER OURSELVES"

P("\n" + "=" * 110)
for f in FOOTS:
    nor, n, noh = BEST[f]
    P(f"WORD [{f}]: {WORD[f]}   (largest B-honest n(ODF1, RM-v) = {nor:.2f} on {n}; n(ODF1, halo) there {noh if noh is None else round(noh, 2)})")
P(f"checks: {sum(CHECKS)}/{len(CHECKS)} pass" + ("" if all(CHECKS) else "  -> NOT READY"))
if not SAB and INTERP == "linear":
    json.dump(dict(models=MOD, halo_bands=hb, word=WORD, best=BEST, median_bias_uas=mb * 1e3),
              open(os.path.join(HERE, "okz1_forecast.json"), "w"), indent=1, default=float)
