#!/usr/bin/env python3
"""FRS1 stage 1 (FROZEN_CRITERIA.md, committed alone as ea1b2927ea): the forest row re-derived at matter level with the
action's own split growth law in place of the single-fluid factor.

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Cold dark energy (a gravitating field component, never a particle).

    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONHASHSEED=0 nice -n 15 python3 frs1.py
        -> frs1.out, frs1.json          (exit 0 only if KA1-KA6 pass)
    ... python3 frs1.py --mutate
        -> frs1_num_MUTATE.out, frs1_num_MUTATE.json   (exit 0 only if M1-M3 bite)

Reused code, copied (not imported) with provenance:
  - X22 (rebuild_2026_10_22/X22_cosmic_dust_window/x22_cosmic_dust_window.py): constants L69-79; r346 L104-112 (L346 bins);
    K_H19 / K5 / alpha_wdm / T2cut L128-148 (k5 and the 5.3 keV line); forest_class L154-161 (verbatim);
    grow L487-507 (rhs extended with the split arm; returns delta_c and delta_b separately); D_lcdm L511-512;
    KS8 / BBKS shape / Wth / sigma8_ratio / grade L523-565 (R_sigma8 for KA1 / KA4).
  - CTS1 (closure_2026_12_10/CTS1_clock_time_stiffness_regrade/cts1_grade.py): the harness is loaded exactly as CTS1
    loads it (SV5 sv5_common.load_growth: QX3 iter3 background + CLASS, QX7 iter_3 solve_gen); solve_h2 below is a
    copy of SOLVE_S_SRC (L31-51) with the arm as an argument, k and z lists as arguments, and delta_c / delta_b returned;
    mu_const_below (L82-83), DUST (L25), KH = 1.0 * h (L101) for KA3.
Units (H2): CTS1's solver takes k in per Mpc (comoving) and kJ(a) = mu(a) physical per Mpc; jeans = (k / (a mu))^2.
  A member k_c (per Mpc comoving) is fed as kJ(a) = k_c / a; a wavenumber k_h (h/Mpc) is fed as k = k_h * H_MEMBER with
  H_MEMBER = 0.674 (X22's h, the h in the frozen member definition), so jeans = (k_h 0.674 / k_c)^2 in both harnesses.
  KA3 uses CTS1's own k = 1.0 * h_CLASS (h_CLASS = 0.6500, CTS1's background) as CTS1 does. H2 with k = k_h * h_CLASS is
  printed beside as information only (not graded).
"""
import os, sys
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import json, math, re, time, hashlib, io, contextlib
import numpy as np
from scipy.integrate import solve_ivp, quad
TRAPZ = getattr(np, "trapezoid", None) or np.trapz

T_START = time.time()
MUT = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
TAG = "frs1_num_MUTATE" if MUT else "frs1"
X22D = os.path.join(REPO, "rebuild_2026_10_22", "X22_cosmic_dust_window")
CTS1D = os.path.join(REPO, "closure_2026_12_10", "CTS1_clock_time_stiffness_regrade")
OUT = []
READS = {}


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


def rd(rel):
    p = os.path.join(REPO, rel)
    b = open(p, "rb").read()
    READS[rel] = hashlib.sha256(b).hexdigest()
    return json.loads(b) if rel.endswith(".json") else b.decode()


P("FRS1 stage 1 numbers" + (" [MUTATE M1-M3: control output, not physics]" if MUT else "") +
  ". Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")

# ====================================================================== X22 constants (L69-79, verbatim values)
OB946 = 0.0493
OC946 = 5.364 * OB946
OM946 = OB946 + OC946
OL946 = 1.0 - OM946
HH = 0.674
FC, FB = 5.364 / 6.364, 1.0 / 6.364
SRC = 1.5
H_MEMBER = HH            # h in the frozen member definition jeans = (k_h h / k_c)^2

# ====================================================================== L346 bins, k5, T2_53 (X22 L99-148)
L346 = rd("real_research/g03_audit_2026/L346_switch_forest_gate_results.json")
runs346 = L346["numbers"]["runs"]


def r346(name, z):
    a = np.array(runs346[name]["pk"][z])
    b = np.array(runs346["lcdm"]["pk"][z])
    kk = b[:, 0]
    fo = (kk >= 1.0) & (kk <= 4.0)
    return kk[fo], (a[:, 1] / b[:, 1])[fo]


KB346 = r346("sw5_canon", "3.0")[0]
h19 = 0.6736
Om19 = (0.02237 + 0.1200) / h19 ** 2
K_H19 = np.geomspace(0.02, 30.0, 44)
K5 = float(K_H19[int(np.argmin(np.abs(K_H19 - 5.0)))])
NU = 1.12
EXPO = -10.0 / NU


def alpha_wdm(m_keV):
    return 0.049 * m_keV ** -1.11 * (Om19 / 0.25) ** 0.11 * (h19 / 0.7) ** 1.22


def T2cut(k_h, alpha):
    return (1 + (alpha * np.asarray(k_h, float)) ** (2 * NU)) ** EXPO


T2_53 = float(T2cut(K5, alpha_wdm(5.3)))
X22J = rd("rebuild_2026_10_22/X22_cosmic_dust_window/x22_cosmic_dust_window_results.json")
pre_ok = (float(np.max(np.abs(KB346 - np.array(X22J["S0_1"]["bins_hMpc"])))) == 0.0 and K5 == X22J["S0_2"]["k5_hMpc"]
          and T2_53 == X22J["S0_2"]["T2_5.3keV"] and abs(T2_53 - 0.9951884883) <= 5e-11)
P(f"Inputs: L346 bins {np.round(KB346, 4).tolist()} h/Mpc; k5 {K5:.4f} h/Mpc; T2_53 {T2_53:.10f}; equal to X22's JSON: {pre_ok}")
CSNEED = {f: float(X22J["step2"]["per_footing"][f]["cs_need_kms"]) for f in ("canonical", "alt")}
P(f"X22 c_s,need (read from X22's results JSON): canonical {CSNEED['canonical']:.6f}, alt {CSNEED['alt']:.6f} km/s")


def forest_class(t2bins_by_z, t2k5_by_z):                      # X22 L154-161 verbatim
    allbins = [v for z in t2bins_by_z for v in t2bins_by_z[z]]
    k5s = list(t2k5_by_z.values())
    if min(k5s) < 0.9 or min(allbins) < 0.5 or max(allbins) > 2.0:
        return "FAIL"
    if all(0.8 <= v <= 1.2 for v in allbins) and min(k5s) >= T2_53:
        return "PASS"
    return "UNDECIDED"


# ====================================================================== H1: X22's grower with both arms
def grow1(k_h, arm, jeans=0.0, cs_fn=None, Om=OM946, ai=1e-3, zout=(3.0, 2.0, 0.0), Nend=0.0, mut1=False):
    """X22 grow (L487-507). arm 'cs': X22's own J from c_s(a) (single-fluid); 'single': J = SRC Oma FC jeans;
    'split': cold row SRC Oma (FC y0/(1+jeans) + FB y2), baryon row keeps src; 'split_m3': (1 - jeans) in place of
    1/(1 + jeans). mut1: the baryon row of the split arm given the cold row's source. Returns {z: (delta_c, delta_b)}."""
    OL = 1.0 - Om

    def rhs(N, y):
        a = math.exp(N)
        E2 = Om * a ** -3 + OL
        Oma = Om * a ** -3 / E2
        dlnH = -1.5 * Oma
        src = SRC * Oma * (FC * y[0] + FB * y[2])
        if arm == "cs":
            cs = cs_fn(a)
            J = (cs * k_h / (100.0 * a * math.sqrt(E2))) ** 2
            return [y[1], -(2 + dlnH) * y[1] + src - J * y[0], y[3], -(2 + dlnH) * y[3] + src]
        if arm == "single":
            J = SRC * Oma * FC * jeans
            return [y[1], -(2 + dlnH) * y[1] + src - J * y[0], y[3], -(2 + dlnH) * y[3] + src]
        if arm == "split":
            sc = SRC * Oma * (FC * y[0] / (1 + jeans) + FB * y[2])
        elif arm == "split_m3":
            sc = SRC * Oma * (FC * y[0] * (1 - jeans) + FB * y[2])
        else:
            raise ValueError(arm)
        sb = sc if mut1 else src
        return [y[1], -(2 + dlnH) * y[1] + sc, y[3], -(2 + dlnH) * y[3] + sb]
    Ns = sorted([math.log(1 / (1 + z)) for z in zout])
    y = [ai, ai, ai, ai]
    out = {}
    te = [N for N in Ns if math.log(ai) < N <= Nend]
    sol = solve_ivp(rhs, (math.log(ai), Nend), y, method="LSODA", rtol=1e-8, atol=1e-14, t_eval=te if te else None)
    for j, N in enumerate(te):
        out[round(1 / math.exp(N) - 1, 6)] = (float(sol.y[0][j]), float(sol.y[2][j]))
    out["_end"] = sol.y[:, -1].tolist()
    return out


def dm1(t):
    return FC * t[0] + FB * t[1]


def Ea(a):
    return math.sqrt(OM946 * a ** -3 + OL946)


def D_lcdm(a):                                                    # X22 L511-512
    return 2.5 * OM946 * Ea(a) * quad(lambda x: 1.0 / (x * Ea(x)) ** 3, 0, a, epsabs=0, epsrel=1e-12, limit=400)[0]


# R_sigma8 machinery (X22 L523-565)
KS8 = np.geomspace(1e-3, 30.0, 61)
KF = np.concatenate([KB346, [K5]])
h_m, Om_m, Ob_m, ns_m = 0.674, 0.315, 0.0493, 0.965
Gam = Om_m * h_m * np.exp(-Ob_m * (1.0 + np.sqrt(2 * h_m) / Om_m))


def Tk(k):
    qq = k / Gam
    return (np.log(1 + 2.34 * qq) / (2.34 * qq) * (1 + 3.89 * qq + (16.1 * qq) ** 2 + (5.46 * qq) ** 3 + (6.71 * qq) ** 4) ** -0.25)


kfine = np.logspace(-4, 2, 1200)
D2shape = kfine ** (3 + ns_m) * Tk(kfine) ** 2


def Wth(x):
    return 3 * (np.sin(x) - x * np.cos(x)) / x ** 3


W8 = Wth(kfine * 8.0) ** 2


def sigma8_ratio(T2_on_KS8):
    lt = np.interp(np.log(np.clip(kfine, KS8[0], KS8[-1])), np.log(KS8), np.log(np.maximum(T2_on_KS8, 1e-300)))
    T2f = np.where(kfine < KS8[0], 1.0, np.exp(lt))
    return math.sqrt(TRAPZ(D2shape * W8 * T2f, np.log(kfine)) / TRAPZ(D2shape * W8, np.log(kfine)))


REF1 = {}


def ref1(k):
    k = float(k)
    if k not in REF1:
        REF1[k] = grow1(k, "cs", cs_fn=lambda a: 0.0)               # X22's REF (L525-527): c_s = 0
    return REF1[k]


def grade_x22(arm, **kw):
    """X22 grade (L557-565) on delta_m, for the single-fluid KA rows."""
    T2_8 = np.array([(dm1(grow1(float(k), arm, zout=(0.0,), **kw)[0.0]) / dm1(ref1(k)[0.0])) ** 2 for k in KS8])
    gF = {float(k): grow1(float(k), arm, zout=(3.0, 2.0), **kw) for k in KF}
    tb, tk = {}, {}
    for z, zs in ((3.0, "3"), (2.0, "2")):
        tb[zs] = [(dm1(gF[float(k)][z]) / dm1(ref1(k)[z])) ** 2 for k in KB346]
        tk[zs] = (dm1(gF[K5][z]) / dm1(ref1(K5)[z])) ** 2
    return {"R_sigma8": sigma8_ratio(T2_8), "forest": forest_class(tb, tk), "bins_z3": tb["3"], "bins_z2": tb["2"], "T2_k5": tk,
            "T2_z0_at_k_0.1_1_10": [float(np.interp(math.log(kk), np.log(KS8), T2_8)) for kk in (0.1, 1.0, 10.0)]}


def member_h1(kc, arm, mut1=False, hconv=H_MEMBER):
    """T^2 on both variables at z 3, 2 on the six bins and k5; jeans = (k_h h / k_c)^2 constant."""
    res = {}
    for var in ("A", "B"):
        res[var] = {}
    for z in (3.0, 2.0):
        for var in ("A", "B"):
            res[var][f"z{z:g}"] = {}
    for k in KF:
        jn = 0.0 if kc is None else (float(k) * hconv / kc) ** 2
        g = grow1(float(k), arm, jeans=jn, zout=(3.0, 2.0), mut1=mut1)
        r = ref1(k)
        for z in (3.0, 2.0):
            res["A"][f"z{z:g}"][float(k)] = (dm1(g[z]) / dm1(r[z])) ** 2
            res["B"][f"z{z:g}"][float(k)] = (g[z][1] / r[z][1]) ** 2
    return res


# ====================================================================== H2: CTS1's harness, loaded exactly as CTS1 does
SV5 = os.path.join(REPO, "closure_2026_11_06", "SV5_growth_mechanism")
sys.path.insert(0, SV5)
import sv5_common as C                                            # noqa: E402  (no side effects on import)
with contextlib.redirect_stdout(io.StringIO()):
    N3 = C.load_growth()
solve_gen_qx7 = N3["solve_gen"]
h_CLASS = N3["H0"] / 100.0
DUST = 1e8                                                        # CTS1 L25 (SV5's DUST), physical per Mpc
for rel in ("closure_2026_11_06/SV5_growth_mechanism/sv5_common.py",
            "closure_2026_11_06/QX3_cmb_growth/iter3_barotropic_family/iter3.py",
            "closure_2026_11_06/QX7_unified_cold_switch/iter_3_de_fraction_switch/qx7_iter3.py",
            "closure_2026_12_10/CTS1_clock_time_stiffness_regrade/cts1_grade.py"):
    rd(rel)
CTS1_SRC = open(os.path.join(CTS1D, "cts1_grade.py")).read()
SOLVE_S_SRC = CTS1_SRC[CTS1_SRC.index("SOLVE_S_SRC = '''") + len("SOLVE_S_SRC = '''"):CTS1_SRC.index("'''\nS7 = ")]
_ns = dict(np=np, N3=N3, _m=math)
exec(SOLVE_S_SRC, _ns)
solve_S_cts1 = _ns["solve_gen"]                                   # CTS1's own arm-S solver, for the port check only


def solve_h2(kJ, kgrid, zlist, arm, mut1=False):
    """Copy of CTS1's SOLVE_S_SRC (cts1_grade.py L31-51); arm 'J': 1.5 Od (1 - jeans) (QX7's line), 'S': 1.5 Od / (1 + jeans),
    'S_m3': 1.5 Od (1 - jeans) in the split arm (M3). mut1: baryon row given the cold row's source 1.5 Od / (1 + jeans).
    kgrid in per Mpc comoving; kJ(a) physical per Mpc. Returns (delta_m, delta_c, delta_b), each (nk, nz)."""
    lna_t, lnH_t, dlnH_t, H0c, Om_b0, Om_d0, ai, adec = (N3[k] for k in ("lna_t", "lnH_t", "dlnH_t", "H0c", "Om_b0", "Om_d0", "ai", "adec"))
    kgrid = np.asarray(kgrid, float); nk = len(kgrid); zgrid = np.asarray(zlist, float); lnz = np.log(1 / (1 + zgrid))
    grid = np.unique(np.concatenate([np.linspace(math.log(ai), 0.0, 6001), lnz]))
    y = np.zeros((nk, 4)); y[:, 0] = ai; y[:, 1] = ai
    rec = {}; tset = {float(x): i for i, x in enumerate(lnz)}; I4 = np.eye(4)[None, :, :]
    for n in range(len(grid) - 1):
        hh = grid[n + 1] - grid[n]; lna = 0.5 * (grid[n] + grid[n + 1]); a = math.exp(lna)
        E2 = math.exp(2 * np.interp(lna, lna_t, lnH_t)) / H0c**2; dl = float(np.interp(lna, lna_t, dlnH_t))
        Od = Om_d0 * a**-3 / E2; Ob = Om_b0 * a**-3 / E2; on = a > adec
        jeans = (kgrid / (a * kJ(a))) ** 2
        A = np.zeros((nk, 4, 4)); A[:, 0, 1] = 1; A[:, 1, 1] = -(2 + dl)
        if arm == "J" or arm == "S_m3":
            A[:, 1, 0] = 1.5 * Od * (1 - jeans)
        elif arm == "S":
            A[:, 1, 0] = 1.5 * Od / (1 + jeans)
        else:
            raise ValueError(arm)
        if on:
            A[:, 1, 2] = 1.5 * Ob; A[:, 2, 3] = 1; A[:, 3, 0] = 1.5 * Od; A[:, 3, 2] = 1.5 * Ob; A[:, 3, 3] = -(2 + dl)
            if mut1:
                A[:, 3, 0] = A[:, 1, 0]
        y = np.linalg.solve(I4 - 0.5 * hh * A, ((I4 + 0.5 * hh * A) @ y[:, :, None]))[:, :, 0]
        t = float(grid[n + 1])
        if t in tset: rec[tset[t]] = y.copy()
    dm = np.empty((nk, len(zgrid))); dc = np.empty_like(dm); db = np.empty_like(dm)
    for jz in range(len(zgrid)):
        yy = rec[jz]; a = 1 / (1 + zgrid[jz]); E2 = math.exp(2 * np.interp(math.log(a), lna_t, lnH_t)) / H0c**2
        Od = Om_d0 * a**-3 / E2; Ob = Om_b0 * a**-3 / E2; dm[:, jz] = (Od * yy[:, 0] + Ob * yy[:, 2]) / (Od + Ob)
        dc[:, jz] = yy[:, 0]; db[:, jz] = yy[:, 2]
    return dm, dc, db


def mu_const_below(mu_L, zs):                                     # CTS1 L82-83
    return lambda a: (mu_L if (1 / a - 1) < zs else DUST)


def kJ_member(kc):                                                # mu(a) = k_c / a (physical), from the start
    if kc is None:
        return lambda a: np.inf                                   # jeans = 0 exactly (CTS1's dust reference form)
    return lambda a: kc / a


ZM = [3.0, 2.0]
REF2 = {}


def member_h2(kc, arm, mut1=False, hconv=H_MEMBER):
    kg = KF * hconv                                               # k_h (h/Mpc) -> per Mpc with hconv
    if hconv not in REF2:
        REF2[hconv] = solve_h2(kJ_member(None), kg, ZM, "J")
    rm, _, rb = REF2[hconv]
    dm, _, db = solve_h2(kJ_member(kc), kg, ZM, arm, mut1=mut1)
    res = {"A": {}, "B": {}}
    for j, z in enumerate(ZM):
        res["A"][f"z{z:g}"] = {float(k): float((dm[i, j] / rm[i, j]) ** 2) for i, k in enumerate(KF)}
        res["B"][f"z{z:g}"] = {float(k): float((db[i, j] / rb[i, j]) ** 2) for i, k in enumerate(KF)}
    return res


def cls_of(r):
    tb = {z: [r[f"z{z}"][float(k)] for k in KB346] for z in ("3", "2")}
    tk = {z: r[f"z{z}"][K5] for z in ("3", "2")}
    return forest_class(tb, tk)


P(f"H1: X22's harness (flat LCDM Om {OM946:.4f}, no radiation, a_i 1e-3, both fluids delta = delta' = a_i, baryons free); "
  f"k_h -> jeans with h = {H_MEMBER}")
P(f"H2: CTS1's harness (SV5 load_growth: CLASS background h {h_CLASS:.4f}, radiation, a_i 1/3401, baryons held until a = 1/1091); "
  f"member k per Mpc = k_h x {H_MEMBER} (frozen member h); kJ(a) = k_c / a physical per Mpc; dust reference kJ = inf (jeans = 0)")

# ====================================================================== known answers
KA = {}
RES = {"lane": "FRS1 stage 1", "criteria": "ea1b2927ea", "mutate": MUT, "h_member": H_MEMBER, "h_CLASS_H2": h_CLASS,
       "bins_hMpc": KB346.tolist(), "k5_hMpc": K5, "T2_53": T2_53, "inputs_equal_X22": pre_ok}
X22OUT = open(os.path.join(X22D, "x22_cosmic_dust_window.out")).read().splitlines()
READS["rebuild_2026_10_22/X22_cosmic_dust_window/x22_cosmic_dust_window.out"] = hashlib.sha256(
    open(os.path.join(X22D, "x22_cosmic_dust_window.out"), "rb").read()).hexdigest()
PAT = re.compile(r"(canonical|alt) p = ([+-]\d\.\d): .*forest (\w+) \(z3 bins ([\d.]+)-([\d.]+), T2\(k5\) z3/z2 ([\d.]+)/([\d.]+)\); "
                 r"R_sigma8 ([\d.]+); T2\(z=0\) at k 0.1/1/10: ([\d.]+) / ([\d.]+) / ([\d.]+)")


def ka1():
    rows = {}
    for ln in list(range(58, 65)) + list(range(68, 75)):
        m = PAT.search(X22OUT[ln - 1])
        rows[(m.group(1), float(m.group(2)))] = m.groups()[2:]
    ok = True; det = []
    for (f, p), want in sorted(rows.items()):
        c0 = CSNEED[f]
        gr = grade_x22("cs", cs_fn=lambda a, c0=c0, p=p: c0 * a ** (p - 0.5))
        got = (gr["forest"], f"{min(gr['bins_z3']):.3f}", f"{max(gr['bins_z3']):.3f}", f"{gr['T2_k5']['3']:.3f}", f"{gr['T2_k5']['2']:.3f}",
               f"{gr['R_sigma8']:.4f}") + tuple(f"{v:.3f}" for v in gr["T2_z0_at_k_0.1_1_10"])
        eq = tuple(got) == tuple(want)
        ok = ok and eq
        det.append(dict(footing=f, p=p, x22=list(want), port=list(got), equal=eq))
        P(f"  KA1 {f} p {p:+.1f}: port {' '.join(got)} | X22 {' '.join(want)} -> {'equal' if eq else 'DIFFERENT'}")
    return ok, det


def ka2():
    ok = True; det = {}
    for arm in ("single", "split"):
        g = grow1(1.0, arm, jeans=0.0)
        v = dm1(g[0.0]); det[f"H1_{arm}_dm_z0"] = v
        ok = ok and abs(v - 0.787089) <= 1e-6
        P(f"  KA2 H1 {arm}: delta_m(z 0) = {v:.9f} (record 0.787089)")
    for arm1, arm2 in (("single", "J"), ("split", "S")):
        r1 = member_h1(None, arm1); r2 = member_h2(None, arm2)
        ex1 = all(t == 1.0 for var in r1 for zz in r1[var].values() for t in zz.values())
        ex2 = all(t == 1.0 for var in r2 for zz in r2[var].values() for t in zz.values())
        det[f"T2_exactly_1_{arm1}"] = dict(H1=ex1, H2=ex2)
        ok = ok and ex1 and ex2
        P(f"  KA2 jeans = 0, arm {arm1}: T^2 == 1 exactly on every bin, k5, z 3/2, variables A/B: H1 {ex1}, H2 {ex2}")
    return ok, det


def ka3(mut1=False):
    KH = 1.0 * h_CLASS                                            # CTS1 L101: "1 h/Mpc" with the CLASS h
    ZT = [0.0, 0.3, 0.5]
    ref, _, _ = solve_h2(lambda a: np.inf, [KH], ZT, "J")
    want = {0.3149: ("0.582", "0.942"), 1.00: ("0.951", "0.972"), 0.765: ("0.918", "0.963")}
    mus = {0.3149: 2 * np.pi / 19.952623149688797, 1.00: 1.00, 0.765: 0.765}
    ok = True; det = {}
    # port check: my copy equals QX7's solve_gen (arm J) and CTS1's SOLVE_S_SRC (arm S) bitwise on the same grids
    keep = {k: N3[k] for k in ("kgrid", "nk", "zgrid", "lnz")}
    N3["kgrid"] = np.array([KH]); N3["nk"] = 1; N3["zgrid"] = np.array(ZT); N3["lnz"] = np.log(1 / (1 + np.array(ZT)))
    try:
        kk = mu_const_below(mus[0.3149], 0.5)
        dJq = solve_gen_qx7(kk); dSc = solve_S_cts1(kk)
    finally:
        N3.update(keep)
    dJm = solve_h2(kk, [KH], ZT, "J")[0]; dSm = solve_h2(kk, [KH], ZT, "S")[0]
    port = dict(J_maxabs=float(np.max(np.abs(dJq - dJm))), S_maxabs=float(np.max(np.abs(dSc - dSm))))
    P(f"  KA3 port check (mu 0.3149 E-host, k {KH:.4f} per Mpc): |my J - QX7 solve_gen| {port['J_maxabs']:.1e}; "
      f"|my S - CTS1 SOLVE_S_SRC| {port['S_maxabs']:.1e}")
    det["port"] = port
    if not mut1:
        ok = ok and port["J_maxabs"] == 0.0 and port["S_maxabs"] == 0.0
    for key, mu in mus.items():
        kJ = mu_const_below(mu, 0.5)
        tJ = float((solve_h2(kJ, [KH], ZT, "J")[0][0, 0] / ref[0, 0]) ** 2)
        tS = float((solve_h2(kJ, [KH], ZT, "S", mut1=mut1)[0][0, 0] / ref[0, 0]) ** 2)
        eq = (f"{tJ:.3f}", f"{tS:.3f}") == want[key]
        ok = ok and eq
        det[f"mu_{key}"] = dict(single=tJ, split=tS, record=want[key], equal=eq)
        P(f"  KA3 E-host mu {mu:.4f}: T^2(1 h/Mpc, z 0) single {tJ:.3f} | split {tS:.3f}  (CTS1 {want[key][0]} | {want[key][1]}) "
          f"-> {'equal' if eq else 'DIFFERENT'}")
    return ok, det


def ka4(hconv=H_MEMBER):
    kc = 100.0 * HH * math.sqrt(1.5 * OC946) / 190.0
    gr = grade_x22_member(kc, hconv)
    t = gr["T2_z0_at_k_0.1_1_10"]
    ok = abs(gr["R_sigma8"] - 0.5682) <= 5e-5 and all(abs(a - b) <= 5e-4 for a, b in zip(t, (0.612, 0.0, 0.0)))
    P(f"  KA4 k_c = 100 h sqrt(1.5 Omega_c0)/190.0 = {kc:.6f} per Mpc, single-fluid via jeans (h used {hconv}): R_sigma8 {gr['R_sigma8']:.6f} "
      f"(X22 p 0 canonical 0.5682); T^2(z 0) at k 0.1/1/10 {t[0]:.4f} / {t[1]:.4f} / {t[2]:.4f} (0.612 / 0.000 / 0.000) -> {'PASS' if ok else 'FAIL'}")
    return ok, dict(k_c=kc, R_sigma8=gr["R_sigma8"], T2_z0=t, h_used=hconv)


def grade_x22_member(kc, hconv):
    T2_8 = np.array([(dm1(grow1(float(k), "single", jeans=(float(k) * hconv / kc) ** 2, zout=(0.0,))[0.0]) / dm1(ref1(k)[0.0])) ** 2 for k in KS8])
    return {"R_sigma8": sigma8_ratio(T2_8), "T2_z0_at_k_0.1_1_10": [float(np.interp(math.log(kk), np.log(KS8), T2_8)) for kk in (0.1, 1.0, 10.0)]}


def ka5():
    fb, fc = FB, FC
    mup = (fb + math.sqrt(fb * fb + 4 * fb * fc)) / 2
    p_th = (-0.5 + math.sqrt(0.25 + 6 * mup)) / 2
    g = grow1(1.0, "split", jeans=1e8, Om=1.0, zout=(), Nend=25.0)
    y = g["_end"]
    rate = (FC * y[1] + FB * y[3]) / (FC * y[0] + FB * y[2])
    ok = abs(rate - p_th) <= 1e-3
    P(f"  KA5 EdS, jeans 1e8, split arm, integrated to ln a = 25: d ln delta_m/d ln a = {rate:.6f}; root p(p+1/2) = 1.5 mu_+ "
      f"(mu_+ {mup:.6f}): {p_th:.6f} (hand value 0.6095); |diff| {abs(rate - p_th):.2e} -> {'PASS' if ok else 'FAIL'}")
    return ok, dict(rate=rate, p_theory=p_th, mu_plus=mup)


def ka6():
    ok = True; det = {}
    for H, fn in (("H1", member_h1), ("H2", member_h2)):
        for arm in (("single", "split") if H == "H1" else ("J", "S")):
            r = fn(1e4, arm)
            dev = max(abs(t - 1) for var in r for zz in r[var].values() for t in zz.values())
            ca, cb = cls_of(r["A"]), cls_of(r["B"])
            o = dev <= 1e-3 and ca == "PASS" and cb == "PASS"
            ok = ok and o
            det[f"{H}_{arm}"] = dict(max_dev=dev, class_A=ca, class_B=cb)
            P(f"  KA6 control k_c 1e4 {H} arm {arm}: max |T^2 - 1| (bins + k5, z 3/2, A and B) {dev:.2e}; class A {ca}, B {cb} -> {'PASS' if o else 'FAIL'}")
    return ok, det


KC = [0.3, 0.5, 0.7, 1.0, 1.5, 2.0, 3.0, 4.0, 5.67, 8.0, 10.0, 14.2, 20.0, 30.0]
CONTROL = 1e4
RANK = {"PASS": 0, "UNDECIDED": 1, "FAIL": 2}


def run_members(split_arm1="split", split_arm2="S", hconv2=H_MEMBER, quiet=False):
    T = {}
    for kc in KC + [CONTROL]:
        T[kc] = {}
        for H in ("H1", "H2"):
            for armname in ("split", "single"):
                if H == "H1":
                    r = member_h1(kc, split_arm1 if armname == "split" else "single")
                else:
                    r = member_h2(kc, split_arm2 if armname == "split" else "J", hconv=hconv2)
                for var in ("A", "B"):
                    T[kc][(H, armname, var)] = dict(T2=r[var], cls=cls_of(r[var]))
    return T


def kstar(classes):
    """smallest grid member (control excluded) such that it and every larger member are not FAIL."""
    ks = None
    for kc in sorted(KC, reverse=True):
        if classes[kc] == "FAIL":
            break
        ks = kc
    mono = True
    seen_nonfail = False
    for kc in sorted(KC):
        if classes[kc] != "FAIL":
            seen_nonfail = True
        elif seen_nonfail:
            mono = False
    return ks, mono


def worse(a, b):
    return a if RANK[a] >= RANK[b] else b


def fmt_row(t2):
    return " ".join(f"{t2[float(k)]:.4f}" for k in KB346) + f" | k5 {t2[K5]:.4f}"


def worst_bin(t2):
    return min(t2[float(k)] for k in KB346)


def tables(T):
    G = {kc: worse(T[kc][("H1", "split", "A")]["cls"], T[kc][("H2", "split", "A")]["cls"]) for kc in KC + [CONTROL]}
    info = {}
    for lab, key in (("H1 split A", [("H1", "split", "A")]), ("H2 split A", [("H2", "split", "A")]),
                     ("single-fluid A (worse of H1, H2)", [("H1", "single", "A"), ("H2", "single", "A")]),
                     ("split B (worse of H1, H2)", [("H1", "split", "B"), ("H2", "split", "B")]),
                     ("single-fluid B (worse of H1, H2)", [("H1", "single", "B"), ("H2", "single", "B")])):
        c = {kc: (T[kc][key[0]]["cls"] if len(key) == 1 else worse(T[kc][key[0]]["cls"], T[kc][key[1]]["cls"])) for kc in KC}
        info[lab] = dict(zip(("kstar", "monotone"), kstar(c))) | {"classes": {str(k): v for k, v in c.items()}}
    ksg, mono = kstar(G)
    return G, ksg, mono, info


def word_of(ksg, mono, ka_ok):
    if not ka_ok or not mono:
        return "NOT EVALUABLE"
    if ksg is None or ksg >= 5.67:
        return "FOREST ROW HOLDS AT MATTER LEVEL (split law)"
    if ksg > 1:
        return "FOREST ROW LOOSENS, STILL BINDS (split law; matter level)"
    return ("FOREST ROW MOVES INTO THE GALAXY-COMPATIBLE RANGE (split law; matter level; a hit awaiting the flux-level "
            "re-grade, not a pass)")


def ser(T):
    o = {}
    for kc, d in T.items():
        o[str(kc)] = {"|".join(key): dict(cls=v["cls"], T2={z: {f"{k:.6f}": t for k, t in zz.items()} for z, zz in v["T2"].items()})
                      for key, v in d.items()}
    return o


# ====================================================================== MUTATE
if MUT:
    P("M1: baryon row of the split arm given the cold row's source (carrier share); KA3's 0.942 must move by > 0.01")
    _, d3 = ka3(mut1=True)
    m1v = d3["mu_0.3149"]["split"]
    true_v = float((solve_h2(mu_const_below(2 * np.pi / 19.952623149688797, 0.5), [h_CLASS], [0.0, 0.3, 0.5], "S")[0][0, 0] /
                    solve_h2(lambda a: np.inf, [h_CLASS], [0.0, 0.3, 0.5], "J")[0][0, 0]) ** 2)
    mv_print, mv_true = abs(m1v - 0.942), abs(m1v - true_v)
    m1 = mv_print > 0.01 and mv_true > 0.01          # stricter reading: must bite against the printed 0.942 AND the unrounded value
    P(f"  M1: mutated split T^2(1 h/Mpc, z 0) at mu 0.3149 = {m1v:.6f}; unmutated {true_v:.6f} (printed 0.942); moved {mv_true:.6f} "
      f"against the unrounded value, {mv_print:.6f} against the printed 0.942; line > 0.01 on both (stricter reading) -> "
      f"{'BITES' if m1 else 'DOES NOT BITE'}")
    P("M2: unit slip jeans = (k_h / k_c)^2 without h; KA4 must fail its tolerance")
    m2ok, d4 = ka4(hconv=1.0)
    m2 = not m2ok
    P(f"  M2 -> {'BITES' if m2 else 'DOES NOT BITE'}")
    P("M3: split arm's 1/(1 + jeans) replaced by (1 - jeans); every member's class must equal the single-fluid arm's")
    T3 = run_members(split_arm1="split_m3", split_arm2="S_m3")
    diffs = []
    for kc in KC + [CONTROL]:
        for H in ("H1", "H2"):
            for var in ("A", "B"):
                a_, b_ = T3[kc][(H, "split", var)]["cls"], T3[kc][(H, "single", var)]["cls"]
                if a_ != b_:
                    diffs.append((kc, H, var, a_, b_))
        P(f"  M3 k_c {kc:g}: " + "; ".join(f"{H} {var} mutated-split {T3[kc][(H, 'split', var)]['cls']} / single {T3[kc][(H, 'single', var)]['cls']}"
                                          for H in ("H1", "H2") for var in ("A", "B")))
    m3 = not diffs
    P(f"  M3 -> {'BITES' if m3 else 'DOES NOT BITE'} (class differences {len(diffs)})")
    allb = m1 and m2 and m3
    RES.update(M1=dict(value=m1v, unmutated=true_v, moved_vs_unrounded=mv_true, moved_vs_printed=mv_print, bites=m1, ka3=d3),
               M2=dict(bites=m2, ka4=d4), M3=dict(bites=m3, differences=diffs, table=ser(T3)), mutate_all_bite=allb)
    P(f"MUTATE: M1 {'bites' if m1 else 'DOES NOT BITE'}, M2 {'bites' if m2 else 'DOES NOT BITE'}, M3 {'bites' if m3 else 'DOES NOT BITE'} -> "
      f"{'ALL BITE' if allb else 'NOT ALL BITE'}")
    mj = os.path.join(HERE, "frs1.json")
    if os.path.exists(mj):
        S1 = json.load(open(mj))
        lw = S1.get("word", "NOT EVALUABLE") if allb else "NOT EVALUABLE"
        RES["stage1_word_from_frs1_json"] = S1.get("word"); RES["lane_word"] = lw
        P(f"LANE WORD (frs1.json stage-1 word '{S1.get('word')}' combined with the mutations, frozen section 4): {lw}"
          + ("" if allb else " (a mutation does not bite)"))
    RES["reads_sha256"] = READS
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
    print(f"[wall {time.time() - T_START:.0f} s]", flush=True)
    sys.exit(0 if allb else 1)

# ====================================================================== main: known answers first
P("\n== Known answers (all must pass before any member is graded)")
ok1, KA["KA1"] = ka1()
ok2, KA["KA2"] = ka2()
ok3, KA["KA3"] = ka3()
ok4, KA["KA4"] = ka4()
ok5, KA["KA5"] = ka5()
ok6, KA["KA6"] = ka6()
KAOK = {"KA1": ok1, "KA2": ok2, "KA3": ok3, "KA4": ok4, "KA5": ok5, "KA6": ok6}
KA_ALL = all(KAOK.values()) and pre_ok
P("Known answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in KAOK.items()) + f"; inputs equal X22 {pre_ok}")
RES["known_answers"] = KA
RES["known_answers_pass"] = KAOK
if not KA_ALL:
    RES["word"] = "NOT EVALUABLE"
    P("WORD: NOT EVALUABLE (a known answer failed; no member graded)")
    RES["reads_sha256"] = READS
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
    print(f"[wall {time.time() - T_START:.0f} s]", flush=True)
    sys.exit(2)

# ====================================================================== members
P("\n== Members: T^2 on the six L346 bins (h/Mpc " + " ".join(f"{k:.3f}" for k in KB346) + f") | k5 {K5:.4f}, at z 3 and z 2")
T = run_members()
for kc in KC + [CONTROL]:
    P(f"-- k_c {kc:g} per Mpc" + (" (control)" if kc == CONTROL else ""))
    for H in ("H1", "H2"):
        for armname in ("split", "single"):
            for var in ("A", "B"):
                d = T[kc][(H, armname, var)]
                P(f"   {H} {armname:6s} {var}: z3 {fmt_row(d['T2']['z3'])}; z2 {fmt_row(d['T2']['z2'])} -> {d['cls']}")
G, KSG, MONO, INFO = tables(T)
P("\n== Class table (graded: split arm, variable A, worse of H1 and H2)")
P("   k_c   | H1 cls    | H2 cls    | graded    | H1 T2(k5) z3/z2 worst bin z3/z2 | H2 T2(k5) z3/z2 worst bin z3/z2 | single A (H1/H2) | split B (H1/H2)")
TAB = {}
for kc in KC + [CONTROL]:
    a1, a2 = T[kc][("H1", "split", "A")], T[kc][("H2", "split", "A")]
    TAB[str(kc)] = dict(H1=a1["cls"], H2=a2["cls"], graded=G[kc],
                        H1_T2k5=[a1["T2"]["z3"][K5], a1["T2"]["z2"][K5]], H1_worst=[worst_bin(a1["T2"]["z3"]), worst_bin(a1["T2"]["z2"])],
                        H2_T2k5=[a2["T2"]["z3"][K5], a2["T2"]["z2"][K5]], H2_worst=[worst_bin(a2["T2"]["z3"]), worst_bin(a2["T2"]["z2"])])
    P(f"   {kc:<7g} | {a1['cls']:9s} | {a2['cls']:9s} | {G[kc]:9s} | {a1['T2']['z3'][K5]:.4f}/{a1['T2']['z2'][K5]:.4f} "
      f"{worst_bin(a1['T2']['z3']):.4f}/{worst_bin(a1['T2']['z2']):.4f} | {a2['T2']['z3'][K5]:.4f}/{a2['T2']['z2'][K5]:.4f} "
      f"{worst_bin(a2['T2']['z3']):.4f}/{worst_bin(a2['T2']['z2']):.4f} | {T[kc][('H1', 'single', 'A')]['cls']}/{T[kc][('H2', 'single', 'A')]['cls']} "
      f"| {T[kc][('H1', 'split', 'B')]['cls']}/{T[kc][('H2', 'split', 'B')]['cls']}")
P(f"\nk* (graded: split, A, worse of H1/H2) = {KSG if KSG is not None else 'none on the grid (> 30)'}; monotone {MONO}")
for lab, v in INFO.items():
    P(f"   beside: k* {lab} = {v['kstar'] if v['kstar'] is not None else 'none (> 30)'} (monotone {v['monotone']})")
# information only: H2 with CTS1's CLASS h for the k_h -> per Mpc conversion
T65 = {}
for kc in KC:
    T65[kc] = cls_of(member_h2(kc, "S", hconv=h_CLASS)["A"])
ks65, mono65 = kstar(T65)
P(f"   beside (information, not graded): H2 split A with k = k_h x h_CLASS {h_CLASS:.4f}: classes " +
  ", ".join(f"{kc:g} {T65[kc]}" for kc in KC) + f"; k* {ks65}; monotone {mono65}")
WORD = word_of(KSG, MONO, KA_ALL)
P(f"\nWORD (stage 1, from the known answers and the class table; the lane word also needs M1-M3 to bite: see frs1_num_MUTATE.out): {WORD}")
RES.update(members=ser(T), class_table=TAB, graded={str(k): v for k, v in G.items()}, kstar_graded=KSG, monotone=MONO, kstar_info=INFO,
           H2_hCLASS_info=dict(classes={str(k): v for k, v in T65.items()}, kstar=ks65, monotone=mono65), word=WORD)
RES["reads_sha256"] = READS
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
print(f"[wall {time.time() - T_START:.0f} s]", flush=True)
sys.exit(0)
