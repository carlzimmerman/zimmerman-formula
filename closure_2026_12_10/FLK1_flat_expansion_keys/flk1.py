#!/usr/bin/env python3
"""FLK1 numbers N2-N4, known answers KA1-KA4, gates and MUTATE (FROZEN_CRITERIA.md sections 3-4).
Expansion keys flat at rest: m(theta_e) with m'(0) = m''(0) = 0; the frozen-coefficient determinant of N1 (read from
flk1_sympy.out, lines DETCOEF: one derivation for N1 and N3) evaluated on TKS1's held layout with the clock's expansion
set to theta_c.
    OMP_NUM_THREADS=1 nice -n 15 python3 flk1.py            -> flk1.out / flk1.json  (exit 0 iff every known answer passes)
    OMP_NUM_THREADS=1 nice -n 15 python3 flk1.py --mutate   -> flk1_num_MUTATE.out / .json (exit 0 iff (a), (b), (c) behave as frozen)
numpy / scipy only. Constants, background H(z) and the layout class are copied from TKS1's tks1.py (importing it would
run its main body and write its files).
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
"""
import os, sys, json, math, time, subprocess, re
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_v] = "1"
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
TKS = os.path.join(REPO, "closure_2026_12_10", "TKS1_theta_keyed_stiffness")
MUT = "--mutate" in sys.argv; TAG = "flk1_num_MUTATE" if MUT else "flk1"; OUT = []; T0 = time.time()
HDR = "Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
def P(s=""): print(s, flush=True); OUT.append(str(s))
def save(res):
    json.dump(res, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")

# ------------------------------------------------------------------ constants (copied from tks1.py)
G = 6.67430e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19; MPC = 1e3 * KPC; GYR = 3.15576e16
K = 4 * math.pi * G; KMS = 1e3
FOOT = {"canonical": dict(a0=9.3603e-11, mu_f=1.00), "alt": dict(a0=1.1312e-10, mu_f=0.765)}
h = 0.65; H0 = 100 * h * KMS / MPC; OM = (0.0215 + 0.11958) / h**2; OL = 1 - OM
def Hz(z): return H0 * math.sqrt(OM * (1 + z) ** 3 + OL)            # radiation-free (as tks1.py's family())
MU_FOREST = 17.02 / MPC; Z_FOREST = 2.0; THZ = 3 * Hz(Z_FOREST); MF = MU_FOREST**2
MASSES = [(1e9, 1.0), (6e10, 3.0), (2e11, 5.0)]; QTOT = 59.5; RADII = [10.0, 30.0]

def law_g(gN, a0): return 0.5 * (gN + np.sqrt(gN * gN + 4 * gN * a0))
class Layout:                                                       # copied from tks1.py (+ dg, dNbar)
    def __init__(s, M, a, a0, mu_f, point=False):
        s.M, s.a, s.a0, s.mu_f, s.point = M * MSUN, a * KPC, a0, mu_f / MPC, point
    def Mb(s, r): return s.M if s.point else s.M * r**2 / (r + s.a) ** 2
    def dMb(s, r): return 0.0 if s.point else 2 * s.M * r * s.a / (r + s.a) ** 3
    def gN(s, r): return G * s.Mb(r) / r**2
    def g(s, r): return law_g(s.gN(r), s.a0)
    def q(s, r): g = s.g(r); return r**2 / G * s.a0 * g / (s.a0 + g)
    def dg(s, r):
        g = s.g(r); a0 = s.a0; dgN = G * s.dMb(r) / r**2 - 2 * G * s.Mb(r) / r**3
        return dgN * (a0 + g) ** 2 / (g * (g + 2 * a0))
    def dq(s, r):
        g = s.g(r); a0 = s.a0; dg = s.dg(r); hh = a0 * g / (a0 + g); dh = a0**2 / (a0 + g) ** 2
        return (2 * r * hh + r**2 * dh * dg) / G
    def Nbar(s, r): return s.dq(r) / (4 * math.pi * r**2)
    def dNbar(s, r):                                                # 5-point central difference, step 1e-3 r
        e = 1e-3 * r
        return (-s.Nbar(r + 2 * e) + 8 * s.Nbar(r + e) - 8 * s.Nbar(r - e) + s.Nbar(r - 2 * e)) / (12 * e)
    def u(s, r): return G * s.q(r) / (s.a0 * r**2)
    def dacc_dq(s, r): u = s.u(r); return G / r**2 * u * (2 - u) / (1 - u) ** 2
    def W2(s, r): return s.dacc_dq(r) * s.dq(r)
    def D(s, r): u = s.u(r); return K * u * (2 - u) / (1 - u) ** 2
    def edge(s, qtot):
        f = lambda lr: s.q(math.exp(lr)) - qtot * s.M
        return math.exp(brentq(f, math.log(1e-3 * KPC), math.log(1e5 * KPC), xtol=1e-14, rtol=1e-14))
    def Sbar(s, r, re):
        I, _ = quad(lambda lr: s.g(math.exp(lr)) * math.exp(lr), math.log(r), math.log(re), epsabs=0, epsrel=1e-12, limit=200)
        return -(I + s.g(re) / (s.mu_f + 1 / re))

# ------------------------------------------------------------------ key families (SI: theta in s^-1, m in m^-2)
def m0_of(foot): return (FOOT[foot]["mu_f"] / MPC) ** 2
def make_key(name, foot, sign=1.0):
    m0 = m0_of(foot); Dm = MF - m0
    if name == "const": return dict(name=name, m=lambda th: (m0, 0.0, 0.0, 0.0, 0.0), band=None, m0=m0)
    if name.startswith("Q"):
        p = int(name[1:]); c = sign * Dm / THZ**p
        def m(th):
            d = [c * math.prod(range(p - n + 1, p + 1)) * th ** (p - n) if p - n >= 0 else 0.0 for n in range(5)]
            d[0] += m0; return tuple(d)
        return dict(name=name, m=m, c=c, p=p, m0=m0, band=(0.0, math.inf))
    if name in ("PL1", "PL3"):
        tp = (1.0 if name == "PL1" else 3.0) * H0; c = Dm / (THZ - tp) ** 3
        def m(th):
            if th <= tp: return (m0, 0.0, 0.0, 0.0, 0.0)
            d = th - tp; return (m0 + c * d**3, 3 * c * d**2, 6 * c * d, 6 * c, 0.0)
        return dict(name=name, m=m, c=c, tp=tp, m0=m0, band=(tp, math.inf))
    if name == "SS":
        a, b = 3 * H0, 6 * H0; w = b - a
        def m(th):
            if th <= a: return (m0, 0.0, 0.0, 0.0, 0.0)
            if th >= b: return (MF, 0.0, 0.0, 0.0, 0.0)
            t = (th - a) / w
            return (m0 + Dm * (6 * t**5 - 15 * t**4 + 10 * t**3), Dm * (30 * t**4 - 60 * t**3 + 30 * t**2) / w,
                    Dm * (120 * t**3 - 180 * t**2 + 60 * t) / w**2, Dm * (360 * t**2 - 360 * t + 60) / w**3, Dm * (720 * t - 360) / w**4)
        return dict(name=name, m=m, m0=m0, band=(a, a + 0.5 * w))
    raise ValueError(name)
FAMS = ["Q4", "Q6", "Q8", "PL1", "PL3", "SS"]

# ------------------------------------------------------------------ the N1 determinant (from flk1_sympy.out)
SYMOUT = os.path.join(HERE, "flk1_sympy.out")
symtxt = open(SYMOUT).read() if os.path.exists(SYMOUT) else ""
DET = {}
for line in symtxt.splitlines():
    mm = re.match(r"^DETCOEF (\d+): (.*)$", line)
    if mm: DET[int(mm.group(1))] = compile(mm.group(2), "detcoef", "eval")
DETSYM = sorted(set(n for c in DET.values() for n in c.co_names) - {"I"})

# code units: length kpc, time Gyr, density such that K = 1 (rho_code = rho_SI K GYR^2)
VEL2 = (KPC / GYR) ** 2; ACC = KPC / GYR**2; RHOU = 1 / (K * GYR**2)
def background(L, r, re, key, thc):
    """Frozen background at radius r of the held layout with the clock's expansion set to thc (s^-1); code units.
    Choices (listed in NUM_RESULT.md): v = 0; theta_e = thc; every time derivative 0 (static layout); theta_e_x,
    theta_e_xx 0 (not set by the layout); rho = -m Sbar/K and its x-derivatives from the lock with S_x = g, S_xx = g';
    P_x = Nbar - rho, P_xx = dNbar/dr - rho_x; W'' = D + K."""
    m, m1, m2, m3, m4 = key["m"](thc)
    Sb = L.Sbar(r, re) / VEL2; g = L.g(r) / ACC; dg = L.dg(r) * KPC / ACC
    Nb = L.Nbar(r) / RHOU; dNb = L.dNbar(r) * KPC / RHOU; D = L.D(r) / K
    mc = (m * KPC**2, m1 * KPC**2 / GYR, m2 * KPC**2 / GYR**2, m3 * KPC**2 / GYR**3, m4 * KPC**2 / GYR**4)
    rho0 = -mc[0] * Sb; rhox = -mc[0] * g; rhoxx = -mc[0] * dg
    vals = dict(K=1.0, W_2=D + 1.0, m_0=mc[0], m_1=mc[1], m_2=mc[2], m_3=mc[3], m_4=mc[4],
                thb_x=0.0, thb_xx=thc * GYR, thb_tx=0.0, thb_txx=0.0, thb_xxx=0.0, thb_xxxx=0.0, thb_t=0.0, thb_tt=0.0,
                rhob_0=rho0, rhob_t=0.0, rhob_x=rhox, rhob_xx=rhoxx, rhob_tx=0.0,
                Pb_x=Nb - rho0, Pb_xx=dNb - rhox, Pb_t=0.0, Pb_tx=0.0)
    return vals, dict(Sb=Sb, Nb=Nb, D=D, g=g, dg=dg, dNb=dNb, m2=mc[2])

def roots_at(vals, lam_kpc):
    k = 2 * math.pi / lam_kpc; ns = dict(vals); ns["k"] = k; ns["I"] = 1j
    missing = [q for q in DETSYM if q not in ns]
    if missing: raise KeyError(f"determinant symbol without a value: {missing}")
    deg = max(DET); c = np.array([complex(eval(DET[j], {"__builtins__": {}}, ns)) if j in DET else 0j for j in range(deg, -1, -1)])
    while abs(c[0]) == 0: c = c[1:]
    # scale sigma = sref z before rooting
    sref = k * math.sqrt(abs(vals["W_2"] - 1) * abs(vals["m_2"]) * vals["rhob_0"] ** 2 / vals["m_0"] ** 2 / 2) + 1.0
    n = len(c) - 1; cs = c * sref ** np.arange(n, -1, -1); cs = cs / np.max(np.abs(cs))
    z = np.roots(cs); sg = z * sref
    for _ in range(3):                                              # Newton polish on the unscaled polynomial
        f = np.polyval(c, sg); df = np.polyval(np.polyder(c), sg); ok = np.abs(df) > 0; sg[ok] = sg[ok] - f[ok] / df[ok]
    res = float(np.max(np.abs(np.polyval(cs, sg / sref))))
    return sg, res

def formula(bg, lam_kpc):
    k = 2 * math.pi / lam_kpc; l2 = bg["m2"] * bg["Sb"] ** 2 / 2
    r2 = bg["D"] * (l2 * k**2 - bg["Nb"]); return math.sqrt(r2) if r2 > 0 else 0.0, l2

THC = [0.01, 0.1, 1.0]; LAMS3 = [1.0, 0.5, 0.25]
def N3_table(keyname, sign=1.0):
    tab = []
    for foot, fp in FOOT.items():
        key = make_key(keyname, foot, sign)
        L = Layout(6e10, 3.0, fp["a0"], fp["mu_f"]); re = L.edge(QTOT)
        for r in RADII:
            for th in THC:
                vals, bg = background(L, r * KPC, re, key, th * H0)
                row = dict(foot=foot, r_kpc=r, theta_c_H0=th, lam={})
                for lam in LAMS3:
                    sg, res = roots_at(vals, lam); f, l2 = formula(bg, lam)
                    i = int(np.argmax(sg.real))
                    row["lam"][f"{lam:g}"] = dict(max_re=float(sg[i].real), im_at_max=float(sg[i].imag), formula=f, n_roots=len(sg),
                                                  n_pos=int(np.sum(sg.real > 0)), residual=res)
                tab.append(row)
    return tab

RES = dict(lane="FLK1 numbers", mutate=MUT, header=HDR, det_symbols=DETSYM, det_degree_sigma=(max(DET) if DET else None))
P(f"FLK1 numbers{' MUTATE' if MUT else ''}. {HDR}")
P(f"Background: h {h}, Om {OM:.6f}, flat, radiation-free; theta_z = 3 H(z 2) = {THZ:.6e} s^-1 = {THZ / H0:.6f} H0. K = 4 pi G. Footings never pooled.")
if not DET: P("flk1_sympy.out has no DETCOEF lines: run flk1_sympy.py first"); sys.exit(2)
P(f"N1 determinant read from flk1_sympy.out: degree {max(DET)} in sigma; symbols {DETSYM}")

if MUT:
    P("MUTATE (a) constant key in N3; (b) flux term dropped from the theta equation in N1 (flk1_sympy.py --mutate); (c) Q4 with c reversed")
    q4 = N3_table("Q4"); ta = N3_table("const"); tc = N3_table("Q4", sign=-1.0)
    def cmp(tm, nm):
        ok = True; rows = []
        for a, b in zip(tm, q4):
            x, y = a["lam"]["0.25"]["max_re"], b["lam"]["0.25"]["max_re"]; good = bool(x < 0.01 * y); ok &= good
            rows.append(dict(foot=a["foot"], r=a["r_kpc"], th=a["theta_c_H0"], mut=x, q4=y, ratio=x / y, pass_=good))
            P(f"  {nm} [{a['foot']}] r {a['r_kpc']:g} theta_c {a['theta_c_H0']:g} H0, 0.25 kpc: largest Re sigma {x:.4e} per Gyr vs Q4 {y:.4e} "
              f"(ratio {x / y:.2e}) -> {'PASS' if good else 'FAIL'}")
        return ok, rows
    oka, ra = cmp(ta, "M-a const"); okc, rc = cmp(tc, "M-c Q4 c<0")
    pr = subprocess.run([sys.executable, os.path.join(HERE, "flk1_sympy.py"), "--mutate"], capture_output=True, text=True)
    okb = bool(pr.returncode == 0 and "MUTATE b: PASS" in pr.stdout)
    for l in pr.stdout.strip().splitlines():
        if not l.startswith("[wall"): P("    sympy: " + l[:220])
    P(f"M-a constant key: {'PASS' if oka else 'FAIL'}; M-b flux dropped (flk1_sympy.py --mutate exit {pr.returncode}): {'PASS' if okb else 'FAIL'}; "
      f"M-c Q4 with c reversed: {'PASS' if okc else 'FAIL'}")
    RES.update(Ma=dict(rows=ra, pass_=oka), Mb=dict(exit=pr.returncode, pass_=okb), Mc=dict(rows=rc, pass_=okc), MUTATE_pass=bool(oka and okb and okc))
    P(f"MUTATE: {'PASS' if (oka and okb and okc) else 'FAIL'}"); print(f"[wall {time.time() - T0:.1f} s]")
    save(RES); sys.exit(0 if (oka and okb and okc) else 1)

# ------------------------------------------------------------------ known answers
KA = {}
need = ["KA1a", "KA1b", "KA1c"]
ka1 = {n: any(l.strip().startswith(n) and l.strip().endswith("PASS") for l in symtxt.splitlines()) for n in need}
allN1 = "ALL N1 CHECKS: PASS" in symtxt
KA["KA1"] = dict(parts=ka1, all_N1=allN1, pass_=bool(all(ka1.values()) and allN1))
P(f"KA1 (flk1_sympy.out): {ka1}, all N1 checks {'PASS' if allN1 else 'FAIL'} -> {'PASS' if KA['KA1']['pass_'] else 'FAIL'}")
tj = json.load(open(os.path.join(TKS, "tks1.json")))
ka2 = []
for key, v in tj["N4"].items():
    if v["outside"]: continue
    for rw in v["rows"]:
        k = 2 * math.pi / (rw["lam_kpc"] * KPC); l2 = v["m2"] * rw["Sbar"] ** 2 / (2 * K)
        r2 = rw["W2"] * (l2 * k**2 / rw["Nbar"] - 1); e = math.sqrt(r2) * GYR if r2 > 0 else 0.0
        ka2.append(dict(key=key, r=rw["r_kpc"], lam=rw["lam_kpc"], mine=e, tks1=rw["efolds_per_Gyr"], rel=abs(e / rw["efolds_per_Gyr"] - 1)))
w2 = max(x["rel"] for x in ka2)
KA["KA2"] = dict(n=len(ka2), largest_rel=w2, pass_=bool(len(ka2) == 36 and w2 <= 1e-9))
P(f"KA2 static quadratic key, theta_c = 0: sqrt(D (l_2 k^2 - Nbar)) from tks1.json's Nbar, W2, Sbar, m2 reproduces its {len(ka2)} N4 e-fold numbers: "
  f"largest rel {w2:.2e} -> {'PASS' if KA['KA2']['pass_'] else 'FAIL'}")
# diagnostic beside KA2: this file's copy of the layout against tks1.json (N3 uses this copy)
lay = 0.0
for key, v in tj["N3"].items():
    foot, M = key.split("|"); fp = FOOT[foot]; Mv = float(M); a = dict(MASSES)[Mv]; L = Layout(Mv, a, fp["a0"], fp["mu_f"]); re = L.edge(QTOT)
    for r, x in v["at"].items():
        rr = float(r) * KPC
        lay = max(lay, abs(L.Nbar(rr) / x["Nbar"] - 1), abs(L.W2(rr) / x["W2"] - 1), abs(L.Sbar(rr, re) / x["Sbar"] - 1), abs(L.D(rr) / x["D"] - 1))
P(f"    layout copy vs tks1.json N3 (Nbar, W2, Sbar, D; 12 points): largest rel {lay:.2e} (diagnostic)")
RES["layout_copy_rel"] = lay
ka3 = []
for foot, fp in FOOT.items():
    key = make_key("Q4", foot); L = Layout(6e10, 3.0, fp["a0"], fp["mu_f"]); re = L.edge(QTOT); k = 2 * math.pi / KPC
    for r in RADII:
        rr = r * KPC; Nb, W2, Sb = L.Nbar(rr), L.W2(rr), L.Sbar(rr, re)
        l2need = Nb * (1 + (10 / GYR) ** 2 / W2) / k**2; mpp = 2 * K * l2need / Sb**2; thc = math.sqrt(mpp / (12 * key["c"]))
        ref = tj["beside_ii"][foot]["rows"][f"{r:g}"]["theta_c"]
        ka3.append(dict(foot=foot, r=r, theta_c=thc, theta_c_H0=thc / H0, tks1=ref, rel=abs(thc / ref - 1)))
w3 = max(x["rel"] for x in ka3)
KA["KA3"] = dict(rows=ka3, largest_rel=w3, pass_=bool(w3 <= 1e-6))
P("KA3 Q4 key, theta_c for 10 e-folds/Gyr at 1 kpc (6e10, r 10/30): " + ", ".join(f"[{x['foot']}] r {x['r']:g}: {x['theta_c']:.6e} s^-1 "
  f"({x['theta_c_H0']:.5e} H0) vs {x['tks1']:.6e}" for x in ka3) + f"; largest rel {w3:.2e} -> {'PASS' if KA['KA3']['pass_'] else 'FAIL'}")
ka4 = {}
for foot in FOOT:
    for nm in FAMS:
        key = make_key(nm, foot); m0 = key["m0"]
        a = abs(key["m"](0.0)[0] / m0 - 1); b = abs(key["m"](THZ)[0] / MF - 1); c1, c2 = key["m"](0.0)[1:3]
        ka4[f"{foot}|{nm}"] = dict(m0_rel=a, mz_rel=b, m1_0=c1, m2_0=c2, pass_=bool(a <= 1e-12 and b <= 1e-12 and c1 == 0 and c2 == 0))
sym4 = [l for l in symtxt.splitlines() if l.strip().startswith("KA4 ") and "joins" in l]   # family lines only (not the header)
sym4ok = len(sym4) == 6 and all(l.strip().endswith("PASS") for l in sym4)
KA["KA4"] = dict(numeric=ka4, symbolic_lines=len(sym4), symbolic_pass=sym4ok, pass_=bool(sym4ok and all(v["pass_"] for v in ka4.values())))
P(f"KA4 families: numeric m(0), m(theta_z) largest rel {max(max(v['m0_rel'], v['mz_rel']) for v in ka4.values()):.2e}, m'(0) = m''(0) = 0 in every family; "
  f"symbolic (flk1_sympy.out, 6 families incl. joins) {'PASS' if sym4ok else 'FAIL'} -> {'PASS' if KA['KA4']['pass_'] else 'FAIL'}")
RES["KA"] = KA; KA_ALL = all(v["pass_"] for v in KA.values())

# ------------------------------------------------------------------ N2 families
P("N2 key families: m(0) = mu_f^2, m(theta_z) = (17.02 per Mpc)^2; band = {m'' > 0}; largest m'' and J on (0, theta_z)")
N2 = {}
def sqmpp(key, th): return math.sqrt(max(key["m"](th)[2], 0.0))
for foot in FOOT:
    for nm in FAMS:
        key = make_key(nm, foot); Dm = MF - key["m0"]
        brk = [x for x in (key.get("tp"), 3 * H0 if nm == "SS" else None, 4.5 * H0 if nm == "SS" else None, 6 * H0 if nm == "SS" else None) if x]
        pts = sorted([0.0] + brk + [THZ]); J = 0.0
        for a, b in zip(pts[:-1], pts[1:]): J += quad(lambda th: sqmpp(key, th), a, b, epsabs=0, epsrel=1e-12, limit=200)[0]
        grid = np.linspace(0, THZ, 200001); mpp = np.array([key["m"](th)[2] for th in grid])
        if nm == "SS":
            ts = (3 - math.sqrt(3)) / 6; thmax = 3 * H0 + ts * 3 * H0
        else: thmax = THZ
        mmax = key["m"](thmax)[2]
        pos = grid[mpp > 0]; scan = (float(pos.min() / H0), float(pos.max() / H0)) if len(pos) else None
        if nm.startswith("Q"): p = key["p"]; Jan = 2 * math.sqrt(Dm * (p - 1) / p)
        elif nm.startswith("PL"): Jan = (2 / 3) * math.sqrt(6 * Dm)
        else: Jan = None
        b0, b1 = key["band"]
        N2[f"{foot}|{nm}"] = dict(band_H0=(b0 / H0, b1 / H0 if b1 != math.inf else "inf"), band_scan_H0=scan, max_mpp=mmax, max_mpp_at_H0=thmax / H0,
                                  J=J, J_analytic=Jan, J_over_sqrtDm=J / math.sqrt(Dm))
        P(f"  [{foot}] {nm}: band ({b0 / H0:g}, {'inf' if b1 == math.inf else f'{b1 / H0:g}'}) H0 (scan on (0, theta_z]: {scan[0]:.5f} to {scan[1]:.5f} H0); "
          f"largest m'' {mmax:.4e} s^2 m^-2 at {thmax / H0:.4f} H0; J {J:.6e} m^-1 (J/sqrt(Dm) {J / math.sqrt(Dm):.6f}"
          + (f"; analytic {Jan:.6e}" if Jan else "") + ")")
RES["N2"] = N2

# ------------------------------------------------------------------ N3
P("N3 full N1 determinant at the layout point (Q4, 6e10 Msun): largest Re sigma (per Gyr) at wavelength 1 / 0.5 / 0.25 kpc; formula sqrt(D (l_2 k^2 - Nbar)) beside")
N3 = N3_table("Q4")
GFIN = {}
for foot in FOOT:
    ok = True
    for row in [x for x in N3 if x["foot"] == foot]:
        rr = [row["lam"][f"{l:g}"]["max_re"] for l in LAMS3]; ff = [row["lam"][f"{l:g}"]["formula"] for l in LAMS3]
        ratios = [rr[1] / rr[0], rr[2] / rr[1]] if min(rr) > 0 else [float("nan")] * 2
        good = bool(min(rr) > 0 and all(1.6 <= q <= 2.4 for q in ratios)); ok &= good
        row.update(ratios=ratios, gfin_row=good)
        P(f"  [{foot}] r {row['r_kpc']:g} kpc, theta_c {row['theta_c_H0']:g} H0: " + " / ".join(f"{a:.4e}" for a in rr)
          + "  (formula " + " / ".join(f"{b:.4e}" for b in ff) + f"); ratios {ratios[0]:.4f}, {ratios[1]:.4f}; "
          f"roots {row['lam']['1']['n_roots']}, growing {row['lam']['0.25']['n_pos']}; max residual {max(row['lam'][f'{l:g}']['residual'] for l in LAMS3):.1e} -> {'PASS' if good else 'FAIL'}")
    GFIN[foot] = bool(ok)
    P(f"  G-FIN [{foot}]: {'PASS' if ok else 'FAIL'}")
RES["N3"] = N3; RES["G_FIN"] = GFIN
# diagnostic: static check of the determinant against the TKS1 formula (quadratic key, theta_c = 0)
fp = FOOT["canonical"]; L = Layout(6e10, 3.0, fp["a0"], fp["mu_f"]); re = L.edge(QTOT)
m0q = m0_of("canonical"); m2q = 2 * (MF - m0q) / THZ**2
quadkey = dict(m=lambda th: (m0q + m2q * th**2 / 2, m2q * th, m2q, 0.0, 0.0))
vals, bg = background(L, 10 * KPC, re, quadkey, 0.0); sg, _ = roots_at(vals, 1.0); f, _ = formula(bg, 1.0)
P(f"    diagnostic: quadratic key of TKS1 at theta_c = 0, canonical r 10 kpc, 1 kpc: determinant {sg.real.max():.6e} vs formula {f:.6e} per Gyr (TKS1 N4 4.20e4)")
RES["diag_static_quadratic"] = dict(det=float(sg.real.max()), formula=f)

# ------------------------------------------------------------------ N4 information (no gate, no line)
P("N4 information (no gate; a rate that grows with k has no natural wavelength, so no line is drawn)")
P("  theta_tol (H0 units): the expansion at which l_2 k^2 = Nbar; eps_tol = theta_tol / (3 Omega), Omega^2 = D Nbar; wavelengths 0.1 / 1 / 10 kpc")
N4 = {}
for foot, fp in FOOT.items():
    for (M, a) in MASSES:
        L = Layout(M, a, fp["a0"], fp["mu_f"]); re = L.edge(QTOT)
        if re < 30 * KPC: N4[f"{foot}|{M:g}"] = dict(outside=True, edge_kpc=re / KPC); P(f"  [{foot}] {M:g}: edge {re / KPC:.2f} kpc, outside"); continue
        for r in RADII:
            rr = r * KPC; Nb, W2, Sb = L.Nbar(rr), L.W2(rr), L.Sbar(rr, re); Om = math.sqrt(W2)
            for nm in ("Q4", "Q6", "Q8"):
                key = make_key(nm, foot); p, c = key["p"], key["c"]; tt, ee = [], []
                for lam in (0.1, 1.0, 10.0):
                    k = 2 * math.pi / (lam * KPC); need_ = 2 * K * Nb / (k**2 * Sb**2); th = (need_ / (c * p * (p - 1))) ** (1 / (p - 2))
                    tt.append(th / H0); ee.append(th / (3 * Om))
                N4[f"{foot}|{M:g}|{r:g}|{nm}"] = dict(theta_tol_H0=tt, eps_tol=ee, Omega_per_Gyr=Om * GYR)
                P(f"  [{foot}] {M:g} Msun r {r:g} kpc {nm}: theta_tol " + " / ".join(f"{q:.4e}" for q in tt) + " H0; eps_tol "
                  + " / ".join(f"{q:.4e}" for q in ee) + f"  (Omega {Om * GYR:.4e} per Gyr)")
P("  scale (labelled as a scale): largest sqrt(D l_2) k in the band on (0, theta_z], 1 kpc wavelength, held zone 6e10 Msun r 10 kpc")
P("  E (labelled illustrative): k sqrt(D Sbar^2/(2K)) J tau / theta_z, tau 1 Gyr, 1 kpc: a clock slowing uniformly from the z 2 mean to rest in")
P("  1 Gyr with the end state's D and Sbar (6e10 Msun, r 10 kpc)")
SC = {}
for foot, fp in FOOT.items():
    L = Layout(6e10, 3.0, fp["a0"], fp["mu_f"]); re = L.edge(QTOT); rr = 10 * KPC; D, Sb = L.D(rr), L.Sbar(rr, re); k = 2 * math.pi / KPC
    for nm in FAMS:
        n2 = N2[f"{foot}|{nm}"]; sc = math.sqrt(D * n2["max_mpp"] * Sb**2 / (2 * K)) * k
        E = k * math.sqrt(D * Sb**2 / (2 * K)) * n2["J"] * GYR / THZ
        SC[f"{foot}|{nm}"] = dict(scale_per_Gyr=sc * GYR if nm in ("PL1", "PL3", "SS") else None, E=E)
        P(f"  [{foot}] {nm}: " + (f"scale {sc * GYR:.4e} per Gyr; " if nm in ("PL1", "PL3", "SS") else "") + f"E (illustrative) {E:.4e}")
RES["N4"] = N4; RES["N4_scale_E"] = SC

# ------------------------------------------------------------------ gates and words
P("Gates and words (section 4)")
sym_exact = KA["KA1"]["pass_"]
P(f"WORD: [N1] {'ELLIPTIC BAND: SYMBOL EXACT' if sym_exact else '(no word: KA1 fails)'}")
for foot in FOOT:
    w = "NOT EVALUABLE (a known answer failed)" if not KA_ALL else ("GROWTH AT GALAXY WAVELENGTHS" if GFIN[foot] else "(no word: G-FIN fails)")
    P(f"WORD: [{foot}] {w}")
if not KA_ALL: lane = "NOT EVALUABLE"
elif sym_exact and all(GFIN.values()): lane = ("CLASS CLOSED (twice-differentiable expansion-keyed stiffness, stiffer at rest; flat and plateau keys included)"
                                               " -- numbers side only; needs Lean F1 to F4")
elif not all(GFIN.values()): lane = "OPEN (flat keys)"
else: lane = "(no lane word from the numbers)"
P(f"WORD: [lane, numbers alone support] {lane}")
RES.update(KA_all_pass=KA_ALL, words=dict(symbol=sym_exact, G_FIN=GFIN, lane_numbers_support=lane))
P(f"Known answers: {'ALL PASS' if KA_ALL else 'FAIL'}")
print(f"[wall {time.time() - T0:.1f} s]")
save(RES); sys.exit(0 if KA_ALL else 1)
