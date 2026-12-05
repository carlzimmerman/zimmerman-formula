#!/usr/bin/env python3
"""KSC1 numeric part: the strong-coupling length l_sc = 1/k_sc of the khronon scalar of v3s on the record's backgrounds
(criteria FROZEN_CRITERIA.md, committed alone first; symbolic inputs from ksc1_symbolic.py / .out).

Definition (frozen, section 2): k_sc^2 * g(k_sc) * sqrt(hbar) = 1 with
  g = g1 * max(1, r2, rW),  g1 = 1 / (2 rho^(3/4) |V(k)|^(1/4))       (V1, the Galilean vertex -drho |grad dsig|^2/2)
  r2 = eps3 rho / (3 |V|), eps3 = gamma_L f'''(q) / b                 (V2, the Pi^6 stiffness vertex)
  rW = 2 K^2 rho / (3 a0 (1 - Y)^3 k^3 |V|)                         (W's longitudinal cubic K^2 dP^3 / (3 a0 (1-Y)^3))
  V(k) = 1/chi - K/k^2, chi = qH/(1 + G qH) + mu_K^2/K, qH = k^2/(K M), G = gamma_L Theta   (KA3: = record's root)
D1' cross-check: hbar k^5 = rho |omega(k)|, omega^2 = rho k^2 V.
Reads (sha256 checked against H2N2's list): closure_2026_12_04/H2N2_h2_step2_analytic_bound/ckpt/bg_B3_<foot>.npz,
bg_B4_<foot>_npd1000.npz, bg_B5_<foot>_npd1000.npz; AC21 iter_6 form.json (f'' pieces). Edits nothing.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys, json, math, hashlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
import mpmath as mp
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
H2N2 = os.path.join(ROOT, "closure_2026_12_04", "H2N2_h2_step2_analytic_bound")
FORM = os.path.join(ROOT, "action_search_2026_11_05", "AC21_smooth_3d", "iter_6_fast_decay", "form.json")

# constants: QX17C / SSG1's (ssg1_common.py line 14), hbar and eV CODATA
G_SI, C_SI, MSUN, PC, AU, KPC = 6.674e-11, 2.998e8, 1.989e30, 3.0857e16, 1.496e11, 3.0857e19
MPC = 3.0857e22
HBAR, EV = 1.054571817e-34, 1.602176634e-19
KAPPA = 0.5
K = 4 * math.pi * G_SI
FOOT = {"canonical": (9.3603e-11, 21.7), "alt": (1.1312e-10, 22.9)}     # a0, L* [pc] for B2, B4, B5 (QX17C)
MU_P9 = 1e9 / MPC
mp.mp.dps = 40


def rho_DE(a0):
    return a0 ** 2 / (KAPPA ** 2 * C_SI ** 2 * G_SI)


# ----------------------------------------------------------------------------------------------- blend f'', f'''
_q = sp.symbols("q")
_form = json.load(open(FORM))
PIECES = []
for lo, hi, ex in _form["pieces"]:
    e = sp.sympify(ex)
    PIECES.append((float(sp.Rational(lo)), float(sp.Rational(hi)), sp.lambdify(_q, e, "mpmath"),
                   sp.lambdify(_q, sp.diff(e, _q), "mpmath")))


def f2f3(q):
    if q <= 0:
        return 0.0, 0.0
    if q >= 1:
        return 1.0, 0.0
    for lo, hi, a, b in PIECES:
        if lo < q <= hi:
            x = mp.mpf(q)
            return float(a(x)), float(b(x))
    raise ValueError(q)


# ----------------------------------------------------------------------------------------------- backgrounds
def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


LISTED = {}
for line in open(os.path.join(H2N2, "bg_copies_sha256.txt")):
    h, f = line.split()
    LISTED[os.path.basename(f)] = h


def load(name):
    p = os.path.join(H2N2, "ckpt", name)
    ok = LISTED.get(name) == sha(p)
    return dict(np.load(p, allow_pickle=False)), ok


def li(x, xn, yn):
    """log-log interpolation for positive data, else log-linear."""
    xn = np.asarray(xn); yn = np.asarray(yn)
    if np.all(yn > 0):
        return float(np.exp(np.interp(math.log(x), np.log(xn), np.log(yn))))
    return float(np.interp(math.log(x), np.log(xn), yn))


class B3:
    def __init__(self, foot):
        self.d, self.ok = load(f"bg_B3_{foot}.npz")
        d = self.d
        self.a0, self.rM, self.Lstar = float(d["A0"]), float(d["rM"]), float(d["Lam"]) * float(d["rM"])
        self.unit = self.a0 / (K * self.rM)                          # rho unit a0/(K r_M)
        self.r = d["r"] * self.rM
        self.rmin, self.rmax = float(self.r[0]), float(self.Lstar)   # graded domain [r_in, L*]

    def point(self, R, bracket):
        d = self.d
        R = min(max(R, self.rmin), float(self.r[-1]))
        rho_th = np.array([li(R, self.r, d["rho"][:, j]) if np.all(d["rho"][:, j] > 0) else
                           float(np.interp(math.log(R), np.log(self.r), d["rho"][:, j])) for j in range(d["rho"].shape[1])])
        x_th = np.array([li(R, self.r, d["vm"][:, j]) for j in range(d["vm"].shape[1])])
        if bracket == "lo":
            rho = (rho_th.min() + float(d["rgal_lo"])) * self.unit
            Mm1 = float(x_th.min())                                   # M_T - 1 = x
            Y = Mm1 / (1 + Mm1)
        else:
            rho = (rho_th.max() + float(d["rgal_hi"])) * self.unit
            xm = float(x_th.max())
            Mm1 = (1 + xm) ** 2 - 1                                   # M_L - 1
            Y = xm / (1 + xm)
        q = rho / rho_DE(self.a0)
        th, f3 = f2f3(q)
        return dict(rho=rho, Theta=th, f3=f3, q=q, Mm1=Mm1, Y=Y, a0=self.a0, Lstar=self.Lstar, R=R)


class B45:
    def __init__(self, bg, foot):
        self.d, self.ok = load(f"bg_{bg}_{foot}_npd1000.npz")
        d = self.d
        self.a0, Lpc = FOOT[foot]
        assert abs(float(d["Lpc"]) - Lpc) < 1e-9
        self.Lstar = Lpc * PC
        self.Zb = float(d["Zb"])
        self.s, self.Y, self.sm, self.Zm = d["s"], d["Y"], d["smid"], d["Zm"]
        self.rmin, self.rmax = float(self.sm[1]) * self.Lstar, float(self.sm[-1]) * self.Lstar

    def point(self, R, bracket):
        s = R / self.Lstar
        sel = self.sm > 0
        Z = li(s, self.sm[sel], self.Zm[sel])
        seln = self.s > 0
        Y = abs(li(s, self.s[seln], np.abs(self.Y[seln]) + 1e-300))
        rho = Z * self.a0 / (K * self.Lstar)
        q = Z / self.Zb
        th, f3 = f2f3(q)
        Mm1 = Y / (1 - Y) if bracket == "lo" else (1 / (1 - Y) ** 2 - 1)
        return dict(rho=rho, Theta=th, f3=f3, q=q, Mm1=Mm1, Y=Y, a0=self.a0, Lstar=self.Lstar, R=R)


def B2point(foot):
    a0, Lpc = FOOT[foot]
    rho = 2 * rho_DE(a0)
    return dict(rho=rho, Theta=1.0, f3=0.0, q=2.0, Mm1=0.0, Y=0.0, a0=a0, Lstar=Lpc * PC, R=float("nan"))


# ----------------------------------------------------------------------------------------------- the scale
def Vk(P, k, mu):
    gam = K * P["Lstar"] ** 2 / 2
    G = mp.mpf(gam) * P["Theta"]
    k = mp.mpf(k)
    if mu == 0:
        return G + K * mp.mpf(P["Mm1"]) / k ** 2
    M = 1 + mp.mpf(P["Mm1"])
    chi0 = 1 / (G + K * M / k ** 2)
    return 1 / (chi0 + mp.mpf(mu) ** 2 / K) - K / k ** 2


def couplings(P, k, mu):
    V = Vk(P, k, mu)
    aV = abs(V)
    rho = mp.mpf(P["rho"])
    g1 = 1 / (2 * rho ** mp.mpf(0.75) * aV ** mp.mpf(0.25))
    gam = K * P["Lstar"] ** 2 / 2
    eps3 = gam * P["f3"] / rho_DE(P["a0"])
    r2 = eps3 * rho / (3 * aV)
    rW = 2 * K ** 2 * rho / (3 * P["a0"] * (1 - mp.mpf(P["Y"])) ** 3 * mp.mpf(k) ** 3 * aV)
    # V2 and W's cubic act on the P charge dD, not on drho_tot: dD = drho_tot * chi0/chi (chi0 the P-sector
    # compliance 1/(G + K M/k^2), chi = chi0 + mu_K^2/K). Factor 1 at mu_K = 0. (Correction D7.)
    M = 1 + mp.mpf(P["Mm1"])
    G = mp.mpf(gam) * P["Theta"]
    chi0 = 1 / (G + K * M / mp.mpf(k) ** 2)
    sfac = chi0 / (chi0 + mp.mpf(mu) ** 2 / K)
    r2 = r2 * sfac ** 3
    rW = rW * sfac ** 3
    return V, g1, float(r2), float(rW)


def F_vertex(P, k, mu, use=("V1", "V2", "W")):
    V, g1, r2, rW = couplings(P, k, mu)
    mult = max([1.0] + ([r2] if "V2" in use else []) + ([rW] if "W" in use else []))
    return float(mp.log(mp.mpf(k) ** 2 * g1 * mult * mp.sqrt(HBAR)))


def F_d1p(P, k, mu):
    V = Vk(P, k, mu)
    om = mp.mpf(k) * mp.sqrt(mp.mpf(P["rho"]) * abs(V))
    return float(mp.log(HBAR * mp.mpf(k) ** 5 / (mp.mpf(P["rho"]) * om)))


def roots(fun, lo=1e-26, hi=1e14, n=481):
    ks = np.geomspace(lo, hi, n)
    vals = [fun(k) for k in ks]
    out = []
    for i in range(n - 1):
        if vals[i] == 0 or (vals[i] < 0) != (vals[i + 1] < 0):
            a, b = math.log(ks[i]), math.log(ks[i + 1])
            fa = vals[i]
            for _ in range(80):
                m = 0.5 * (a + b)
                fm = fun(math.exp(m))
                if (fm < 0) == (fa < 0):
                    a, fa = m, fm
                else:
                    b = m
            out.append(math.exp(0.5 * (a + b)))
    return out, (vals[0], vals[-1])


def scale(P, mu, use=("V1", "V2", "W")):
    rv, ends = roots(lambda k: F_vertex(P, k, mu, use))
    rd, _ = roots(lambda k: F_d1p(P, k, mu))
    if not rv:
        return dict(k_sc=None, ends=ends)
    k = min(rv)                                     # smallest k = largest l_sc (conservative)
    V, g1, r2, rW = couplings(P, k, mu)
    om2 = float(mp.mpf(P["rho"]) * k ** 2 * V)
    kd = min(rd) if rd else None
    return dict(k_sc=k, l_sc=1 / k, n_roots=len(rv), V=float(V), omega2=om2, jeans=om2 < 0,
                E_sc_eV=HBAR * math.sqrt(abs(om2)) / EV, v_ph=math.sqrt(P["rho"] * abs(float(V))),
                r2=r2, rW=rW, k_D1p=kd, ratio_D1p=(k / kd if kd else None))


# ----------------------------------------------------------------------------------------------- KA2
def ka2():
    rho, cs = 1e-21, 10.0
    P = dict(rho=rho, Theta=1.0, f3=0.0, q=2.0, Mm1=0.0, Y=0.0, a0=9.3603e-11, R=1.0)
    # choose L* so that gamma_L Theta rho = cs^2
    P["Lstar"] = math.sqrt(2 * cs ** 2 / (K * rho))
    s = scale(P, 0.0)
    k_exp = (4 * rho * cs / HBAR) ** 0.25
    kd_exp = (rho * cs / HBAR) ** 0.25
    rel = abs(s["k_sc"] / k_exp - 1)
    reld = abs(s["k_D1p"] / kd_exp - 1)
    ok = rel < 1e-10 and reld < 1e-10 and abs(s["ratio_D1p"] / 4 ** 0.25 - 1) < 1e-10
    return dict(k_sc=s["k_sc"], k_expected=k_exp, rel=rel, k_D1p=s["k_D1p"], k_D1p_expected=kd_exp, rel_D1p=reld,
                ratio=s["ratio_D1p"], PASS=bool(ok))


# ----------------------------------------------------------------------------------------------- comparison points
def comparison_points():
    pts = []
    for bk in ("lo", "hi"):
        for lab, lc in (("C1a lab 1 m", 1.0), ("C1b lab 5e-5 m", 5e-5)):
            pts.append(("B3", bk, lab, 1 * AU, lc))
        for R in (1, 30, 1000):
            pts.append(("B3", bk, f"C2 Solar System R = {R} AU", R * AU, 0.1 * R * AU))
        pts.append(("B3", bk, "C3 wide binary 1000 AU", 1000 * AU, 1000 * AU))
        pts.append(("B3", bk, "C3 wide binary 0.1 pc", 0.1 * PC, 0.1 * PC))
        pts.append(("B3", bk, "C4 L* (B3 domain end)", None, None))
    for bk in ("lo", "hi"):
        for lab, lc in (("C1a lab 1 m", 1.0), ("C1b lab 5e-5 m", 5e-5)):
            pts.append(("B4", bk, lab, 1 * AU, lc))
        for R in (1, 30, 1000):
            pts.append(("B4", bk, f"C2 Solar System R = {R} AU", R * AU, 0.1 * R * AU))
        pts.append(("B4", bk, "C3 wide binary 1000 AU", 1000 * AU, 1000 * AU))
        pts.append(("B4", bk, "C3 wide binary 0.1 pc", 0.1 * PC, 0.1 * PC))
        pts.append(("B4", bk, "C4 L*", None, None))
        pts.append(("B5", bk, "C4 L*", None, None))
        for R in (1, 10, 100, 1000):
            pts.append(("B5", bk, f"C5 galaxy R = {R} kpc", R * KPC, 0.1 * R * KPC))
    pts.append(("B2", "-", "C6 cosmology 1 Mpc", None, MPC))
    return pts


def classical(P, R, lc, mu, label, bg):
    """D2 (information): v(k_c) at k_c = 1/l_c and the driven ratio |dphi| / max(u^2, v^2)."""
    if R is None or not np.isfinite(R):
        return None
    kc = 1 / lc
    v = math.sqrt(P["rho"] * abs(float(Vk(P, kc, mu))))
    if bg in ("B3", "B4"):
        Msrc = MSUN
        if label.startswith("C3"):
            us = {"orbital (2 G Msun / R)^1/2": math.sqrt(2 * G_SI * MSUN / R), "frame 370 km/s": 3.7e5}
        else:
            us = {"orbital (G Msun / R)^1/2": math.sqrt(G_SI * MSUN / R), "frame 370 km/s": 3.7e5}
    else:
        Msrc = 5e10 * MSUN
        us = {"circular (G M_b / R)^1/2": math.sqrt(G_SI * Msrc / R), "frame 220 km/s": 2.2e5}
    dphi = G_SI * Msrc / R
    return dict(v_at_kc=v, dphi=dphi, ratios={k: dphi / max(u ** 2, v ** 2) for k, u in us.items()})


# ----------------------------------------------------------------------------------------------- far region
def far_region(bgobj, bg, foot, mu):
    out = {}
    rmax = bgobj.rmax
    Rs = np.geomspace(rmax / 10, rmax / 1.01, 9)
    prof = {k: [] for k in ("rho", "Theta", "Mm1")}
    for R in Rs:
        P = bgobj.point(R, "lo")
        for kk in prof:
            prof[kk].append(P[kk])
    for kk in prof:
        y = np.array(prof[kk])
        out[f"slope_{kk}"] = float(np.polyfit(np.log(Rs), np.log(y), 1)[0]) if np.all(y > 0) else None
    # l_sc(R) over the whole graded / solved range, three readings: full, Theta only (W gap off), W only (Theta off)
    Rgrid = np.geomspace(max(bgobj.rmin, 1e-3 * bgobj.Lstar), rmax / 1.01, 25)
    rows = []
    for R in Rgrid:
        P = bgobj.point(R, "lo")
        full = scale(P, mu)
        Pt = dict(P); Pt["Mm1"] = 0.0
        th = scale(Pt, mu) if P["Theta"] > 0 or mu > 0 else dict(l_sc=float("inf"))
        Pw = dict(P); Pw["Theta"] = 0.0; Pw["f3"] = 0.0
        wo = scale(Pw, mu)
        rows.append(dict(R_m=float(R), R_over_Lstar=float(R / bgobj.Lstar), l_full=full.get("l_sc"),
                         l_theta_only=th.get("l_sc"), l_W_only=wo.get("l_sc"), jeans=full.get("jeans"),
                         rho=P["rho"], Theta=P["Theta"], Mm1=P["Mm1"]))
    out["rows"] = rows

    def slope_and_Rx(key):
        last = [(r["R_m"], r[key]) for r in rows[-8:] if r[key] and np.isfinite(r[key])]
        if len(last) < 3:
            return None, None, None
        x = np.log([a for a, _ in last]); y = np.log([b for _, b in last])
        p = float(np.polyfit(x, y, 1)[0])
        inside = [r["R_m"] for r in rows if r[key] and np.isfinite(r[key]) and r[key] >= r["R_m"]]
        if inside:
            return p, float(min(inside)), "INSIDE THE SOLVED BACKGROUND"
        if p > 1:
            R0, l0 = last[-1]
            Rx = R0 * (R0 / l0) ** (1 / (p - 1))
            return p, float(Rx), "EXTRAPOLATED"
        return p, None, "NEVER (slope <= 1)"

    for key in ("l_full", "l_theta_only", "l_W_only"):
        p, Rx, how = slope_and_Rx(key)
        out[f"{key}_slope"] = p
        out[f"{key}_Rx_m"] = Rx
        out[f"{key}_Rx_kind"] = how
    return out


# ----------------------------------------------------------------------------------------------- main
def fmt(x):
    return "None" if x is None else f"{x:.3e}"


def main(outp):
    res = dict(KA2=ka2())
    print(f"KA2 fluid limit: k_sc rel err {res['KA2']['rel']:.1e}, D1' rel err {res['KA2']['rel_D1p']:.1e}, "
          f"ratio {res['KA2']['ratio']:.6f} (4^1/4 = {4 ** 0.25:.6f}); PASS {res['KA2']['PASS']}")
    graded = {}
    for foot in ("canonical", "alt"):
        b3 = B3(foot); b4 = B45("B4", foot); b5 = B45("B5", foot)
        loads = dict(B3=b3.ok, B4=b4.ok, B5=b5.ok)
        print(f"\n=== {foot}: background sha256 ok {loads}; B3 L* {b3.Lstar / PC:.2f} pc, B4/B5 L* {b4.Lstar / PC:.2f} pc")
        objs = dict(B3=b3, B4=b4, B5=b5)
        fr = res.setdefault(foot, dict(loads=loads, points=[], far={}))
        for mu, mulab in ((0.0, "mu0"), (MU_P9, "P9")):
            for bg, bk, label, R, lc in comparison_points():
                if bg == "B2":
                    P = B2point(foot)
                else:
                    o = objs[bg]
                    if R is None:
                        R = o.Lstar
                        lc = 0.1 * o.Lstar
                    if R < o.rmin * 0.999 or R > o.rmax * 1.001:
                        fr["points"].append(dict(bg=bg, bracket=bk, label=label, mu=mulab, R=R, l_c=lc,
                                                 status="OUTSIDE SOLVED BACKGROUND"))
                        continue
                    P = o.point(R, bk)
                s = scale(P, mu)
                cl = classical(P, R, lc, mu, label, bg)
                lsc = s.get("l_sc")
                if lsc is None:
                    st = "NO ROOT"
                elif lsc >= lc:
                    st = "STRONG"
                elif lsc <= lc / 10:
                    st = "WEAK"
                else:
                    st = "BETWEEN"
                d1ok = s.get("ratio_D1p") is not None and 0.5 <= s["ratio_D1p"] <= 2.0
                row = dict(bg=bg, bracket=bk, label=label, mu=mulab, R=R, l_c=lc, status=st, D1p_ok=d1ok,
                           point={k: P[k] for k in ("rho", "Theta", "q", "Mm1", "Y")}, scale=s, classical=cl)
                fr["points"].append(row)
                print(f"{mulab:4s} {bg} {bk:2s} {label:28s} R {fmt(R)} m  rho {P['rho']:.2e} Th {P['Theta']:.2e} "
                      f"M-1 {P['Mm1']:.2e} | l_sc {fmt(lsc)} m vs l_c {lc:.2e} -> {st}; v_ph(k_sc) {s.get('v_ph', 0):.2e} "
                      f"m/s; E_sc {s.get('E_sc_eV', 0):.2e} eV; r2 {s.get('r2', 0):.2e} rW {s.get('rW', 0):.2e}; "
                      f"D1' ratio {s.get('ratio_D1p') or 0:.3f}{' JEANS' if s.get('jeans') else ''}")
            for bg in ("B4", "B5"):
                fr["far"][f"{bg}|{mulab}"] = far_region(objs[bg], bg, foot, mu)
                f = fr["far"][f"{bg}|{mulab}"]
                print(f"far {bg} {mulab}: slopes rho {f['slope_rho']}, Theta {f['slope_Theta']}, M-1 {f['slope_Mm1']}; "
                      f"l_sc slope full {f['l_full_slope']} (R_x {fmt(f['l_full_Rx_m'])} m, {f['l_full_Rx_kind']}); "
                      f"Theta-only {f['l_theta_only_slope']} (R_x {fmt(f['l_theta_only_Rx_m'])}, {f['l_theta_only_Rx_kind']}); "
                      f"W-only {f['l_W_only_slope']} (R_x {fmt(f['l_W_only_Rx_m'])}, {f['l_W_only_Rx_kind']})")
        # grade (P9 graded, mu0 beside)
        for mulab in ("P9", "mu0"):
            rows = [r for r in fr["points"] if r["mu"] == mulab and r.get("status") not in ("OUTSIDE SOLVED BACKGROUND",)]
            strong = [r for r in rows if r["status"] == "STRONG"]
            between = [r for r in rows if r["status"] in ("BETWEEN", "NO ROOT")]
            d1bad = [r for r in rows if not r["D1p_ok"]]
            if not (res["KA2"]["PASS"] and all(loads.values())):
                word = "NOT DECIDED (KA or background load failed)"
            elif strong:
                big = max(strong, key=lambda r: r["l_c"])
                word = f"STRONGLY COUPLED AT {big['l_c']:.3e} m ({big['bg']} {big['bracket']}, {big['label']}, {mulab})"
            elif between or d1bad:
                word = ("NOT DECIDED (" + ", ".join(sorted({f"{r['bg']} {r['label']}" for r in between})) +
                        ("; D1' disagrees at " + ", ".join(sorted({f"{r['bg']} {r['bracket']} {r['label']}" for r in d1bad}))
                         if d1bad else "") + ")")
            else:
                word = "WEAKLY COUPLED ON THE SCALES USED"
            graded[f"{foot}|{mulab}"] = word
            print(f"WORD {foot} {mulab}: {word}")
    res["words"] = graded
    json.dump(res, open(outp, "w"), indent=1, default=float)


if __name__ == "__main__":
    main(sys.argv[1])
