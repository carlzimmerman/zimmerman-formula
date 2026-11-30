"""SSG1 spherical part: QX17C's weak-mode discretisation rewritten with a general stiffness F' (lin = QX17C, raw, blend).
KA1 (lone Sun vs QX17C), the lone Sun under the adopted blend (recorded), lone-star phantom profiles, and MT1 (linear
superposition of lone-star fields over the stars of S and D). Criteria FROZEN_CRITERIA.md (b257d549f9).
kappa = 1/2 FITTED; footings never pooled; not theory closed. Adopts nothing.
Usage: nice -n 10 python3 -I -B ssg1_sph.py"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ssg1_common import *                      # noqa
import time
from scipy.linalg import solve_banded

T0 = time.time()
OUT, RES = [], {}
def P(s=""): print(s, flush=True); OUT.append(s)

R_SUN = 6.957e8
def fW(q): return q / (1 - q)
def fWp(q): return 1 / (1 - q) ** 2


def grid(Sh, s_out, npd):                      # QX17C's grid
    s1 = min(1e-3 * Sh, 1e-3)
    g = np.geomspace(s1, s_out, int(npd * np.log10(s_out / s1)) + 1)
    w = 2e-3 * Sh; lo, hi = Sh - 15 * w, Sh + 15 * w
    cl = np.linspace(lo, hi, int(npd * 1.2))
    g = g[(g < lo - (cl[1] - cl[0])) | (g > hi + (cl[1] - cl[0]))]
    return np.concatenate([[0.0], np.sort(np.concatenate([g, cl]))])


class Sph:
    def __init__(self, Mkg, R, a0, Lpc, s_out_pc, npd, mode):
        self.a0, self.L, self.mode = a0, Lpc * PC, mode
        self.Zb = Zb_of(a0, Lpc)
        self.ystar = G_SI * Mkg / (self.L ** 2 * a0); self.Sh = R / self.L
        s = grid(self.Sh, s_out_pc / Lpc, npd); self.s = s
        self.h = np.diff(s); self.sm2 = (s[:-1] ** 2 + s[:-1] * s[1:] + s[1:] ** 2) / 3
        self.smid = (s[:-1] + s[1:]) / 2; self.Hn = (s[2:] - s[:-2]) / 2
        Hf = lambda x: 0.5 * (1 - np.tanh((x - self.Sh) / (2e-3 * self.Sh)))
        dMb = self.sm2 * self.h * Hf(self.smid)
        Mb = np.concatenate([[0.0], np.cumsum(dMb)]); Mb /= Mb[-1]
        sp_ = np.where(s > 0, s, 1.0)
        self.gN = np.where(s > 0, self.ystar * Mb / sp_ ** 2, 0.0)

    def residual(self, Y):
        Zm = np.diff(self.s ** 2 * Y) / (self.h * self.sm2)
        Fm = Fp(Zm, self.mode, self.Zb)
        G = self.gN + Y
        lhs = (Fm[1:] - Fm[:-1]) / self.Hn
        rhs = 2 * (fW(Y[1:-1]) - G[1:-1])
        R = lhs - rhs
        sc = (np.abs(Fm[1:]) + np.abs(Fm[:-1])) / self.Hn + 2 * np.abs(fW(Y[1:-1])) + 2 * np.abs(G[1:-1]) + 1e-300
        YS1, YSN = lawS_y(self.gN[-2]), lawS_y(self.gN[-1])
        k = np.sqrt(2 * (1 / (1 - (YS1 + YSN) / 2) ** 2 - 1)); x = k * self.smid[-1]
        kap = k * (-1 - (x + 2) / (x * (x + 1))); hN = self.h[-1]
        dN, d1 = Y[-1] - YSN, Y[-2] - YS1
        if self.mode == "blend" and Zm[-1] < 0.5 * self.Zb:      # screening off at the edge: the row is the law itself
            Rb = dN; sb = abs(Y[-1]) + abs(YSN) + 1e-300; kap = None
        else:
            Rb = (dN - d1) / hN - kap * (dN + d1) / 2
            ab_ = abs(Y[-1]) + abs(YSN) + abs(Y[-2]) + abs(YS1); sb = ab_ / hN + abs(kap) * ab_ / 2 + 1e-300
        return np.concatenate([R, [Rb]]), np.concatenate([sc, [sb]]), (kap, hN, Zm)

    def jac(self, Y, kap, hN, Zm):
        s, h, sm2, Hn = self.s, self.h, self.sm2, self.Hn
        n = s.size - 1
        up = np.zeros(n); dg = np.zeros(n); lo = np.zeros(n)
        i = np.arange(1, s.size - 1)
        Fq = Fpp(Zm, self.mode, self.Zb)
        fp_, fm_ = Fq[i], Fq[i - 1]
        cp = fp_ * s[i] ** 2 / (h[i] * sm2[i]) / Hn
        cm = fm_ * s[i] ** 2 / (h[i - 1] * sm2[i - 1]) / Hn
        dg[:-1] = -cp - cm - 2 * (fWp(Y[i]) - 1)
        up[:-1] = fp_ * s[i + 1] ** 2 / (h[i] * sm2[i]) / Hn
        lo[:-1] = fm_ * s[i - 1] ** 2 / (h[i - 1] * sm2[i - 1]) / Hn
        if kap is None: dg[-1] = 1.0; lo[-1] = 0.0
        else: dg[-1] = 1 / hN - kap / 2; lo[-1] = -1 / hN - kap / 2
        ab = np.zeros((3, n)); ab[0, 1:] = up[:-1]; ab[1] = dg; ab[2, :-1] = lo[1:]
        return ab

    def solve(self, Y=None, maxit=300):
        s = self.s
        if Y is None:
            YS = lawS_y(np.maximum(self.gN, 1e-300)); Yh = self.ystar * np.minimum(s / self.Sh, 1.0)
            Y = 1 / (1 / np.maximum(YS, 1e-300) + 1 / np.maximum(Yh, 1e-300)); Y[0] = 0.0; Y = np.minimum(Y, 0.999)
        for it in range(maxit):
            R, sc, (kap, hN, Zm) = self.residual(Y)
            err = float(np.max(np.abs(R) / sc))
            if err <= 1e-10: break
            d = solve_banded((1, 1), self.jac(Y, kap, hN, Zm), -R)
            lam = 1.0
            for _ in range(50):
                Yn = Y.copy(); Yn[1:] += lam * d
                if np.all(Yn[1:] < 1) and np.all(np.isfinite(Yn)):
                    en = float(np.max(np.abs(self.residual(Yn)[0]) / self.residual(Yn)[1]))
                    if np.isfinite(en) and (en < err or lam < 1e-4): break
                lam /= 2
            Y = Yn
        R, sc, (_, _, Zm) = self.residual(Y)
        self.err = float(np.max(np.abs(R) / sc)); self.iters = it; self.Y = Y; self.Zm = Zm
        return Y

    def Yat(self, sq):
        return np.exp(np.interp(np.log(sq), np.log(self.s[1:]), np.log(np.maximum(self.Y[1:], 1e-300))))

    def ratio(self, sq):
        gN = self.ystar / np.asarray(sq) ** 2
        return (gN + self.Yat(sq)) / (gN + lawS_y(gN))


FAR = np.array([1, 3, 10, 30, 100, 1000.0])
QX = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX17C_fd_spherical_solver", "qx17c.json")))

P("SSG1 spherical part (criteria b257d549f9); kappa = 1/2 FITTED; footings never pooled; not theory closed")
RES["KA1"], RES["lone_sun_blend"], RES["profiles"] = {}, {}, {}
for foot, (a0, Lpc) in FOOT.items():
    P(f"\n== [{foot}] a0 {a0:.5g}, L* {Lpc} pc, b = rho_DE {rho_DE(a0):.4e} kg/m^3, Z_b {Zb_of(a0, Lpc):.4e}")
    qx = np.array(QX[foot]["base"]["sun_g_over_gS_1_3_10_30_100_1000_Lstar"])
    rows = {}
    for mode in ("lin", "raw", "blend"):
        for npd in (500, 1000):
            S = Sph(MSUN, R_SUN, a0, Lpc, 1e5, npd, mode); S.solve()
            rows[(mode, npd)] = dict(ratio=S.ratio(FAR).tolist(), err=S.err, iters=S.iters,
                                     minZ=float(S.Zm.min()), Zm_over_Zb_at=dict(
                                         zip([str(x) for x in FAR], np.interp(FAR, S.smid, S.Zm / S.Zb).tolist())))
        P(f"  mode {mode:5s} g/g_lawS at {FAR.tolist()} L*: " + " ".join(f"{v:.4f}" for v in rows[(mode, 500)]["ratio"])
          + f"   (grid x2: " + " ".join(f"{v:.4f}" for v in rows[(mode, 1000)]["ratio"]) + f"); Newton err {rows[(mode, 500)]['err']:.1e}"
          + f"; min Z {rows[(mode, 500)]['minZ']:.2e}")
    P("  QX17C recorded:                              " + " ".join(f"{v:.4f}" for v in qx))
    lin = np.array(rows[("lin", 500)]["ratio"])
    ok1 = abs(lin[-1] - qx[-1]) <= 0.01 and np.max(np.abs(lin / qx - 1)) <= 0.02 and rows[("lin", 500)]["err"] <= 1e-9
    RES["KA1"][foot] = dict(qx17c=qx.tolist(), lin=lin.tolist(), raw=rows[("raw", 500)]["ratio"],
                            max_rel=float(np.max(np.abs(lin / qx - 1))), at1000=float(lin[-1]), PASS=bool(ok1))
    P(f"  KA1 {'PASS' if ok1 else 'FAIL'}: at 1e3 L* {lin[-1]:.4f} vs QX17C {qx[-1]:.4f}; max rel over the table "
      f"{np.max(np.abs(lin / qx - 1)):.2e} (lines 0.01, 2 %)")
    bl = rows[("blend", 500)]; bl2 = rows[("blend", 1000)]
    RES["lone_sun_blend"][foot] = dict(ratio=bl["ratio"], ratio_grid_x2=bl2["ratio"], err=bl["err"],
                                       Zm_over_Zb=bl["Zm_over_Zb_at"], recorded_not_gated=True)
    # where does the lone Sun's Pi fall below b (raw solution)?
    S = Sph(MSUN, R_SUN, a0, Lpc, 1e5, 500, "raw"); S.solve()
    cross = S.smid[np.argmax(S.Zm < S.Zb)] if np.any(S.Zm < S.Zb) else float("nan")
    RES["lone_sun_blend"][foot]["s_where_Pi_eq_b_raw_solution"] = float(cross)
    P(f"  lone Sun, raw solution: Pi falls to b at s = {cross:.1f} L* = {cross * Lpc / 1e3:.2f} kpc")
    # lone-star phantom profiles for MT1 (0.5 and 1 Msun; raw and blend), out to 2e5 pc
    for mstar in (0.5, 1.0):
        for mode in ("raw", "blend"):
            S = Sph(mstar * MSUN, R_SUN * mstar ** 0.8, a0, Lpc, 2e5, 500, mode); S.solve()
            RES["profiles"][f"{foot}|{mstar}|{mode}"] = dict(s=S.s[1:].tolist(), Y=S.Y[1:].tolist(),
                                                             ystar=S.ystar, err=S.err)
P(f"\nspherical solves done, {time.time() - T0:.1f} s")


# ------------------------------------------------------------------ MT1: linear superposition of lone-star phantoms
def Y1_phys(prof, a0, Lpc, d_m):
    """lone-star phantom field (m/s^2) at distance d (m); beyond the grid the law's tail Y_S."""
    s = np.array(prof["s"]); Y = np.array(prof["Y"]); sq = d_m / (Lpc * PC)
    inside = sq <= s[-1]
    y = np.where(inside, np.exp(np.interp(np.log(np.clip(sq, s[0], s[-1])), np.log(s), np.log(np.maximum(Y, 1e-300)))),
                 lawS_y(prof["ystar"] / np.maximum(sq, 1e-30) ** 2))
    return a0 * y


def mt1_sphere(prof, a0, Lpc, mstar, r):
    """S: sum of lone-star radial phantom fields over a Hernquist sphere, at radius r (kpc)."""
    rp = np.geomspace(1e-3, 300, 1500)                         # kpc, shells
    dM = np.diff(menc("S", rp)); rc = np.sqrt(rp[:-1] * rp[1:])
    mu, wmu = np.polynomial.legendre.leggauss(400)
    tot = 0.0
    for dm, rr in zip(dM, rc):
        d = np.sqrt(r ** 2 + rr ** 2 - 2 * r * rr * mu)            # kpc
        proj = (r - rr * mu) / np.maximum(d, 1e-12)
        tot += dm / mstar * 0.5 * np.sum(wmu * Y1_phys(prof, a0, Lpc, d * KPC) * proj)
    return tot


def mt1_disc(prof, a0, Lpc, mstar, r):
    Rp = np.geomspace(1e-3, 60, 600); dM = np.diff(menc("D", Rp)); Rc = np.sqrt(Rp[:-1] * Rp[1:])
    ph = np.linspace(0, 2 * np.pi, 721)[:-1] + np.pi / 720
    tot = 0.0
    for dm, rr in zip(dM, Rc):
        dx, dy = r - rr * np.cos(ph), -rr * np.sin(ph); d = np.sqrt(dx ** 2 + dy ** 2)
        tot += dm / mstar * np.mean(Y1_phys(prof, a0, Lpc, d * KPC) * dx / np.maximum(d, 1e-12))
    return tot


RES["MT1"] = {}
for foot, (a0, Lpc) in FOOT.items():
    for mode in ("raw", "blend"):
        prof = RES["profiles"][f"{foot}|0.5|{mode}"]
        for syst, fn in (("S", mt1_sphere), ("D", mt1_disc)):
            vals = []
            for r in RADII:
                gN = gN_SI(syst, r); Ysum = fn(prof, a0, Lpc, 0.5, r)
                vals.append(float((gN + Ysum) / (a0 * G_law(gN / a0))))
            bites = all(abs(v - 1) > 0.10 for v in vals)
            RES["MT1"][f"{foot}|{mode}|{syst}"] = dict(ratio=vals, bites=bool(bites))
            P(f"  MT1 [{foot}] lone-star stiffness {mode:5s} system {syst}: linear-sum / law at {RADII} kpc = "
              + " ".join(f"{v:.4g}" for v in vals) + f"  -> {'BITES' if bites else 'DOES NOT BITE'}")
for k in list(RES["profiles"]):                   # keep the profiles light in the json
    p = RES["profiles"][k]; idx = np.unique(np.linspace(0, len(p["s"]) - 1, 400).astype(int))
    p["s"] = [p["s"][i] for i in idx]; p["Y"] = [p["Y"][i] for i in idx]
RES["seconds"] = round(time.time() - T0, 1)
json.dump(RES, open(os.path.join(HERE, "ssg1_sph.json"), "w"), indent=1)
open(os.path.join(HERE, "ssg1_sph.out"), "w").write("\n".join(OUT) + "\n")
P(f"EXIT 0 ({RES['seconds']} s)")
