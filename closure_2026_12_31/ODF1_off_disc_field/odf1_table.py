#!/usr/bin/env python3
"""ODF1 tables, convergence (K4), second program (K5), the shape numbers (task 4.3) and the split (task 4.2).

    nice python3 -I -B odf1_table.py        writes ODF1_TABLE_{canonical,alt}.csv, ODF1_LOS_{canonical,alt}.csv, odf1_table.out
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
No pulsar, vertical-force or rotation-curve data are read.
"""
import os, sys, math, csv, hashlib, time, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import odf1_solver as S

T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)

RT = np.arange(4.0, 16.0001, 0.5); ZT = np.round(np.arange(0.0, 3.0001, 0.1), 3)
RG, ZG = np.meshgrid(RT, ZT, indexing="ij")
LS, BS, DS = range(0, 360, 30), (-60, -30, -10, 10, 30, 60), (0.25, 0.5, 1.0, 2.0, 3.0)
def kz_msun_pc2(gz_kms2kpc):                                # (km/s)^2/kpc -> Msun/pc^2 via 2 pi G, G in kpc (km/s)^2/Msun
    return -gz_kms2kpc / (2 * math.pi * S.G) / 1e6


def mu_eps0(x, eps=0.0):
    return x / (1 + x)


def law(gNm, a0, eps=S.EPS):
    return a0 * S.invert_law(gNm / a0, lambda x, e=eps: x / (1 + x) - e * np.minimum(1.0, (x / 0.08) ** 2))


class RMv:
    """form B's round reading (CFG553): Newton of the baryons + a round cloud, M_c(<r) = r v_law^2/G - M_b(<r). Information."""
    def __init__(self, gr, M, FN, a0):
        Mb_shell = 2 * 2 * math.pi * M.sum(1)                # both halves, 2 pi
        self.re = gr.re; self.Mb_edge = np.concatenate([[0.0], np.cumsum(Mb_shell)])
        self.FN, self.a0 = FN, a0
    def Mb(self, r):
        return np.interp(np.log(r), np.log(self.re), self.Mb_edge)     # enclosed baryons (cells wholly inside, interpolated)
    def __call__(self, R, z):
        R, z = np.broadcast_arrays(np.asarray(R, float), np.asarray(z, float)); r = np.hypot(R, z)
        gNR_plane = -self.FN(r, np.zeros_like(r))[0]
        v2 = r * law(gNR_plane, self.a0)
        Mc = r * v2 / S.G - self.Mb(r)
        gc = S.G * Mc / r ** 2
        gR, gz = self.FN(R, z)
        return gR - gc * R / r, gz - gc * z / r


def run_row(gr, rho, foot, M=None, eps_zero=False):
    a0 = S.A0[foot]
    if M is None:
        M = gr.cell_mass(rho)
    sN = S.solve(gr, M); sT = S.solve(gr, M, a0, mu=(mu_eps0 if eps_zero else S.mu_record))
    return M, sN, sT, S.Field(gr, sN["P"]), S.Field(gr, sT["P"])


def cold_mass(gr, M, sT):
    ones = (np.ones_like(gr.Ar), np.ones(gr.nl), np.ones_like(gr.Al))
    tot = gr.flux_div(sT["P"], *ones) / (4 * math.pi * S.G)          # total mass per cell (per 2 pi) that the total field needs
    return tot - M


def main():
    gr = S.SphGrid(1); P("ODF1 tables |", gr.desc())
    rows = S.baryon_rows(); P("baryon rows:", [(l, t) for l, t, _ in rows])
    tables = {f: [] for f in S.FOOT}; los = {f: [] for f in S.FOOT}; summ = {}
    for foot in S.FOOT:
        a0 = S.A0[foot]; a0si = S.A0_SI[foot]
        for lab, tag, rho in rows:
            M, sN, sT, FN, FT = run_row(gr, rho, foot)
            gRN, gzN = FN(RG, ZG); gRT, gzT = FT(RG, ZG)
            gNm = np.hypot(gRN, gzN); ga = law(gNm, a0); gRA, gzA = ga * gRN / gNm, ga * gzN / gNm
            rm = RMv(gr, M, FN, a0); gRR, gzR = rm(RG, ZG)
            # positivity of the cold part (R <= 30, |z| <= 10)
            cm = cold_mass(gr, M, sT); LL = gr.lc[None, :]; Rc = gr.rc[:, None] * np.cos(LL); zc = gr.rc[:, None] * np.sin(LL)
            box = (Rc <= 30) & (zc <= 10); neg = -cm[box & (cm < 0)].sum(); pos = cm[box & (cm > 0)].sum()
            # shape numbers at the Sun
            def at(F, R, z): a, b = F(R, z); return a.item(), b.item()
            out = {}
            for zq in (1.1, 2.0):
                tR, tz = at(FT, S.R0, zq); nR, nz = at(FN, S.R0, zq); rR, rz = at(rm, S.R0, zq)
                out[zq] = dict(s=(tz - nz) / (tR - nR), s_round=(rz - nz) / (rR - nR), share=(tz - nz) / tz,
                               KzT=kz_msun_pc2(tz), KzN=kz_msun_pc2(nz), KzR=kz_msun_pc2(rz))
            # half-height of the cold column at R0 (information): cold density from the cells of the column nearest R0
            iR = np.argmin(np.abs(gr.rc - S.R0))
            summ[foot, lab] = dict(neg_over_pos=neg / pos, it=sT["it"], change=sT["change"], **{f"z{k}": v for k, v in out.items()})
            P(f"{foot:9s} {lab:13s} it {sT['it']:3d} (change {sT['change']:.1e}) | negative/positive cold mass (R<=30, |z|<=10) {neg/pos:.2e}"
              f" | s(1.1) {out[1.1]['s']:.3f} (round reading {out[1.1]['s_round']:.3f}) s(2.0) {out[2.0]['s']:.3f}"
              f" | cold share of g_z: {out[1.1]['share']:.3f} at 1.1, {out[2.0]['share']:.3f} at 2.0"
              f" | K_z/2piG at 1.1: total {out[1.1]['KzT']:.1f}, baryons {out[1.1]['KzN']:.1f}, round reading {out[1.1]['KzR']:.1f} Msun/pc^2")
            for i in range(len(RT)):
                for j in range(len(ZT)):
                    tables[foot].append([foot, lab, f"{RT[i]:.2f}", f"{ZT[j]:.2f}"] + [f"{v * S.ACC:.6e}" for v in (
                        gRT[i, j], gzT[i, j], gRN[i, j], gzN[i, j], gRT[i, j] - gRN[i, j], gzT[i, j] - gzN[i, j], gRA[i, j], gzA[i, j], gRR[i, j], gzR[i, j])])
            class Alg:
                @staticmethod
                def g3(X):
                    R = math.hypot(X[0], X[1]); a, b = FN(R, X[2]); a, b = a.item(), b.item(); m = math.hypot(a, b); g = law(m, a0).item()
                    return np.array([g * a / m * X[0] / R, g * a / m * X[1] / R, g * b / m])
            class Rv:
                @staticmethod
                def g3(X):
                    R = math.hypot(X[0], X[1]); a, b = rm(R, X[2]); a, b = a.item(), b.item()
                    return np.array([a * X[0] / R, a * X[1] / R, b])
            for l in LS:
                for b in BS:
                    for d in DS:
                        lr, br = math.radians(l), math.radians(b); n = np.array([-math.cos(br) * math.cos(lr), math.cos(br) * math.sin(lr), math.sin(br)])
                        X = np.array([S.R0, 0, 0]) + d * n; R, z = math.hypot(X[0], X[1]), X[2]
                        if not (4.0 <= R <= 16.0 and abs(z) <= 3.0):
                            continue
                        aT, aN, aA, aR = (S.a_los(F, l, b, d) for F in (FT, FN, Alg, Rv))
                        los[foot].append([foot, lab, l, b, d, f"{R:.4f}", f"{z:.4f}"] + [f"{v * S.ACC:.6e}" for v in (aT, aN, aT - aN, aA, aR)])
    head = ["footing", "baryon_row", "R_kpc", "z_kpc", "gR_total", "gz_total", "gR_newton_baryons", "gz_newton_baryons",
            "gR_calm_charge", "gz_calm_charge", "gR_algebraic_law", "gz_algebraic_law", "gR_round_reading_RMv", "gz_round_reading_RMv"]
    lhead = ["footing", "baryon_row", "l_deg", "b_deg", "d_kpc", "R_kpc", "z_kpc", "alos_total", "alos_newton_baryons",
             "alos_calm_charge", "alos_algebraic_law", "alos_round_reading_RMv"]
    sha = {}
    for foot in S.FOOT:
        for name, hd, data in ((f"ODF1_TABLE_{foot}.csv", head, tables[foot]), (f"ODF1_LOS_{foot}.csv", lhead, los[foot])):
            with open(os.path.join(HERE, name), "w", newline="") as fh:
                fh.write("# ODF1 frozen table, %s footing (a0 = %.4e m/s^2). Accelerations in m/s^2, g = -grad Phi (g_z < 0 above the plane pulls down); "
                         "alos = [g(X) - g(Sun)] . n, Sun at (8.122, 0, 0) kpc. Information only; kappa = 1/2, 5.41, L* FITTED; never pooled.\n" % (foot, S.A0_SI[foot]))
                w = csv.writer(fh); w.writerow(hd); w.writerows(data)
            sha[name] = hashlib.sha256(open(os.path.join(HERE, name), "rb").read()).hexdigest(); P(name, len(data), "rows, sha256", sha[name])
    # ---------------- K4 convergence (McMillan row)
    P("\nK4 grid convergence, McMillan row (components with magnitude >= 0.05 a0)")
    lab, tag, rho = rows[0]; k4 = True
    base = {}
    for foot in S.FOOT:
        _, _, _, _, FT = run_row(gr, rho, foot); base[foot] = FT(RG, ZG)
    for name, g2, lim in (("twice as fine", S.SphGrid(2), 0.01), ("outer radius doubled", S.SphGrid(1, r_max=8000.0), 0.005)):
        P("  grid:", g2.desc())
        for foot in S.FOOT:
            a0 = S.A0[foot]; _, _, _, _, F2 = run_row(g2, rho, foot); b2 = F2(RG, ZG); worst = 0.0
            for c in (0, 1):
                m = np.abs(base[foot][c]) >= 0.05 * a0
                worst = max(worst, float(np.max(np.abs(b2[c][m] / base[foot][c][m] - 1))))
            ok = worst <= lim; k4 &= ok
            P(f"  {'PASS' if ok else 'FAIL'} K4 {foot}, {name}: max relative change {worst:.2e} (line {lim:g})")
    # ---------------- K5 second program: PSR1's solver
    P("\nK5 second program: PSR1's own solve() on its (R, z) grid, level f = 2, McMillan row")
    pf = S.psr1(); pg = pf.Grid(2); P("  ", pg.desc()); Mc = pg.cell_mass(rho); k5 = True
    RP, ZP = np.meshgrid(np.arange(4.0, 16.01, 2.0), np.array([0.2, 0.5, 1.0, 2.0, 3.0]), indexing="ij")
    for foot in S.FOOT:
        a0 = S.A0[foot]; t = time.time()
        sp = pf.solve(pg, Mc, a0, tol=1e-7)
        from scipy.interpolate import RegularGridInterpolator as I
        gRp = I((pg.Rc, pg.zc), -sp["dPdR"])(np.stack([RP, ZP], -1)) / 1.0
        gzp = I((pg.Rc, pg.zc), -sp["dPdz"])(np.stack([RP, ZP], -1))
        for eps0 in (True, False):
            _, _, _, _, FT = run_row(gr, rho, foot, eps_zero=eps0); gRm, gzm = FT(RP, ZP); worst = 0.0
            for mine, theirs in ((gRm, gRp), (gzm, gzp)):
                m = np.abs(theirs) >= 0.05 * a0; worst = max(worst, float(np.max(np.abs(mine[m] / theirs[m] - 1))))
            if eps0:
                ok = worst <= 0.02; k5 &= ok
                P(f"  {'PASS' if ok else 'FAIL'} K5 {foot}: mine (eps 0) against PSR1's solver: max relative difference {worst:.2e} (line 0.02); PSR1 it {sp['it']}, {time.time()-t:.0f} s")
            else:
                P(f"       information: mine with the frozen eps 0.003 against PSR1's (eps 0): {worst:.2e}")
    # ---------------- eps = 0 beside (information)
    P("\neps = 0 beside, McMillan row, max relative change over the table box (components >= 0.05 a0):")
    for foot in S.FOOT:
        a0 = S.A0[foot]; _, _, _, _, F0 = run_row(gr, rho, foot, eps_zero=True); b0 = F0(RG, ZG); worst = 0.0
        for c in (0, 1):
            m = np.abs(base[foot][c]) >= 0.05 * a0; worst = max(worst, float(np.max(np.abs(b0[c][m] / base[foot][c][m] - 1))))
        P(f"  {foot}: {worst:.2e}")
    # ---------------- spread over rows at the Sun
    P("\nSpread over the five baryon rows (K_z/2piG, Msun/pc^2, total under the action at rest):")
    for foot in S.FOOT:
        for zq in (1.1, 2.0):
            v = [summ[foot, l][f"z{zq}"]["KzT"] for l, _, _ in rows]; r = [summ[foot, l][f"z{zq}"]["KzR"] for l, _, _ in rows]
            P(f"  {foot:9s} z {zq}: action at rest {min(v):.1f} to {max(v):.1f} (McMillan {v[0]:.1f}); round reading RMv {min(r):.1f} to {max(r):.1f}")
    json.dump(dict(summary={f"{a}|{b}": v for (a, b), v in summ.items()}, sha=sha, K4=bool(k4), K5=bool(k5)),
              open(os.path.join(HERE, "odf1_table.json"), "w"), indent=1, default=float)
    P(f"\nK4 {'PASS' if k4 else 'FAIL'}; K5 {'PASS' if k5 else 'FAIL'}; {time.time()-T0:.0f} s")
    open(os.path.join(HERE, "odf1_table.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
