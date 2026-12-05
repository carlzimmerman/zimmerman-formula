#!/usr/bin/env python3
"""FMC3 D5 re-run of twin T2 (q0 c^2, unplanted mean subtracted) and KA5 (RK4 with the main solver's G).
Also tests the cell-average line of criteria section 3 item 7. Reads fmc3.json for C*.
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, math
import numpy as np
import fmc3_lib as L
import fmc3 as M

C2 = 299792.458 ** 2
OUT = []
def fmt(x):
    return '-' if x is None else '%.3f' % x

def P(s):
    print(s, flush=True); OUT.append(s)

J = json.load(open("fmc3.json"))
ISO = {(d["footing"], d["muK"], d["M"]): d for d in J["isolated"]}
P("FMC3 fix run (D5). POST HOC, information only. Adopts nothing.")
# T2
Rc, _ = M.rcell_of(1e10)
cc = L.Case(1e10, "canonical", 0.1, Rcell=Rc); S = cc.select_cell(); sol = cc.solve(S["cstar"], rend=Rc)
q0 = 1e-6
m0 = L.cell_mean_density(cc, sol, 0.0); m1 = L.cell_mean_density(cc, sol, q0 * C2)
target = cc.mu ** 2 * q0 * C2 / (4 * math.pi * L.G)
b2 = abs(m1 - m0) >= 0.5 * target
P(f"T2 (D5) planted q0 = 1e-6 (x c^2): cell mean {m1:.4e} Msun/kpc^3, unplanted {m0:.2e}, |difference| {abs(m1 - m0):.4e} vs mu_K^2 q0 c^2 / K = {target:.4e} -> {'BITES' if b2 else 'DOES NOT BITE'}")
# cell-average line for every placed cell
worst = 0.0; nplaced = 0
for d in J["cells"]:
    if d["sel"]["placed"]:
        nplaced += 1
        worst = max(worst, abs(d["mean_density"]) / d["ref_phantom_density_100k"])
P(f"Cell-average line: largest |cell mean| / mean phantom density inside 100 kpc = {worst:.1e} over {nplaced} placed cells (line 1e-6) -> {'PASS' if worst <= 1e-6 else 'FAIL'}")
# KA5 with matched GM
def rk4(Mb, foot, mu_Mpc, c_off, radii_kpc, nsteps_per_unit=200000):
    kpc = 3.0856775814913673e19
    GM = L.G * Mb * kpc * 1e6
    a0 = L.A0_SI[foot]; k = mu_Mpc / (1000 * kpc)
    rM = math.sqrt(GM / a0); vL2 = math.sqrt(GM * a0); r0 = 0.01 * rM
    def Fcl(r):
        return -math.sqrt(GM + 4 * a0 * r * r) / r + 2 * math.sqrt(a0) * math.asinh(2 * math.sqrt(a0) * r / math.sqrt(GM))
    phi = -((GM / 2) * (1 / r0 - 1 / rM) + (math.sqrt(GM) / 2) * (Fcl(rM) - Fcl(r0))) + c_off * vL2
    F = GM * (1 + k * k * r0 * r0 / 2)
    def f(u, ph, FF):
        r = math.exp(u); y = FF / (r * r); ay = abs(y)
        g = math.copysign(0.5 * (ay + math.sqrt(ay * ay + 4 * a0 * ay)), y) if ay > 0 else 0.0
        return r * g, -k * k * r ** 3 * ph
    u = math.log(r0); out = []; h0 = 1.0 / nsteps_per_unit
    for ut in sorted(math.log(R * kpc) for R in radii_kpc):
        n = max(1, int(math.ceil((ut - u) / h0))); h = (ut - u) / n
        for _ in range(n):
            k1 = f(u, phi, F); k2 = f(u + h / 2, phi + h / 2 * k1[0], F + h / 2 * k1[1])
            k3 = f(u + h / 2, phi + h / 2 * k2[0], F + h / 2 * k2[1]); k4 = f(u + h, phi + h * k3[0], F + h * k3[1])
            phi += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0]); F += h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            u += h
        r = math.exp(u); y = F / (r * r); ay = abs(y)
        out.append(math.copysign(0.5 * (ay + math.sqrt(ay * ay + 4 * a0 * ay)), y) * kpc / 1e6)
    return out
# D6: cell charge totals and shares from Q_clock increments (uniform grid in r, no derivative)
CS = []
P("Cells (D6): Q_clock peak, compensating (negative) charge from increments, shares beyond 0.8 R and inside 0.5 R")
for d in J["cells"]:
    if not d["sel"]["placed"]:
        continue
    c = L.Case(d["M"], d["footing"], d["muK"], Rcell=d["Rcell_kpc"]); s = c.solve(d["sel"]["cstar"], rend=c.Rcell)
    r = np.linspace(c.r0, c.Rcell, 400001)
    q = c.profile(s, r)["Qclock"]
    dq = np.diff(q); rm = 0.5 * (r[1:] + r[:-1])
    neg = np.minimum(dq, 0.0); tot = neg.sum()
    sb = float(neg[rm >= 0.8 * c.Rcell].sum() / tot) if tot < 0 else None
    si = float(neg[rm <= 0.5 * c.Rcell].sum() / tot) if tot < 0 else None
    lab = "NONE" if tot >= 0 else ("AT THE CELL EDGE" if sb >= 0.75 else ("INNER" if si >= 0.5 else "SPREAD"))
    row = dict(footing=d["footing"], muK=d["muK"], M=d["M"], Rcell=c.Rcell, Qpeak_Mb=float(q.max() / c.M),
               r_peak=float(r[np.argmax(q)]), neg_Mb=float(tot / c.M), share_beyond_0p8=sb, share_inside_0p5=si, label=lab,
               Q_end_Mb=float(q[-1] / c.M))
    CS.append(row)
    P(f"  {d['footing']:9s} mu_K {d['muK']:<5} M_b {d['M']:.0e}: R_cell {c.Rcell:.0f} kpc, Q_clock peak {row['Qpeak_Mb']:.1f} M_b at {row['r_peak']:.0f} kpc, end {row['Q_end_Mb']:.1e}; negative increments {row['neg_Mb']:.1f} M_b; beyond 0.8 R {fmt(sb)}, inside 0.5 R {fmt(si)}: {lab}")
ok5 = True; rows = []
for (Mb, f, mu) in [(1e9, "canonical", 0.1), (1e11, "alt", 1.00), (1e12, "canonical", 0.01)]:
    cst = ISO[(f, mu, Mb)]["sel"]["cstar"]
    c = L.Case(Mb, f, mu); sol = c.solve(cst)
    gr = rk4(Mb, f, mu, cst, L.RADII)
    errs = []
    for R, g2 in zip(L.RADII, gr):
        rr = np.geomspace(R / 3, R * 3, 400)
        errs.append(abs(c.profile(sol, np.array([R]))["g"][0] - g2) / np.max(np.abs(c.profile(sol, rr)["g"])))
    ok = max(errs) <= 1e-4; ok5 &= ok
    rows.append(dict(M=Mb, footing=f, muK=mu, errs=errs))
    P(f"KA5 (D5) {Mb:.0e} {f} mu_K {mu}: errors at 0.1..30 Mpc " + " ".join(f"{e:.1e}" for e in errs) + f" (1e-4) -> {'PASS' if ok else 'FAIL'}")
json.dump(dict(T2=dict(m1=m1, m0=m0, target=target, bites=bool(b2)), cell_line=dict(worst=worst, nplaced=nplaced),
               KA5=dict(rows=rows, pass_=bool(ok5)), cells=CS), open("fmc3_fix.json", "w"), indent=1)
open("fmc3_fix.out", "w").write("\n".join(OUT) + "\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.\n")
