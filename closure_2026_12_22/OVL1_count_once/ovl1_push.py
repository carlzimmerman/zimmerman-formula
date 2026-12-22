#!/usr/bin/env python3
"""OVL1 attack D5, steps 1 and 2: push on a disc against its halo in an even outside field.   nice -n 5 python3 -B ovl1_push.py canonical | alt -> ovl1_push_<footing>.out, .json
Solver of ovl1_static.py (its source is executed up to the first control). Median disc of SYN14's list: lg M_b 10.04, exponential, R_d 5.63 kpc, 0.1 R_d thick; counted halo (NWT28), normal concentration, cut at R200.
Outside field along the axis: extra pull u and cold's own pull y, each a plain number at 4 Mpc. Push on a ring = pull on ordinary matter there minus pull on the cold part there = -d eta/dz. Rule written in DEPARTURES.md D3 before this was run. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json
HERE = os.path.dirname(os.path.abspath(__file__)); _s = open(os.path.join(HERE, "ovl1_static.py")).read(); sys.path.insert(0, HERE); import ovl1_s; _a = sys.argv; sys.argv = _a[:1]; exec(compile(_s[:_s.index('f0 = "canonical"')], "ovl1_static.py", "exec"), globals()); sys.argv = _a; OUT, BAD, RES = [], [], {}
def angles(n, first=0.5):                                                       # symmetric about the plane, fine there
    d = np.geomspace(first, 7.0, n); d *= 90 / d.sum(); t = np.concatenate([[0], np.cumsum(d)]); return np.radians(np.concatenate([90 - t[::-1], 90 + t[1:]])).clip(0, math.pi)
MB, RD = 10 ** 10.04, 5.63; M = Mesh(0.06, 4000.0, 118, angles(30)); mid = 30                                      # index of the plane
def newton(m, src, mass):
    """Newton potential of a source given by its mass in each triangle (4 pi G M)"""
    G = [g[:, m.free] for g in m.G]; L = sum(g.T @ ss.diags(m.w) @ g for g in G).tocsc(); s = np.zeros(m.N); np.add.at(s, m.T.ravel(), np.repeat(src / 3, 3)); ph = np.zeros(m.N); ph[m.outer] = -mass / (4 * math.pi) / m.r[-1]; r = -s[m.free] - sum(g.T @ (m.w * (h @ ph)) for g, h in zip(G, m.G)); ph[m.free] = splu(L).solve(r); return ph
class ExpDisc:
    def __init__(s, M_, Rd, h, q): s.A, s.Rd, s.h = q * M_ / (Rd * Rd * 2 * h), Rd, h                              # 4 pi G rho = 4 pi q M/(4 pi Rd^2 h) exp(-R/Rd) exp(-|z|/h)
    def rho4(s, R, z): return s.A * np.exp(-R / s.Rd - np.abs(z) / s.h) * 2 / 1 * 0.5 * 2
def disc(m, q):
    d = ExpDisc(MB, RD, 0.1 * RD, q); w = m.mass(d); w *= 4 * math.pi * q * MB / w.sum(); return newton(m, w, w.sum()), w
class Cut:                                                                      # NFW ended at R200
    def __init__(s, Mc, c, R, q): s.Mc, s.c, s.Rv, s.rs, s.q = Mc, c, R, R / c, q
    def rho4(s, R, z): r = np.sqrt(R * R + z * z); return np.where(r < s.Rv, s.q * s.Mc / mn(s.c) / (r * (r + s.rs) ** 2), 0.0)
    def phi(s, R, z): r = np.sqrt(R * R + z * z); A = s.q * s.Mc / mn(s.c); return np.where(r < s.Rv, -A * np.log1p(r / s.rs) / r + A * np.log1p(s.c) / s.Rv - s.q * s.Mc / s.Rv, -s.q * s.Mc / np.maximum(r, 1e-9))
def rings(m, f_): """slope along z at the plane, at every mesh radius"""; F_ = f_.reshape(m.nr, m.nt); h = m.r * np.cos(m.th[mid - 1]); h2 = m.r * np.cos(m.th[mid + 1]); return (F_[:, mid - 1] - F_[:, mid + 1]) / (h - h2)
f = _a[1]; q = QM[f]; a0 = A0SI[f]; P(f"OVL1 attack D5, {f}: the push on a disc against its own halo. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"); wt = np.exp(-M.r / RD) * M.r ** 2; wt /= wt.sum(); show = (1, 2, 3, 4)
pb, wb = disc(M, q); m2, c, R2 = halo(MB); rr = M.r; r5 = np.sqrt(rr[1:] * rr[:-1]); b = np.diff(pb.reshape(M.nr, M.nt)[:, mid]) / np.diff(rr)
P(f"median disc of SYN14's list: lg M_b 10.04, R_d {RD} kpc; counted halo {m2:.2e} Msun, concentration {c:.1f}, R200 {R2:.0f} kpc. Outside field along the axis: extra pull u, cold's own pull y (m/s2). Push = -d eta/dz in the plane")
def run(k, ue, y_):
    hl = Cut(k * m2 * 5.41 / 6.41, c, R2, q); pc = 0 * pb if k == 0 else hl.phi(M.R, M.z); eY, eE = -y_ / a0 * M.z, -ue / a0 * M.z; Y, E, o = solve(M, pb, pc, bcY=((pb + pc) + eY)[M.outer], bcE=eE[M.outer], eps=(0.3, 0.1, 0.03, 0.01, 3e-3, 1e-3, 3e-4), start=(pb + pc + eY, 0.3 * eE))
    gE, gY = -rings(M, E) * a0, -rings(M, Y) * a0; cc = np.diff(pc.reshape(M.nr, M.nt)[:, mid]) / np.diff(rr); ratio = cc / (law(b) - b); j = (r5 > 2 * RD) & (r5 < R2); g = M.grad(Y + E)[1], M.grad(Y)[1]; wc = M.mass(hl) if k else 0 * wb
    Fb, Fc = -(wb * g[0]).sum(), -(wc * g[1]).sum(); want = (wb.sum() * (ue + y_) + wc.sum() * y_) / a0; return dict(push=[float(np.interp(x * RD, rr, gE)) for x in show], mean=float((wt * gE).sum()), cp=float(ratio[j].max()) if k else 0.0, force=float((Fb + Fc) / want), ab=float(Fb / wb.sum() * a0), ac=float(Fc / wc.sum() * a0) if k else None, steps=o["steps"], prof=[[float(x), float(v)] for x, v in zip(rr / RD, gE) if 0.2 < x < 8])
P("\n== 1. Controls"); r0 = run(0, 5e-13, 0.0); P(f"   no halo: push / u at 1, 2, 3, 4 R_d {' '.join('%.3f' % (v / 5e-13) for v in r0['push'])}; mean {r0['mean'] / 5e-13:.3f}; total force over mass x outside pull {r0['force']:.3f}"); check("law_alone_push_of_order_one", 0.8 < r0["mean"] / 5e-13 < 2 and abs(r0["force"] - 1) < 0.05, "no cold: the whole outside extra pull lands on the disc"); BASE = r0["mean"] / 5e-13; RES["base"] = BASE; RES["rows"] = []
P("\n== 2. Push over outside pull, one kind of outside pull at a time (1e-12 m/s2), against how close the halo comes to locking"); fc = []
for k in (0.25, 0.4, 0.55, 0.7, 0.85, 1.0, 1.1, 1.2, 1.3, 1.6):
    A_, B_ = run(k, 1e-12, 0.0), run(k, 0.0, 1e-12); fc += [A_["force"], B_["force"]]; RES["rows"].append(dict(k=k, cp=A_["cp"], u=A_, y=B_)); P(f"   halo x {k:4.2f}, largest c/p outside 2 R_d {A_['cp']:.3f}: only extra outside: push/u " + " ".join(f"{v / 1e-12:+.3f}" for v in A_["push"]) + f", mean {A_['mean'] / 1e-12:+.3f}; only cold's pull outside: push/y " + " ".join(f"{v / 1e-12:+.3f}" for v in B_["push"]) + f", mean {B_['mean'] / 1e-12:+.3f}; total force {A_['force']:.3f}, {B_['force']:.3f}")
check("total_force", max(abs(x - 1) for x in fc) < 0.05, f"force on disc and halo together = mass x outside pull: worst {max(abs(x - 1) for x in fc):.3f}")
P("\n== 3. Size of the outside pull (counted halo)")
for u_, y_ in ((5e-13, 1.2e-12), (1.8e-12, 1.2e-12), (3e-13, 3e-13), (5e-13, 5e-13)): A_ = run(1.0, u_, y_); P(f"   u {u_:.1e}, y {y_:.1e}: mean push {A_['mean']:.2e} m/s2 = {A_['mean'] / (u_ + y_):.3f} of u + y"); RES.setdefault("mix", []).append([u_, y_, A_["mean"]])
P(f"\nchecks failed: {BAD}"); json.dump(RES, open(os.path.join(HERE, f"ovl1_push_{f}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"ovl1_push_{f}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
