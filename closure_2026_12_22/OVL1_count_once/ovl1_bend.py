#!/usr/bin/env python3
"""OVL1 attack D5, harder version (DEPARTURES.md D5): how far a disc bends in its counted halo when an even outside field pulls, solved in OVL1's own field.   nice -n 5 python3 -W ignore -B ovl1_bend.py canonical | alt [threshold] [quick] -> ovl1_bend_<footing>[_threshold].out, .json
1. Static solution with the outside pull on, disc flat in the middle of its halo (solver of ovl1_static.py, mesh of ovl1_push.py). 2. Second derivative of the field energy there, H. Rings lifted by z(R) = sum_j z_j basis_j(R/R_d) (SYN12's basis): stiffness K = B - S^T H^-1 S, S = Int 4 pi G rho_b basis_j d_z v,
B = - Int 4 pi G d_z rho_b basis_i basis_j d_z(Y + eta). Push on each ring F = pull there less the common fall a. Halo rigid: K z = F. Halo live: 4 pi G rho_c = function of its own potential Y in the falling frame, so H loses kappa = -(4 pi G rho_c)'/Y' on the diagonal of Y; a follows from the sum of all forces.
3. SYN14's edge-on projection and matched filter (credit) turn the ring heights into w1. Control: with SYN14's own theory (cold falls the Newtonian way, the law reads baryons alone) this program must return SYN14's bend() for the same disc and halo.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, json, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); _t = open(os.path.join(HERE, "ovl1_push.py")).read(); _b = sys.argv; _s = _t[:_t.index("f = _a[1]; q = QM[f]")]; sys.argv = _b; exec(compile(_s, os.path.join(HERE, "ovl1_push.py"), "exec"), globals()); sys.argv = _b; OUT, BAD, RES = [], [], {}
S14 = os.path.abspath(os.path.join(HERE, "..", "..", "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN14_real_discs")); sys.path[:0] = [S14, os.path.join(os.path.dirname(S14), "SYN12_unequal_fall_warps")]; sys.dont_write_bytecode = True
f = _b[1]; q = QM[f]; a0 = A0SI[f]; QUICK = "quick" in _b
with contextlib.redirect_stdout(io.StringIO()):
    _p = open(os.path.join(S14, "syn14_bend.py")).read(); B_ = {"__name__": "x", "__file__": os.path.join(S14, "syn14_bend.py"), "open": lambda *a, **k: io.StringIO()}; exec(compile(_p[:_p.index('if __name__ == "__main__":')], "syn14_bend.py", "exec"), B_)          # its .out stays untouched
sd, WV, gnfw, NB = B_["sd"], B_["WV"], B_["gnfw"], B_["NB"]; HZ = sd.HZ
P(f"OVL1 attack D5, harder version, {f}: bend of a disc in its counted halo, in the theory's own field{f'; threshold s = {S:.5f} a0' if S else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
class Sheet:                                                                    # SYN12's disc: exp(-R) sech^2(z / 0.2), lengths in R_d
    def __init__(s, M_, Rd, q): s.A, s.Rd = 4 * math.pi * q * M_ / (2 * math.pi * Rd ** 3 * 2 * HZ), Rd
    def rho4(s, R, z): return s.A * np.exp(-R / s.Rd) / np.cosh(np.clip(z / s.Rd / HZ, -300, 300)) ** 2
    def dz(s, R, z): return -2 / (HZ * s.Rd) * np.tanh(z / s.Rd / HZ) * s.rho4(R, z)
class Tab:                                                                      # cold cloud given by SYN14's gnfw table
    prof = staticmethod(lambda M_, R2, rs, g: gnfw(M_, R2, rs, g))
    def __init__(s, M_, R2, rs, g, q): s.r, s.Mc, s.rho = s.prof(M_, R2, rs, g); s.q = q; l = np.diff(s.r); g_ = q * s.Mc / s.r ** 2; s.ph = -(np.concatenate([np.cumsum((0.5 * (g_[1:] + g_[:-1]) * l)[::-1])[::-1], [0]]) + q * s.Mc[-1] / s.r[-1]); s.M = s.Mc[-1]
    def phi(s, R, z): r = np.sqrt(R * R + z * z); return np.where(r > s.r[-1], -s.q * s.M / np.maximum(r, 1e-9), np.interp(np.log(np.maximum(r, 1e-3)), np.log(s.r), s.ph))
    def rho4(s, R, z): r = np.sqrt(R * R + z * z); return 4 * math.pi * s.q * np.interp(np.log(np.maximum(r, 1e-3)), np.log(s.r), s.rho)
def counted(M_, R2, rs, g):
    """the counted halo: inner slope g, (r/rs)^-g (1 + r/rs)^(g-3) up to R200 (g = 1 is NFW), mass M_ inside R200, soft end just beyond it. SYN14's gnfw ends more slowly and starts earlier, which packs 15 per cent more into the disc"""
    r = np.geomspace(1e-3, 30 * R2, 1500); x = r / rs; rho = x ** -g * (1 + x) ** (g - 3) * np.where(r > R2, np.exp(-((r - R2) / (0.25 * R2)) ** 2), 1.0); l = math.log(r[1] / r[0]); f = rho * r ** 3; m = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1])) * l]) + f[0] / (3 - g); k = M_ / np.interp(R2, r, m); return r, m * k, rho * k / (4 * np.pi)
class Counted(Tab): prof = staticmethod(counted)
flip = lambda v: v.reshape(M.nr, M.nt)[:, ::-1].ravel(); odd = lambda v: 0.5 * (v - flip(v))
tri = lambda fn: [fn(M.x @ np.array(l), M.y @ np.array(l)) * 2 * math.pi * (M.x @ np.array(l)) * M.area / 3 for l in ((2 / 3, 1 / 6, 1 / 6), (1 / 6, 2 / 3, 1 / 6), (1 / 6, 1 / 6, 2 / 3))]; PTS = [(M.x @ np.array(l), M.y @ np.array(l)) for l in ((2 / 3, 1 / 6, 1 / 6), (1 / 6, 2 / 3, 1 / 6), (1 / 6, 1 / 6, 2 / 3))]
GZ = M.G[1]; NN = M.N; rad = np.sqrt(M.R ** 2 + M.z ** 2)
FR = M.free; NF = len(FR); GF = [g[:, FR] for g in M.G]; WVOL = M.w; LAP = sum(g.T @ ss.diags(WVOL) @ g for g in GF).tocsc(); LLU = splu(LAP); VOL = np.zeros(NN); np.add.at(VOL, M.T.ravel(), np.repeat(WVOL / 3, 3))
def full(v, bc=None): o = np.zeros(NN); o[FR] = v; o[M.outer] = 0 if bc is None else bc[M.outer]; return o
def poisson(flux, bc):
    """v with Int grad v . grad test = Int flux . grad test, v = bc on the outer sphere"""
    h = M.grad(full(np.zeros(NF), bc)); return full(LLU.solve(sum(g.T @ (WVOL * (x - y)) for g, x, y in zip(GF, flux, h))), bc)
class OVL1:
    """the count-once energy: H is the exact second derivative at the solution"""
    def __init__(s, pb, pc, ue, y_, eps=(0.3, 0.1, 0.03, 0.01, 3e-3, 1e-3, 3e-4)):
        eY, eE = -y_ / a0 * M.z, -ue / a0 * M.z; s.Y, s.E, o = solve(M, pb, pc, bcY=((pb + pc) + eY)[M.outer], bcE=eE[M.outer], eps=eps, start=(pb + pc + eY, 0.3 * eE))
        if o["dec"] > 1e-9: s.Y, s.E, o = solve(M, pb, pc, bcY=((pb + pc) + eY)[M.outer], bcE=eE[M.outer], eps=(1.0, 0.6, 0.3, 0.17, 0.1, 0.05, 0.03, 0.017, 0.01, 5e-3, 3e-3, 1.7e-3, 1e-3, 5e-4, eps[-1]), start=(pb + pc + eY, 0.3 * eE))
        s.dec = o["dec"]; _, _, _, (A, Bm, C_) = terms(M.grad(s.Y), M.grad(s.E), eps[-1]); bl = lambda H_: sum(GF[i].T @ ss.diags(WVOL * H_[i, j]) @ GF[j] for i in (0, 1) for j in (0, 1)); s.H = ss.bmat([[bl(A) + 1e-12 * LAP, bl(Bm)], [bl(Bm).T, bl(C_) + 1e-9 * LAP]], format="csc")
    def respond(s, SY, SE, kd=None):
        H = s.H if kd is None else (s.H - ss.diags(np.concatenate([kd[FR], np.zeros(NF)]))).tocsc(); x = splu(H).solve(np.vstack([SY, SE])); return x[:NF], x[NF:]
class SYN14:
    """SYN14's theory, for the control: cold and baryons share Newton's pull of everything; the baryons' extra pull is the curl-free part of W(|g|) g, g = Newton's pull of the baryons"""
    def __init__(s, pb, pc, ue, y_):
        e = ue / a0; e = e * e / (1 - e); eY = -y_ / a0 * M.z; s.Y = pb + pc + eY; s.g = M.grad(pb - e * M.z); n = np.sqrt((s.g ** 2).sum(0) + 1e-20); s.W = np.sqrt(0.25 + 1 / n) - 0.5; s.dW = -1 / (2 * n * n * np.sqrt(0.25 + 1 / n)); s.n = n; s.E = poisson(s.W * s.g, -ue / a0 * M.z)
    def respond(s, SY, SE, kd=None):
        lu = LLU if kd is None else splu((LAP - ss.diags(kd[FR])).tocsc()); dY = lu.solve(SY); d = LLU.solve(SE); dg = [g @ d for g in GF]; pr = (s.g[0][:, None] * dg[0] + s.g[1][:, None] * dg[1]) * (s.dW / s.n)[:, None]; return dY, LLU.solve(sum(GF[i].T @ (WVOL[:, None] * (s.W[:, None] * dg[i] + pr * s.g[i][:, None])) for i in (0, 1)))
def bend_of(Mb_, Rd, hl, ue, y_, theory=OVL1):
    """outside extra pull ue and cold pull y_ in m/s2. Returns w1 (rigid, live), mean push, and checks"""
    ds = Sheet(Mb_, Rd, q); w = M.mass(ds); s_ = 4 * math.pi * q * Mb_ / w.sum(); w = w * s_; pb = newton(M, w, w.sum()); pc = hl.phi(M.R, M.z); T_ = theory(pb, pc, ue, y_); Y, E = T_.Y, T_.E
    bs = [sd.basis(R_ / Rd) for R_, _ in PTS]; pt = tri(ds.rho4); mj = s_ * sum(b * p[None] for b, p in zip(bs, pt)); S = (GZ.T @ mj.T); Sf = S[FR]; dzr = [s_ * v for v in tri(ds.dz)]; dP = 0.5 * (GZ @ (Y + E + flip(Y + E))); BB = -sum(np.einsum("ik,jk,k->ij", b, b, p * dP) for b, p in zip(bs, dzr)); Mi = mj.sum(1)
    mh = M.mass(hl); Sh = (GZ.T @ mh)[FR]; dY, dE = T_.respond(np.column_stack([Sf, Sh]), np.column_stack([Sf, 0 * Sh])); X = Sf.T @ (dY + dE); K = BB - X[:, :NB]; Kh = -X[:, NB]; res = K.sum(1) + Kh; push = -(S.T @ odd(Y + E)); Fc = -((GZ.T @ mh) @ odd(Y)); atot = (push.sum() + Fc) / (Mi.sum() + mh.sum()); want = y_ / a0 + ue / a0 * Mi.sum() / (Mi.sum() + mh.sum())
    lay = -(S.T @ odd(E)); K0 = 0.5 * (K + K.T) - np.diag(res); zr = np.linalg.solve(K0, push - atot * Mi)
    # live halo: 4 pi G rho_c a function of its own potential, in the falling frame
    rm = M.r; Yr = (0.5 * (Y + flip(Y))).reshape(M.nr, M.nt); sw = np.sin(M.th) * np.gradient(M.th); Y0 = (Yr * sw).sum(1) / sw.sum(); rh = hl.rho4(rm, 0 * rm); kap = np.maximum(-np.gradient(rh, np.log(rm)) / np.maximum(np.gradient(Y0, np.log(rm)), 1e-12), 0); kd = np.repeat(kap, M.nt) * VOL; kd[rad > hl.r[-1]] = 0
    zz = np.zeros(NF); dY, dE = T_.respond(np.column_stack([Sf, (kd * odd(Y))[FR], (kd * M.z)[FR]]), np.column_stack([Sf, zz, zz]), kd); X = Sf.T @ (dY + dE); KL = BB - X[:, :NB]; FY = push - X[:, NB]; Fa = -Mi - X[:, NB + 1]; aL = -FY.sum() / Fa.sum(); rl = KL.sum(1); KL = 0.5 * (KL + KL.T) - np.diag(rl); zl = np.linalg.pinv(KL, rcond=1e-8) @ (FY + aL * Fa)
    k_ = np.abs(np.diag(K0)).max(); return dict(dec=float(getattr(T_, 'dec', 0.0)), rigid=float(WV @ zr) / Rd, live=float(WV @ zl) / Rd, off=float((Mi * zr).sum() / Mi.sum()), push=float(lay.sum() / Mi.sum() * a0), ring=(lay / Mi / lay.sum() * Mi.sum()).tolist(), a_over_want=float(atot / want), aL_over_want=float(aL / want), shift=float(np.abs(res).max() / k_), shiftL=float(np.abs(rl).max() / k_), hold=float(-(Kh.sum()) / Mi.sum()), zr=(zr / Rd).tolist(), zl=((zl - zl[-4]) / Rd).tolist())
def cp(hl, Mb_, Rd, R2): x = np.geomspace(2 * Rd, R2, 200); b = q * Mb_ * (1 - (1 + x / Rd) * np.exp(-x / Rd)) / x ** 2; c_ = q * np.interp(x, hl.r, hl.Mc) / x ** 2; return float((c_ / (law(b) - b)).max())
KM = (GN * MS / KPC ** 2)
def ref(Mb_, Rd, Mh, R2, rs, g, mode): return B_["bend"](KM * Mb_ / Rd ** 2 / a0, Mb_, Rd, Mh, R2, rs, g, mode)[0]
if __name__ == "__main__":
    import time; t0 = time.time(); m2, c, R2 = halo(MB); mp = np.median(B_["M200"] / B_["Mb"]) * MB; Rp = float((3 * mp / (800 * math.pi * RHOC)) ** (1 / 3)); cn = float(np.median(B_["con"])); RES["ref"], RES["rows"] = {}, []; ONE = 1e-12
    P(f"median disc: lg M_b 10.04, R_d {RD} kpc; counted halo {m2:.2e} Msun, concentration {c:.1f}, R200 {R2:.0f} kpc; the disc paper's halo {mp:.2e}, concentration {cn:.1f}, R200 {Rp:.0f} kpc. All bends w1 per 1e-12 m/s2")
    P("\n== 1. Control: SYN14's theory in this program against SYN14's own model, per unit mean push on the disc (its halo)"); worst = 0
    for g in (0.5, 1.0):
        hl = Tab(mp, Rp, Rp / cn, g, q); s = bend_of(MB, RD, hl, 1.0 * ONE, 0.0, SYN14); a = [s[m] / s["push"] * ONE for m in ("rigid", "live")]; b = [ref(MB, RD, mp, Rp, Rp / cn, g, m) * ONE for m in ("rigid", "live")]; RES["ref"][str(g)] = b; worst = max(worst, abs(a[0] / b[0] - 1), abs(a[1] / b[1] - 1))
        P(f"   slope {g}: rigid {a[0]:.3e} (SYN14 {b[0]:.3e}, ratio {a[0] / b[0]:.3f}); live {a[1]:.3e} ({b[1]:.3e}, {a[1] / b[1]:.3f}); push on the disc over outside pull {s['push'] / ONE:.3f}; common fall over M_b share: rigid {s['a_over_want']:.3f}, live {s['aL_over_want']:.3f}; force left when disc and halo shift together {s['shift']:.1e}, {s['shiftL']:.1e} of the stiffness   [{time.time() - t0:.0f} s]")
    check("returns_SYN14", worst < 0.20, f"largest difference {100 * worst:.0f} per cent")
    P("\n== 2. OVL1: bend per 1e-12 of outside pull, over SYN14's bend per 1e-12 of push on the same disc"); ks = (1.0,) if QUICK else (0.4, 0.6, 0.8, 0.9, 1.0, 1.1, 1.2, 1.35, 1.6); fa, fl, dc = [], [], []
    for g in (0.5, 1.0):
        for k in ks:
            hl = Counted(k * m2 * 5.41 / 6.41, R2, R2 / c, g, q); row = dict(g=g, k=k, cp=cp(hl, MB, RD, R2))
            for nm, (ue, y_) in (("u", (ONE, 0.0)), ("y", (0.0, ONE))): s = bend_of(MB, RD, hl, ue, y_); row[nm] = s; row["R" + nm] = [s[m] / b for m, b in zip(("rigid", "live"), RES["ref"][str(g)])]; fa.append(s["a_over_want"]); fl.append(s["aL_over_want"]); dc.append(s["dec"])
            RES["rows"].append(row); a, b = row["u"], row["y"]
            P(f"   slope {g}, halo x {k:4.2f}, largest c/p {row['cp']:.3f}: extra pull outside: push {a['push'] / ONE:+.3f}, bend over SYN14's rigid {row['Ru'][0]:+.3f}, live {row['Ru'][1]:+.3f} | cold's pull outside: push {b['push'] / ONE:+.3f}, rigid {row['Ry'][0]:+.3f}, live {row['Ry'][1]:+.3f}; offset {b['off'] * 1e3:.0f} pc | fall {a['a_over_want']:.3f} {a['aL_over_want']:.3f} {b['a_over_want']:.3f} {b['aL_over_want']:.3f}; shift {max(a['shift'], b['shift']):.0e} {max(a['shiftL'], b['shiftL']):.0e}; halo's hold {b['hold']:.4f} a0/kpc   [{time.time() - t0:.0f} s]")
    if not QUICK:
        P("\n== 3. Do other discs follow the median disc's table at the same c / p? (counted halo; ratio to the table)"); lm = np.log10(B_["Mb"]); RES["sizes"] = []
        for a, b in ((5, 25), (75, 95)):
            j = (lm > np.percentile(lm, a)) & (lm < np.percentile(lm, b)); Mb_, Rd = float(10 ** np.median(lm[j])), float(np.median(B_["Rd"][j])); m_, c_, R_ = halo(Mb_); mp_ = mp / MB * Mb_; Rp_ = Rp * (Mb_ / MB) ** (1 / 3)
            for g in (0.5, 1.0):
                hl = Counted(m_ * 5.41 / 6.41, R_, R_ / c_, g, q); x = cp(hl, Mb_, Rd, R_); s = bend_of(Mb_, Rd, hl, 0.0, ONE); r_ = [s[m] / (ref(Mb_, Rd, mp_, Rp_, Rp_ / cn, g, m) * ONE) for m in ("rigid", "live")]; T_ = [q_ for q_ in RES["rows"] if q_["g"] == g]; t_ = [float(np.interp(x, [q_["cp"] for q_ in T_], [q_["Ry"][i] for q_ in T_])) for i in (0, 1)]; RES["sizes"].append([Mb_, Rd, g, x, r_, t_])
                P(f"   lg M_b {math.log10(Mb_):.2f}, R_d {Rd:.2f} kpc, halo {m_:.2e}, slope {g}: c/p {x:.3f}; cold's pull outside: bend over SYN14's rigid {r_[0]:+.3f} (table {t_[0]:+.3f}), live {r_[1]:+.3f} ({t_[1]:+.3f})   [{time.time() - t0:.0f} s]")
    check("common_fall", max(abs(v - 1) for v in fa) < 0.02 and max(abs(v - 1) for v in fl) < 0.10, f"common fall from the forces against the outside pull: worst {max(abs(v - 1) for v in fa):.3f} with a rigid halo, {max(abs(v - 1) for v in fl):.3f} with a live one"); check("solved", max(dc) < 1e-7, f"worst remaining step of the static solver {max(dc):.0e} of the energy")
    P(f"\nchecks failed: {BAD}   [{time.time() - t0:.0f} s]"); t = TAG + ("_quick" if QUICK else ""); json.dump(RES, open(os.path.join(HERE, f"ovl1_bend_{f}{t}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"ovl1_bend_{f}{t}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
