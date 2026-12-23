#!/usr/bin/env python3
"""SLQ1, light's power against Newton's web with full lumps: a count of lumps (criteria section 5) and the own-web solve (section 4).
    nice -n 10 python3 -W ignore -B slq1_count.py [MUTATE]   -> slq1_count.json (ln R on z x k), .out        (slq1_ax.py first)
Lumps, counts, masses, linear and HMcode power: OVL1's ovl1_anytheory.py, functions executed unchanged. Known answer 2: with OVL1's rule and full lumps my transform must give its table (its d is checked in slq1_shear.py). Known answer 5: the own-web solver on one lump.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, io, contextlib
from slq1_lib import *
OV = os.path.join(D22, "OVL1_count_once"); ARG = sys.argv[:]; sys.argv = [sys.argv[0]]; sys.path.insert(0, OV); T = {"__file__": os.path.join(OV, "ovl1_anytheory.py"), "__name__": "lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(open(T["__file__"]).read(), "ovl1_anytheory.py", "exec"), T)
halos, conc, R200, unfw, LGM, M, KH, PL, KL, GR, RHM, GMS, hm, KG, ZN, LB, LM = (T[k] for k in ("halos", "conc", "R200", "unfw", "LGM", "M", "KH", "PL", "KL", "GR", "RHM", "GMS", "hm", "KG", "ZN", "LB", "LM"))
OUT, RES, BAD = [], {}, []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m): P(f"{'PASS' if ok else 'FAIL'} {n}: {m}"); BAD.extend([] if ok else [n])
DL = np.gradient(np.log(M)); X1 = np.linspace(0, 1, 401)
def shells(mass, r, z):
    """transform of enclosed mass on radii r (physical Mpc, first is the innermost edge)"""
    q = np.diff(mass, prepend=0.0); mid = np.r_[r[0] / 2, 0.5 * (r[1:] + r[:-1])]; return np.sinc(KH[:, None] * mid[None] * (1 + z) / math.pi) @ q
def cold(name, f, m, z, Re, place):
    """transforms of the kept cold mass and of the missing cold mass (reading W: only its amount)"""
    R, c = R200(m, z), conc(m, z)
    if name == "A3":
        w = 1.0 if m >= 10 ** 13.36 else 0.0; w = min(max((math.log10(m) - 13.0) / 0.36, 0), 1); r = RL / 1e3; q = (1 - w) * liqM(f, False, min(m, 10 ** 14.6), RL) + w * liqM(f, True, max(m, 10 ** 12.8), RL); s_, tot = q, q[-1]; u = shells(q, r, z)
    else: s, p = (float(v) for v in sp(name, f, np.array(m), z, Re)); r = X1[1:] * R * p; tot = CF * m * s; u = shells(tot * mn(X1[1:] * c) / mn(c), r, z)
    miss = max(CF * m - tot, 0.0); return u, miss, (shells(miss * X1[1:], R * (1 + 4 * X1[1:]), z) if place == "N" else None)
def lawT(f, m, z, Re, rule="add", hot=False):
    """transform of the law's extra mass (nothing beyond Re, so its total is zero): integral of -dM d(sin kr / kr)"""
    R, c = R200(m, z), conc(m, z); r = np.geomspace(1e-3, Re, 500)
    if rule == "max": Mb = 10 ** float(np.interp(math.log10(m), LM, LB)); x = r * 1e3 / (2.8 * (Mb / 1e10) ** 0.3); S = Mb * (1 - (1 + x) * np.exp(-x)); C = m * CF * mn(np.minimum(r, R) * c / R) / mn(c); dM = np.maximum(extra(S, r * 1e3, f) - C, 0)
    else:
        Mc = float(central(m)); x = r * 1e3 / (2.8 * (Mc / 1e10) ** 0.3); n = mn(np.minimum(r, R) * c / R) / mn(c); st = float(sats(m)); g = min(1.35 * float(hotgas(m)), max(m / 6.41 - Mc - st, 0)) if hot else 0.0; dM = extra(Mc * (1 - (1 + x) * np.exp(-x)) + (st + g) * n, r * 1e3, f)
    kr = KH[:, None] * r[None] * (1 + z); D = np.where(kr < 1e-3, -kr ** 2 / 3, np.cos(kr) - np.sinc(kr / math.pi)); return -np.trapz(dM[None] * D, np.log(r), axis=1)
def base(z): n, b = halos(z); U = np.array([unfw(m, z, KH) for m in M]); pl = np.exp(np.interp(np.log(KH), np.log(KL), np.log(PL))) * GR(z) ** 2; return dict(n=n, b=b, U=U, pl=pl, hm=np.exp(np.interp(np.log(KH), np.log(KG), hm(z))), I0=float((DL * n * b * M).sum() / RHM), one=((DL * n)[:, None] * U ** 2).sum(0) / RHM ** 2)
BZ = {z: base(z) for z in ZN}; LAWT, COLD = {}, {}
def power(name, f, Re, place, hot=False, narrow=False):
    """ln R of the ratio form and of the difference form, on z x k"""
    A_, B_ = [], []
    for z in ZN:
        q = BZ[z]; kc = (name, f, z, place, Re if name == "AX" else 0); kl = (f, z, Re, hot)
        if kc not in COLD: COLD[kc] = [cold(name, f, m, z, Re, place) for m in M]
        if kl not in LAWT: LAWT[kl] = np.array([lawT(f, m, z, Re / 1e3, hot=hot) for m in M])
        co = COLD[kc]; on = ((M >= 10 ** np.interp(math.log10(3e9), LB, LM)) & (M <= 10 ** np.interp(11.0, LB, LM)))[:, None] if narrow else 1.0; tot = q["U"] / 6.41 + np.array([c[0] for c in co]) + LAWT[kl] * on; mi = np.array([c[1] for c in co]); far = 0.0
        if place == "N": tot = tot + np.array([c[2] for c in co])
        else: far = float((DL * q["n"] * q["b"] * mi).sum() / RHM)
        w = (DL * q["n"])[:, None]; two = lambda t, x: q["pl"] * (1 - q["I0"] + (w * q["b"][:, None] * t).sum(0) / RHM + x) ** 2; new = (w * tot ** 2).sum(0) / RHM ** 2 + two(tot, far); old = q["one"] + two(q["U"], 0.0); A_.append(np.log(new / old)); B_.append(np.log(np.maximum(1 + (new - old) / q["hm"], 0.05)))
    return np.array(A_), np.array(B_)
def ovl1_rule(f, Re):
    """OVL1's own case through my transforms: full lumps, the stronger pull wins, 3e9 to 1e11 Msun, one-lump terms, over HMcode"""
    o = []
    for z in ZN: q = BZ[z]; g = np.linspace(np.interp(math.log10(3e9), LB, LM), np.interp(11.0, LB, LM), 25); w = np.gradient(g) * math.log(10); n = np.exp(np.interp(g, LGM, np.log(q["n"]))); t = np.array([lawT(f, 10 ** x, z, Re / 1e3, "max") for x in g]); U = np.array([unfw(10 ** x, z, KH) for x in g]); o.append(np.log1p(((w * n)[:, None] * (2 * U * t + t * t)).sum(0) / RHM ** 2 / q["hm"]))
    return np.array(o)
# ---- own web
def cicw(p, w, n):
    """cloud in cell with weights (as ovl1_placed.py; that file must not be imported, it runs)"""
    q = (p * n) % n; i = np.floor(q).astype(int); d = q - i; i %= n; j = (i + 1) % n; r = np.zeros((n,) * 3)
    for a in (0, 1):
        for b in (0, 1):
            for c in (0, 1): np.add.at(r, ((j if a else i)[:, 0], (j if b else i)[:, 1], (j if c else i)[:, 2]), w * (d[:, 0] if a else 1 - d[:, 0]) * (d[:, 1] if b else 1 - d[:, 1]) * (d[:, 2] if c else 1 - d[:, 2]))
    return r
def web():
    import ovl1_web as W; N, Lb = 128, 120.0; bx = W.Box(N, Lb); FS, BIAS = 0.0035 / 0.315, 1.3; o = {}
    b1 = W.Box(N, 40.0); h = 40.0 / N; d = b1.f(cicw(np.array([[0.5, 0.5, 0.5]]), np.array([1.0]), N)) * np.exp(-0.5 * b1.k2 * h * h); d[0, 0, 0] = 0; d[b1.ny] = 0; ax_ = (np.arange(N) - N // 2) * h; XX = np.stack(np.meshgrid(ax_, ax_, ax_, indexing="ij")); rr = np.sqrt((XX ** 2).sum(0)) + 1e-9; bn = np.round(rr / h).astype(int).ravel(); g1 = lambda r: (1 / r ** 2 - 4 * math.pi * r / (3 * 40.0 ** 3)) / (4 * math.pi) * h ** 3; amp = 3e-3 / g1(4 * h)
    for f in FEET:                                                                                          # known answer 5: one round lump (width one cell); the solver's extra pull against the law of the exact Newton pull
        g = np.array(b1.grad(-d * amp * b1.ik2)); a = np.sqrt((g ** 2).sum(0)) + 1e-30; e = g * (np.sqrt(0.25 + A0[f] / L.A0[f] / a) - 0.5); ph = np.array(b1.grad(-b1.div(e) * b1.ik2)); mean = np.bincount(bn, ((ph * XX).sum(0) / rr).ravel()) / np.bincount(bn); v = []
        for i in (3, 4, 5, 6, 8): x = amp * g1(i * h); v.append(abs(float(mean[i])) / (-0.5 * x + math.sqrt(0.25 * x * x + x) if not MUT else 1))
        check(f"KA5 {f}", max(abs(x - 1) for x in v) < 0.05, "one lump, solver's extra pull (mean over the sphere) over the law's at 3, 4, 5, 6, 8 cells: " + ", ".join(f"{x:.3f}" for x in v))
    for f in FEET:
        for name in ("AF", "A1", "A0"):
            T_ = []
            for z in W.ZS:
                R_ = []
                for sd in (11, 12):
                    a = 1 / (1 + z); q = np.load(os.path.join(OV, "cache_light", f"pm_120_{sd}.npz"))[f"{z:g}"].astype(float); g = np.load(os.path.join(OV, "cache_light", "placed", f"gal_120_{sd}_{z:g}.npz")); cell = RHM * (Lb / N) ** 3; st = cicw(g["pos"], (g["cen"] + g["sat"]) / cell, N) + float(g["miss"]) * (1 + q); dh = bx.f(q); dh[bx.ny] = 0; rho = 1 + q
                    if name != "AF":
                        s, _ = sp(name, f, g["m200"], z); take = (1 - s) * CF * g["m200"]; rm = np.zeros((N,) * 3); rc = R200(g["m200"], z) * (1 + z) / 2.5
                        for lo, hi in zip(np.quantile(rc, np.linspace(0, 1, 7))[:-1], np.quantile(rc, np.linspace(0, 1, 7))[1:]): i = (rc >= lo) & (rc <= hi if hi == rc.max() else rc < hi); rm += bx.b(bx.f(cicw(g["pos"][i], take[i] / cell, N)) * np.exp(-0.5 * bx.k2 * np.median(rc[i]) ** 2))
                        left = np.maximum(rho - rm, 0.02 * rho); cut = float((rho.sum() - left.sum()) / rho.sum()); rho = left / left.mean()
                    else: cut = 0.0
                    dn = bx.f(rho - 1); dn[bx.ny] = 0; u = W.CG / L.A0[f] / a ** 2; sh = bx.f(st) * u; sh[bx.ny] = 0; sh[0, 0, 0] = 0; v = np.random.default_rng(12).normal(size=3); v *= W.G["long_rms"](2 * math.pi / Lb) / L.A0[f] / np.linalg.norm(v) * W.D(a) / a ** 2 * FS * BIAS
                    gs = np.array(bx.grad(-sh * bx.ik2)) + v[:, None, None, None]; ab = np.sqrt((gs ** 2).sum(0)) + 1e-30; e = gs * (np.sqrt(0.25 + A0[f] / L.A0[f] / ab) - 0.5); Eh = -bx.div(e) * bx.ik2; kb = np.geomspace(2 * math.pi / Lb * 0.999, math.pi * N / Lb, 19); p0, p1, p2 = (W.shells(bx, bx.k2 * np.abs(h) ** 2, kb) for h in (dh * u * bx.ik2, -dn * u * bx.ik2 + Eh, dn * u * bx.ik2)); ok = p0 > 0; kk = np.sqrt(kb[1:] * kb[:-1]); R_.append((np.log(p1[ok] / p0[ok]), np.log(p2[ok] / p0[ok]), cut, float(np.median(ab))))
                T_.append((z, np.mean([r[0] for r in R_], 0), np.mean([r[1] for r in R_], 0), np.mean([r[2] for r in R_]), np.mean([r[3] for r in R_]), kk[ok]))
            zi = min(T_, key=lambda t: abs(t[0] - 0.3)); P(f"[{f}] own web, {name}: share of all matter moved {zi[3]:.2f}, median settled pull {zi[4]:.1e} a0; light's power over Newton's with full lumps at z 0.3, k 0.1 / 0.3 / 1 / 2: " + " / ".join(f"{math.exp(np.interp(math.log(k), np.log(zi[5]), zi[1])):.2f}" for k in (.1, .3, 1, 2)) + "; without the law: " + " / ".join(f"{math.exp(np.interp(math.log(k), np.log(zi[5]), zi[2])):.2f}" for k in (.1, .3, 1, 2)))
            T_ = sorted(T_, key=lambda t: t[0]); o[f"{f}|{name}|web"] = dict(z=[t[0] for t in T_], k=T_[0][5].tolist(), lnR=[t[1].tolist() for t in T_])
    return o
if __name__ == "__main__":
    P(f"SLQ1 count of lumps{' MUTATE (a0 doubled)' if MUT else ''}. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED"); RES = dict(k=KH.tolist(), z=list(ZN), T={})
    sx = lambda t: " / ".join(f"{math.exp(np.interp(math.log(q), np.log(KH), t[1])):.2f}" for q in (.1, .3, 1, 3, 10))
    for f in FEET:
        for Re in (500, 1000): mine = ovl1_rule(f, Re); th = T["table"](f, Re / 1e3, 1.0)[:4]; RES["T"][f"{f}|OVL1|{Re}"] = mine.tolist(); check(f"KA2 {f} {Re}", float(np.abs(mine - th).max()) < 0.02, f"OVL1's rule through my transforms against its own table, largest difference in ln power {np.abs(mine - th).max():.4f}")
    if not MUT:
        z = 0.3; q = BZ[z]; P(f"share of all matter in lumps above 3e9 Msun, weighted by bias, z 0.3: {q['I0']:.2f}; count over HMcode at k 0.1 / 0.3 / 1 / 3 / 10: " + " / ".join(f"{np.interp(math.log(k), np.log(KH), (q['one'] + q['pl'] * (1 - q['I0'] + ((DL * q['n'] * q['b'])[:, None] * q['U']).sum(0) / RHM) ** 2) / q['hm']):.2f}" for k in (.1, .3, 1, 3, 10)))
        for f in FEET:
            for n in NAMES[f]:
                for pl in (("W",) if n == "AF" else ("N", "W")):
                    for Re in REACH[f]:
                        a, b = power(n, f, Re, pl); RES["T"][f"{f}|{n}|{pl}|{Re}"] = a.tolist(); RES["T"][f"{f}|{n}|{pl}|{Re}|diff"] = b.tolist(); RES["T"][f"{f}|{n}|{pl}|{Re}|hot"] = power(n, f, Re, pl, hot=True)[0].tolist(); RES["T"][f"{f}|{n}|{pl}|{Re}|narrow"] = power(n, f, Re, pl, narrow=True)[0].tolist(); P(f"[{f}] {n:3s} {pl} reach {Re:4d}: light's power over Newton's with full lumps, z 0.3, k 0.1 / 0.3 / 1 / 3 / 10: {sx(a)}")
    RES["web"] = web() if not MUT else {}; RES["bad"] = BAD; P(f"known answers failed: {BAD}"); t = "_MUTATE" if MUT else ""; json.dump(RES, open(os.path.join(HERE, f"slq1_count{t}.json"), "w")); open(os.path.join(HERE, f"slq1_count{t}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
