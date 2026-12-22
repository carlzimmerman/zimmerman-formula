"""CLF4 step B: do companions fall as slowly as the momentum law says? python3 -W ignore -B clf4_fall.py speeds <red|blue> <main|single|pairs> | need <foot> <red|blue> [mutate] | grade | mutate. Rules FROZEN_CRITERIA.md section 5.
speeds: LVM1's motion side, its own lines and seed (pairs, weights, 200 draws), stored in scratch. grade: N' = star masses that the speeds need if the pull is LVM1's law times Q(r) = 1 - h m/(1 + m), then L = measured light over the light called for by N'. The Jeans integral is linear in the pull, so it is one matrix per draw. Footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, json; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); C22 = os.path.dirname(HERE); SC = os.environ["CLF4_SCRATCH"]; MODE = sys.argv[1]
sys.path.insert(0, C22 + "/LVM1_light_and_motion"); import lvm1_motion as mo; from lvm1_motion import np, ED, SX, RR, LR, DL, T_, KPC, LMs, A0, a_law, nprof, fit, Vh, twobody, cellw, sample, draws, RG
if MODE == "speeds":
    q, kind = sys.argv[2:4]; c, p = mo.load(), mo.table(); S = sample(c, p, R=(30., 450.)); S["rg"] = ED; M = draws(S, 200, np.random.default_rng(11)); nh = np.bincount(S["i"], minlength=len(S["ok"])); rk = np.clip(np.searchsorted(ED, S["R"], side="right") - 1, 0, 9); sel = S["red"][S["i"]] if q == "red" else ~S["red"][S["i"]]; i, R, dv, r = S["i"][sel], S["R"][sel], S["dv"][sel], rk[sel]; lm = S["lm"][i]; V = Vh(lm, "canonical"); k = R < 300; CW = np.array([cellw(S, m) for m in M]); qm = float(np.average(10 ** S["dl"][sel], weights=CW[0][i] / nh[i])); w = CW[:, i] / (1 if kind == "pairs" else nh[i]); w = w * (len(i) / w.sum(1, keepdims=True)); s, _ = fit(dv[k] / V[k], V[k], 2000., w[:, k], np.clip(np.searchsorted(RG, R[k], side="right") - 1, 0, 3), 4); n = np.zeros((201, 10))
    for t in range(10): u = r == t; _, f = fit(dv[u] / V[u], V[u], 2000., w[:, u], np.zeros(u.sum(), int), 1); n[:, t] = w[:, u].sum(1) * (1 - f[:, 0])
    npf = np.array([nprof(x, ED, kind == "single") for x in n]); np.savez(f"{SC}/speeds_{q}_{kind}.npz", s=s, npf=npf, R=R[k], lm=lm[k], w=w[0, k], qm=qm); print(q, kind, "s", s[0].round(4), "profile", npf[0].round(3)); sys.exit()
ARG = sys.argv; sys.argv = ["x"]; MUT = "mutate" in ARG; FT = ("canonical", "alt"); OUT = open(os.devnull if MODE == "need" else HERE + ("/clf4_fall_MUTATE.out" if MUT else "/clf4_fall.out"), "w"); BAD = 0
def P(*a): print(*a, flush=True); print(*a, file=OUT, flush=True)
XN = np.exp(np.linspace(np.log(.2), np.log(400), 30)); MU = (0., 2., 3.5, 6.3, 10., 16., 25., 40.); READ = ("whole", "outside", "can"); COL = [("none", 0.)] + [(r, m) for r in READ for m in MU]; G = 6.6743e-11; MS = 1.98892e30
def pulls(foot):
    """pull on a companion in m/s^2: [radius, case, N, mass bin]"""
    o = np.zeros((len(RR), len(COL), len(XN), 4))
    for ix, x in enumerate(XN):
        for t in range(4):
            Mb = x * 10 ** LMs[t]; g = a_law(Mb, 0., A0[foot]); gN = G * Mb * MS / (RR * KPC) ** 2; R3 = 52.7 * (Mb / 1e10) ** (1 / 3); share = 1 - np.interp(R3, RR, gN / g)
            for ic, (rd, mu) in enumerate(COL):
                if rd == "none": o[:, ic, ix, t] = g; continue
                y = mu * RR / 1e3; h = np.where(RR <= R3, 0. if rd == "outside" else 1., share * (1 + y) * np.exp(-y)); u = np.maximum(h * g / A0[foot], 1e-12); m = (np.sqrt(1 + 4 / u) - 1) / 2 if rd == "can" else 1.; o[:, ic, ix, t] = g * (1 + (1 if MUT else -1) * h * m / (1 + m))
    return o
def jeans(npf, beta):
    """matrix L: sigma_los^2 (m^2/s^2) at SX = L . pull; same steps as RBS1's slos"""
    a1, a2, b = npf; n = (RR / b) ** -a1 * (1 + RR / b) ** (a1 - a2); rr = np.cosh(T_)[None] * SX[:, None]; ok = rr <= RR[-1]; rc = np.minimum(rr, RR[-1]); nn = np.where(ok, (rc / b) ** -a1 * (1 + rc / b) ** (a1 - a2) * rc, 0); f = nn * (1 - beta * (SX[:, None] / rc) ** 2) / nn.sum(1, keepdims=True); x = np.clip((np.log(rc) - LR[0]) / DL, 0, len(RR) - 1 - 1e-9); j = x.astype(int); u = x - j; W = np.zeros((len(SX), len(RR))); I = np.arange(len(SX))[:, None]; np.add.at(W, (I, j), f * (1 - u)); np.add.at(W, (I, j + 1), f * u); W = W / (n * RR ** (2 * beta)); c = np.cumsum(W, 1); L = DL * (c - W / 2); L[:, -1] = DL / 2 * c[:, -2]; return L * (n * RR ** (2 * beta) * RR * KPC)
VAR = {"main": ("main", 0., False), "one number slope": ("single", 0., False), "beta -0.25": ("main", -.25, False), "beta +0.25": ("main", .25, False), "two-body force": ("main", 0., True), "pairs weighted": ("pairs", 0., False)}
def need(q, var, AC):
    """N' [draw, case] on one footing"""
    kind, beta, tb = VAR[var]; Z = np.load(f"{SC}/speeds_{q}_{kind}.npz"); s = Z["s"] / (np.sqrt(twobody(float(Z["qm"]))) if tb else 1); lR = np.log(Z["R"]); x = np.clip(np.interp(lR, np.log(SX), np.arange(len(SX))), 0, len(SX) - 1 - 1e-9); j = x.astype(int); u = x - j; il = np.clip(np.searchsorted(.5 * (LMs[1:] + LMs[:-1]), Z["lm"]), 0, 3); GR = []
    for t in range(4): B = np.zeros((int((il == t).sum()), len(SX))); a = np.arange(len(B)); B[a, j[il == t]] = 1 - u[il == t]; B[a, j[il == t] + 1] += u[il == t]; GR.append((B * Z["w"][il == t, None]).T @ B / Z["w"].sum() / Vh(LMs[t], "canonical") ** 2)
    o = np.zeros((len(s), len(COL))); sh = AC.shape[1:]; UN = 1e-10; AF = (AC.reshape(len(RR), -1) / UN).astype(np.float32)
    for b in range(len(s)):
        sg = np.sqrt((jeans(Z["npf"][b], beta) * UN).astype(np.float32) @ AF).reshape(len(SX), *sh).astype(float) / 1e3; m2 = sum(np.einsum("icn,ij,jcn->cn", sg[:, :, :, t], GR[t], sg[:, :, :, t], optimize=True) for t in range(4)); o[b] = [np.exp(np.interp(np.log(s[b]), .5 * np.log(m2[c]), np.log(XN))) for c in range(len(COL))]
    return o
def light(S, ft, sel, w):
    """for one row and colour: a function of the 201 star masses that gives L, its shear error and the error from the draws. The law's light is tabled in ln N (80 points)"""
    d, _ = S.meas(sel, w, S.law(ft, S.mid)); Ci = np.linalg.inv(cov(d[1:])); lg = np.linspace(np.log(.3), np.log(1500), 80); T = np.array([S.models(ft, sel, w, float(np.exp(x)))[1] for x in lg]); D1 = lambda n: np.array([np.exp(np.interp(np.log(n), lg, np.log(T[:, k]))) for k in range(3)]); g = lambda D, n: (lambda m: (m @ Ci @ D.T) / (m @ Ci @ m))(D1(n))
    def f(N): v = g(d, N[0]); return float(v[0]), je(v[1:]), float(np.std([g(d[0], n) for n in N[1:]]))
    return f
wd = lambda L, e: "RULED OUT" if (1 - L) / e >= 5 else "STRAINED" if (1 - L) / e >= 3 else "ALLOWED"; ORD = ["ALLOWED", "STRAINED", "RULED OUT"]
if MODE == "need": f, q = ARG[2:4]; AC = pulls(f); np.savez(f"{SC}/need_{f}_{q}{'_MUT' if MUT else ''}.npz", **{v: need(q, v, AC) for v in VAR}); sys.exit()
if __name__ == "__main__":
    from lvm1_grade import Light, cov, je, LT, MO; S = Light(); lone = LT["lone"]; R = {}; LC = {}; P(f"CLF4 step B{' MUTATE: the push on the charge turned round' if MUT else ''}. L = measured light over the light that the speeds call for; 1 = companions fall as light says")
    for ft in FT:
        NN = {(q, v): z[v] for q in ("red", "blue") for z in [np.load(f"{SC}/need_{ft}_{q}{'_MUT' if MUT else ''}.npz")] for v in VAR}; dv = max(abs(NN[q, v][0, 0] / MO[f"lone|{v}|{q}"][0, FT.index(ft)] - 1) for q in ("red", "blue") for v in VAR); dd = max(np.abs(NN[q, "main"][:, 0] / MO[f"lone|main|{q}"][:, FT.index(ft)] - 1).max() for q in ("red", "blue")); ok = dv < .01; BAD += not ok; P(f"\n[{ft}] {'PASS' if ok else 'FAIL'} no push returns LVM1's star masses: largest difference {dv:.4f} over all rows, {dd:.4f} over the 200 draws"); R[ft] = {}; T = {}
        for row, var, keep in [(v, v, None) for v in VAR] + [("hosts below z 0.16", "main", S.z < .16), ("hosts with a companion", "main", LT["comp"])]:
            fL = []
            for q, c in (("red", True), ("blue", False)): sel = lone & (S.red == c) & (True if keep is None else keep); key = (ft, row if keep is not None else "all", q); fL.append(LC.setdefault(key, None) or light(S, ft, sel, S.weights(sel, "lone", c))); LC[key] = fL[-1]
            for ic, cs in enumerate(COL):
                o = [fL[iq](NN[q, var][:, ic]) for iq, q in enumerate(("red", "blue"))]
                e = [np.hypot(x[1], x[2]) for x in o]; w = 1 / np.array(e) ** 2; L = float((w * [x[0] for x in o]).sum() / w.sum()); T[row, cs] = (L, float(np.hypot(w.sum() ** -.5, .1 * L)), o[0][0], o[1][0])
        rows = list(dict.fromkeys(k[0] for k in T)); P(f"   star masses the speeds need, red / blue: none {NN['red','main'][0,0]:.2f} / {NN['blue','main'][0,0]:.2f}; " + "; ".join(f"{COL[c][0]} mu_K {COL[c][1]:g}: {NN['red','main'][0,c]:.1f} / {NN['blue','main'][0,c]:.1f}" for c in (1, 3, 5, 9, 11, 13)))
        for rd, mu in COL:
            v = {r: wd(*T[r, (rd, mu)][:2]) for r in rows}; W = min(v.values(), key=ORD.index); weak = min(rows, key=lambda r: (1 - T[r, (rd, mu)][0]) / T[r, (rd, mu)][1]); a, b = T["main", (rd, mu)], T[weak, (rd, mu)]; R[ft][f"{rd} {mu:g}"] = dict(word=W, main=a, weakest=b, row=weak); P(f"   {rd:8s} mu_K {mu:4g}: L main {a[0]:.2f} +- {a[1]:.2f} (red {a[2]:.2f}, blue {a[3]:.2f}), {(1-a[0])/a[1]:.1f} errors below 1 ({v['main']}); weakest row {weak}: {b[0]:.2f} +- {b[1]:.2f}, {(1-b[0])/b[1]:.1f} -> {W}")
        for r in rows: P(f"      {r}: " + ", ".join(f"{rd} {mu:g} {T[r,(rd,mu)][0]:.2f} ({(1-T[r,(rd,mu)][0])/T[r,(rd,mu)][1]:.1f})" for rd, mu in COL if (rd, mu) in (("none", 0.), ("whole", 0.), ("whole", 3.5), ("outside", 0.), ("outside", 3.5), ("outside", 10.))))
        fl = [m for m in MU if R[ft][f"outside {m:g}"]["word"] != "RULED OUT"]; R[ft]["L_fall"] = fl[0] if fl else None; P(f"   WORDS {ft}: whole at 0, 2, 3.5: {[R[ft][f'whole {m:g}']['word'] for m in MU[:3]]}; L_fall (outside only, first not RULED OUT): {R[ft]['L_fall']}")
    if MUT: o = json.load(open(HERE + "/clf4_fall.json")); ch = any(o[f][k]["word"] != R[f][k]["word"] for f in FT for k in ("whole 0", "whole 2", "whole 3.5")); P("MUTATE: " + ("words changed, exit 1" if ch else "NOT CHANGED: the test is blind")); sys.exit(int(ch))
    json.dump(R, open(HERE + "/clf4_fall.json", "w"), indent=1, default=float); sys.exit(BAD > 0)
