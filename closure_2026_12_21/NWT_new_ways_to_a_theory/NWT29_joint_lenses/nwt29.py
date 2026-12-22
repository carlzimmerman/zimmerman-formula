#!/usr/bin/env python3
"""NWT29: does one smooth non-negative cold profile fit both KiDS stacks (KRR, line 73.68; RAW11 D7, line 68.71) at once, and then Li et al.? Reading B.
CANDIDATES.md (aa31a094c9); departures in DEPARTURES.md. Needs cache/response.npz (copy of NWT14's), nwt29_build.py and nwt29_li_build.py.
    nice -n 10 python3 -B nwt29.py             -> nwt29.out / .json, certificates.npz, PROFILES.tsv
    MUTATE=1 nice -n 10 python3 -B nwt29.py    -> *_MUTATE; must change the word on both footings and exit 1
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. A found profile is a FITTED target, not a theory."""
import json, os, sys, time
sys.dont_write_bytecode = True; sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from nwt29_core import *
MUT = os.environ.get("MUTATE") == "1"; T0 = time.time(); OUT = []; RES = dict(mutate=MUT, checks={}, words={}); CERT = {}; TAB = []
def P(s=""): print(s, flush=True); OUT.append(s)
def check(n, ok, v): RES["checks"][n] = bool(ok); P(f"  CHECK {n}: {'PASS' if ok else 'FAIL'}  {v}")
def keep(nm, fl): CERT.update({nm + "|lo": np.array([b[0] for b in fl]), nm + "|hi": np.array([b[1] for b in fl]), nm + "|tau": np.array([b[2] for b in fl]), nm + "|mu": np.array([b[3] for b in fl]), nm + "|th": np.array([b[4] for b in fl]).astype(np.float32)})
def joint(F, dex, share=X, target=np.inf, nmax=6000, cert=None, starts=(), nrand=10, gap=0.02):
    J = Joint(F, dex, share); v, th, e, al = J.best(starts, nrand); L = F.levels(F.m0 + F.B[dex] @ th); _, ta, mu = J.tune(L, 0.5, np.zeros(4)); _, t2, m2 = J.tune(L, 0.95, np.zeros(4))
    if J.box(L, L, t2, m2, False)[0] > J.box(L, L, ta, mu, False)[0]: ta, mu = t2, m2
    f, n, bx = J.floor(ta, mu, target=target, upper=v, nmax=nmax, gap=gap)
    if cert: keep(cert, bx)
    return dict(value=v, e1=e[0], e2=e[1], levels=L.tolist(), floor=f, boxes=n, th=th, starts=al, tau=ta, mu=mu.tolist())
def plant(F, seed=3): rng = np.random.default_rng(seed); return (rng.dirichlet(np.ones(4), 7) * 5.0).ravel()
def smallest_share(F, dex):
    f = lambda s, st=(): Joint(F, dex, s).best(st, 4)
    lo, hi = 0.0, None; th = None
    for s in (1, 2, 3, 4, 5.41, 7, 9, 12, 16, 22, 30, 45, 60, 100):
        v = f(s)
        if v[0] <= 0: hi, th = s, v[1]; break
        lo = s
    if hi is None: return None, None, v[0]
    while hi / max(lo, 1e-9) > 1.02 and hi - lo > 0.01:
        m = 0.5 * (lo + hi); v = f(m, [th * m / hi])
        if v[0] <= 0: hi, th = m, v[1]
        else: lo = m
    return hi, th, f(hi, [th])[0]
P("NWT29: one cold profile on both KiDS stacks, then Li et al.; reading B" + ("   *** MUTATE ***" if MUT else "")); P("e1 = KRR chi2 - 73.68, e2 = RAW11 D7 chi2 - 68.71 (one level per lens bin fitted first). kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); old = json.load(open(os.path.join(HERE, "nwt29.json"))) if MUT else None
T14 = {}
for l in open(os.path.join(HERE, "..", "NWT14_inverse_profile", "PROFILE_B.tsv")):
    if l[0] != "#" and not l.startswith("footing"): a, b, m, x, c = l.split("\t"); T14.setdefault((a, b), {}).setdefault(float(m), {})[round(math.log10(float(x)), 2)] = float(c)
for q, f in enumerate(FEET):
    R = RES[f] = {}; P(f"\n===== {f}"); F = Foot(q)
    if not MUT:
        a = F.excess(F.m0); check(f"C1_law_{f}", abs(a[0] + LK - (127.03, 95.08)[q]) < 0.01 and abs(a[1] + LR - (84.61, 85.09)[q]) < 0.01, f"KRR {a[0] + LK:.3f}, RAW11 {a[1] + LR:.3f}")
        v = KD[f"v_DB_{f}"]; a = F.excess(v); check(f"C1_halo_{f}", abs(a[0] + LK - (130.68, 149.11)[q]) < 0.01 and abs(a[1] + LR - (70.56, 70.39)[q]) < 0.01, f"DCS1's halo, vector from the harness: KRR {a[0] + LK:.3f}, RAW11 {a[1] + LR:.3f}")
        d = [np.abs(m - KD[f"v_{n}_{f}"]).max() / np.abs(KD[f"v_{n}_{f}"]).max() for n, m in (("LAW", F.m0), ("MEM", F.m0 + F.B[0.15] @ KD["TH"].ravel()))]; check(f"C2_matrix_{f}", max(d) < 1e-6, f"law and a random member against the harness: {d[0]:.1e}, {d[1]:.1e}")
        for dex, sets in ((0.30, "P0 P1"), (0.15, "P0")):
            t = T14[(f, f"smooth {dex:.2f} dex P0")]; th = np.diff(np.array([[t[n][round(math.log10(e), 2)] for e in edges(dex)] for n in NODES]), axis=1).ravel(); a = F.excess(F.m0 + F.B[dex] @ th); ref = {(0, 0.30): (84.10, 71.29), (0, 0.15): (78.70, 69.15), (1, 0.30): (73.54, 74.52), (1, 0.15): (67.70, 74.21)}[(q, dex)]
            check(f"C4_NWT14_{dex}_{f}", abs(a[0] + LK - ref[0]) < 0.05 and abs(a[1] + LR - ref[1]) < 0.05, f"KRR {a[0] + LK:.2f} ({ref[0]}), RAW11 {a[1] + LR:.2f} ({ref[1]})")
        m = F.m0 + F.B[0.30] @ plant(F); Fp = Foot(q, m, m); v = Joint(Fp, 0.30).best(); check(f"C5_plant_{f}", v[0] <= -60, f"smallest maximum {v[0]:.2f}")
        # Step 1, forward: NWT14's two smooth strict profiles on Li et al.
        LI = Li(q); R["step1"] = {}; P("  Step 1. NWT14's smooth strict B profiles, unchanged, on Li et al.")
        for dex in (0.30, 0.15):
            t = T14[(f, f"smooth {dex:.2f} dex P0")]; th = np.diff(np.array([[t[n][round(math.log10(e), 2)] for e in edges(dex)] for n in NODES]), axis=1).ravel(); g = {c: LI.grade(dex, th, c) for c in ("A", "A1", "A2", "A3", "B")}; R["step1"][str(dex)] = g; P(f"    {dex:.2f} dex: ratio {g['A']['ratio']:.3f} +- {g['A']['sigma']:.3f}, chi2 {g['A']['chi2']:.1f}/15, p {g['A']['p']:.2g}; other mass scales: " + ", ".join(f"{c} {v['ratio']:.2f} (p {v['p']:.1g})" for c, v in g.items() if c != "A"))
    else:
        if old["words"][f] == "NONE EXISTS": m = F.m0 + F.B[0.30] @ plant(F); F = Foot(q, m, m); P("  data replaced by law + a planted allowed profile (the word is already NONE EXISTS)")
        else: F = Foot(q, 0.5 * KD["dK"], 0.5 * KD["dR"]); P("  both data vectors halved")
        LI = None
    P("  Step 2. smallest maximum of (e1, e2) over the strict smooth set, 5.41 M_b"); R["joint"] = {}; prev = ()
    for dex in (0.30, 0.15):
        r = joint(F, dex, cert=None if MUT else f"{f}|{dex}|5.41", target=np.inf if not MUT else 0.5, nmax=4000 if not MUT else 3000); R["joint"][str(dex)] = {k: v if k != "th" else v.tolist() for k, v in r.items()}; o = {}
        if not MUT: o = {n: Joint(F, dex).best(only=i, nrand=3) for i, n in ((1, "KRR alone"), (2, "RAW11 alone"))}; R["joint"][str(dex)]["alone"] = {n: list(v[2]) for n, v in o.items()}
        P(f"    {dex:.2f} dex: smallest maximum {r['value']:+.3f} (KRR {r['e1'] + LK:.2f}, RAW11 {r['e2'] + LR:.2f}); certified floor {r['floor']:+.3f} ({r['boxes']} boxes); levels " + " ".join(f"{x:.2f}" for x in r["levels"]) + f"; {len(r['starts'])} starts end at {r['starts'][0]:.3f} to {r['starts'][-1]:.3f}")
        for n, v in o.items(): P(f"        best for {n}: KRR {v[2][0] + LK:.2f}, RAW11 {v[2][1] + LR:.2f}")
        if LI:
            g = {c: LI.grade(dex, r["th"], c) for c in ("A", "A1", "A2", "A3", "B")}; R["joint"][str(dex)]["li"] = g; P(f"        the same profile on Li et al.: ratio {g['A']['ratio']:.3f} +- {g['A']['sigma']:.3f}, chi2 {g['A']['chi2']:.1f}/15, p {g['A']['p']:.2g} -> {'fits' if g['A']['ok'] else 'does not fit'}; other mass scales: " + ", ".join(f"{c} {v['ratio']:.2f} (p {v['p']:.1g})" for c, v in g.items() if c != "A"))
            J = Joint(F, dex); top = max(r["value"], 0) + 0.05; a0, B0 = LI.lin(dex); e = lambda th: F.excess(F.m0 + F.B[dex] @ th); C = lambda th: float((LI.d - a0 - B0 @ th)[LI.ii] @ LI.PL @ (LI.d - a0 - B0 @ th)[LI.ii]); best = (np.inf, None)
            for s0 in [r["th"]] + [o[n][1] for n in o]:
                z = minimize(lambda x: C(x) / 10, s0, jac=lambda x: -2 * ((LI.d - a0 - B0 @ x)[LI.ii] @ LI.PL @ B0[LI.ii]) / 10, bounds=[(0, X)] * J.n, method="SLSQP", options=dict(maxiter=300), constraints=[dict(type="ineq", fun=lambda x: X - x.reshape(7, -1).sum(1)), dict(type="ineq", fun=lambda x: top - np.array(e(x)[:2]))]).x
                z = np.maximum(z, 0)
                if max(e(z)[:2]) <= top + 1e-3 and z.reshape(7, -1).sum(1).max() <= X + 1e-6 and C(z) < best[0]: best = (C(z), z)
            if best[1] is not None: gg = LI.grade(dex, best[1]); R["joint"][str(dex)]["li_best"] = gg; P(f"        best Li et al. can do among profiles with both excesses at or below {top:+.2f}: chi2 {gg['chi2']:.1f}, p {gg['p']:.2g}, ratio {gg['ratio']:.3f}")
            for g_, n in enumerate(NODES):
                for x, c in zip(edges(dex), np.r_[0, np.cumsum(r["th"].reshape(7, -1)[g_])]): TAB.append(f"{f}\t{dex:.2f}\t5.41\t{n:.1f}\t{x:.4f}\t{c:.6g}")
    a, b = R["joint"]["0.3"], R["joint"]["0.15"]
    w = ("ONE PROFILE PASSES ALL" if LI is None or a["li"]["A"]["ok"] else "BOTH STACKS, NOT LI") if a["value"] <= 0 else "NONE EXISTS" if b["floor"] > 0 else "BETWEEN" if b["value"] <= 0 else "NOT EVALUABLE"
    if MUT and w.startswith("ONE"): w = "BOTH STACKS PASS (Li not graded in MUTATE)"
    RES["words"][f] = w; P(f"  WORD {f}: {w}")
    if not MUT:
        P("  Step 3. smallest share limit (M_b, the same for every mass) at which a smooth profile passes both stacks"); R["share"] = {}
        for dex in (0.30, 0.15):
            s, th, v = smallest_share(F, dex)
            if s is None: R["share"][str(dex)] = dict(limit=None, best=v); P(f"    {dex:.2f} dex: none up to 100 M_b; there the smallest maximum is still {v:+.2f}"); continue
            lo = None
            for x in (0.97, 0.94, 0.9, 0.8, 0.6):
                j = joint(F, dex, share=s * x, target=0.0, nmax=4000, nrand=3)
                if j["floor"] > 0: lo = s * x; keepn = f"{f}|{dex}|{lo!r}"; joint(F, dex, share=lo, target=0.0, nmax=4000, nrand=3, cert=keepn); break
            g = LI.grade(dex, th); used = th.reshape(7, -1).sum(1); e = F.excess(F.m0 + F.B[dex] @ th); R["share"][str(dex)] = dict(limit=s, certified_none_at=lo, floor=j["floor"], li=g, used=used.tolist(), e=[e[0], e[1]], th=th.tolist())
            P(f"    {dex:.2f} dex: {s:.2f} M_b (KRR {e[0] + LK:.2f}, RAW11 {e[1] + LR:.2f}); certified that none passes at {'-' if lo is None else f'{lo:.2f}'}; Li et al. ratio {g['ratio']:.3f} +- {g['sigma']:.3f}, p {g['p']:.2g}; used per mass node " + " ".join(f"{u:.1f}" for u in used))
            for g_, n in enumerate(NODES):
                for x, c in zip(edges(dex), np.r_[0, np.cumsum(th.reshape(7, -1)[g_])]): TAB.append(f"{f}\t{dex:.2f}\t{s:.4f}\t{n:.1f}\t{x:.4f}\t{c:.6g}")
ok = all(RES["checks"].values()); P(f"\nchecks {sum(RES['checks'].values())} / {len(RES['checks'])} pass   [{time.time() - T0:.0f} s]")
if MUT: ch = {f: (old["words"][f], RES["words"][f]) for f in FEET}; bite = all(x != y for x, y in ch.values()); P(f"MUTATE: " + "; ".join(f"{f}: {x} -> {y}" for f, (x, y) in ch.items()) + f" -> {'BITES' if bite else 'DOES NOT BITE'}"); RES["bites"] = bite
else:
    np.savez_compressed(os.path.join(HERE, "certificates.npz"), **CERT)
    open(os.path.join(HERE, "PROFILES.tsv"), "w").write("# NWT29: FITTED targets, not a theory. M_c(<r)/M_b at r = x r_ta(M_b); straight in ln x, and in lg M_b between nodes; share_limit is the cap in M_b\nfooting\tdex\tshare_limit\tlgMb\tx\tMc_over_Mb\n" + "\n".join(TAB) + "\n")
S = "_MUTATE" if MUT else ""; json.dump(RES, open(os.path.join(HERE, f"nwt29{S}.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o)); open(os.path.join(HERE, f"nwt29{S}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if MUT or not ok else 0)
