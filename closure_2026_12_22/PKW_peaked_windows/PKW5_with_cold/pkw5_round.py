#!/usr/bin/env python3
"""PKW5 rows with round systems: KRR and Li et al. (part lens), X-COP and groups at R2500 (part hot).   nice -n 10 python3 -W ignore -B pkw5_round.py lens|hot [MUTATE] -> pkw5_lens.out / pkw5_hot.out, .json
Taken from BLW6's blw6_round.py with the pulls exchanged; graders are the record's, read only (nwt33_lib, NWT31R's step3lib). Halos as counted, answering by OVL1's formula with the cold part's own pull; the answered halo goes back into the windows once. Sums over lone lenses. Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from pkw5_lib import *
import json, io, contextlib
_a = list(sys.argv); sys.argv = sys.argv[:1]; sys.path[:0] = [os.path.join(NWT, "NWT33_wanted_share"), os.path.join(NWT, "NWT31R_blind_review")]
with contextlib.redirect_stdout(io.StringIO()): import nwt33_lib as N, step3lib as L
sys.argv = _a; OUT, BAD, RES = [], [], {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
    if not ok: BAD.append(n)
PART = "hot" if "hot" in _a else "lens"
def solve(r, sh, z, foot, mean=True, cands=CANDS, rg=None, **bar):
    """{candidate: enclosed mass that gives the pull on light at r}, with the halo's answer worked out on rg; key None: the same halo without the law, published answer"""
    rg = np.geomspace(.01, 1, 14) * sh[0][-1] if rg is None else rg; S0 = Round(rg, cs=sh[0], cm=sh[1], z=z, mean=mean, **bar); cN = lambda s, x: GK * np.array([np.where(s[0] < q, s[1], 0).sum() for q in x]) / x ** 2
    C = np.cumsum(sh[1]); ci = lambda s, x: GK * np.interp(np.log(x), np.log(s[0]), np.cumsum(s[1]) - s[1] / 2, left=None) / x ** 2
    def bN(x): o = np.full(len(x), float(bar.get("point", 0.))); return GK * (o + (np.interp(np.log(x), np.log(bar["bs"]), np.cumsum(bar["bm"]) - bar["bm"] / 2) if "bs" in bar else 0)) / x ** 2
    b0, c0 = bN(rg), ci(sh, rg); out = {}; f0 = answer(b0 + c0, c0); s_ = answered(sh, rg, f0); out[None] = (bN(r) + ci(s_, r)) * r ** 2 / GK; memo = {}
    for F, D in cands:
        y = b0 + c0 + S0.pull(F, D, foot)[1]; f = answer(y, c0); k = tuple(f.round(4))
        if k not in memo: s2 = answered(sh, rg, f); memo[k] = (s2, Round(r, cs=s2[0], cm=s2[1], z=z, mean=mean, **bar))
        s2, S = memo[k]; out[F, D] = (bN(r) + ci(s2, r) + S.pull(F, D, foot)[0]) * r ** 2 / GK
    return out
P(f"PKW5 round rows, part {PART}{' MUTATE (e times 2/3)' if MUT else ''}. Lines: KRR 73.68, Li et al. 30.58, X-COP |mean| 0.05 dex, groups R2500 FOLLOW. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED")
if PART == "lens":
    # ---- lenses
    LGG = np.arange(8.4, 12.61, .15); RL = np.concatenate([np.geomspace(1.5, 3000, 56), np.geomspace(3600, 40000, 12)])
    def table(foot, mean, halo=True, cands=CANDS):
        T = {}
        for lg in LGG:
            Mb = 10 ** lg; o = solve(RL, shells(m200(Mb), .3) if halo else (np.array([1., 2.]), np.array([1e-3, 1e-3])), .3, foot, mean, cands, point=Mb)
            for k, v in o.items(): T.setdefault(k, []).append(v / Mb)
        return {k: np.array(v) for k, v in T.items()}
    def F_of(t):
        """enclosed mass (Mb, r) from a table, straight in log mass and log r"""
        def F(Mb, r):
            x = np.clip((np.log10(Mb) - LGG[0]) / .15, 0, len(LGG) - 1.0001); i = int(x); g = x - i; y = t[i] * (1 - g) + t[i + 1] * g; return Mb * np.interp(np.log(np.maximum(r, 1e-6)), np.log(RL), y)
        return F
    def krr(t, f): F = F_of(t); r = np.maximum(N.RG, 1e-9) * 1e3; return N.krr(N.lens_vec(np.array([F(M, r) - N.lawM(M, r, A0[f]) for M in N.LMB]), f, True))
    def li(t, env=False): F = F_of(t); a, b = L.L.parts(F); m = a + b + (L.SLI["mock"] if env else 0.); return L.L.chi2(m), L.L.level(m)[0]
    P("\n== 1. Controls: no halo, no mean: the law alone"); KNOWN = dict(canonical=127.03, alt=95.08)
    for f in FEET: t = table(f, False, False, [("J0", 3)])["J0", 3]; k = krr(t, f); l0 = L.L.parts(lambda Mb, r: L.law(Mb, np.maximum(np.asarray(r, float), 1e-6), f)); check(f"law_alone {f}", abs(k / KNOWN[f] - 1) < .03 and abs(li(t)[0] / L.L.chi2(l0[0] + l0[1]) - 1) < .03, f"KRR {k:.1f} (record {KNOWN[f]}); Li et al. {li(t)[0]:.1f} (closed form {L.L.chi2(l0[0] + l0[1]):.1f})")
    if MUT: P(f"checks failed: {BAD}"); open(os.path.join(HERE, "pkw5_lens_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
    TAG = {True: "means counted (decides)", "cold": "ordinary mean left out", False: "both means left out"}
    P("\n== 1b. The even medium's own cost: PKW alone (no cold part), ordinary mean counted or not. Extra pull on light lost to the mean, per cent, at 30, 100, 300, 1000 kpc, today")
    for f in FEET:
        for Mb in (1e9, 1e10, 1e11): x = np.array([30., 100, 300, 1000]); a, b_ = (Round(x, point=Mb, mean=q).pull("J0", 3, f)[0] for q in (True, False)); RES[f"loss|{f}|{Mb:.0e}"] = (1 - a / b_).tolist(); P(f"[{f}] {Mb:.0e}, m 3: {(100 * (1 - a / b_)).round(0).astype(int).tolist()}")
        for mean in (True, False):
            for m in MS: t = table(f, mean, False, [("J0", m)])["J0", m]; v = krr(t, f), *li(t); RES[f"alone|{f}|{m}|{mean}"] = v; P(f"[{f}] PKW alone m {m}, ordinary mean {'counted' if mean else 'left out'}: KRR {v[0]:.1f} | Li {v[1]:.1f} (level {v[2]:.2f})")
    P("\n== 2. Lenses (each lens and neighbour alone with its counted halo, ended at R200)"); nm = NAME
    for f in FEET:
        for mean in (True, "cold", False):
            T = table(f, mean, cands=CANDS)
            for k, t in T.items(): v = krr(t, f), *li(t), li(t, True)[0]; RES[f"lens|{f}|{nm(k)}|{TAG[mean]}"] = v; P(f"[{f}] {TAG[mean]}: {nm(k):20s} KRR {v[0]:7.1f}{' ok' if v[0] <= 73.68 else ''} | Li {v[1]:6.1f}{' ok' if v[1] <= 30.58 else ''} (level {v[2]:.2f}); with simulated surroundings {v[3]:.1f}")
else:
    # ---- hot systems
    def gas(M, R, sl, R2): x = np.geomspace(.01, 1.6, 71) * R; return np.sqrt(x[1:] * x[:-1]), np.diff(np.where(np.arange(71) == 0, 0, M * (x / R) ** sl))
    P("\n== 3. X-COP at R500 (gas and stars as M_b (r / R500)^1.2 out to 1.6 R500, about R200)")
    for f in FEET:
        V = {}
        for p in N.XC:
            q = N.XS[p["name"]]; z = q["z"]; M2 = N.lump_hot(q["g5"]); r = np.array([p["r_kpc"]]); g = gas(p["M_b"], p["r_kpc"], 1.2, None); o = solve(r, shells(float(M2), z), z, f, bs=g[0], bm=g[1])
            for k, v in o.items(): V.setdefault(k, []).append(math.log10(p["M_obs"] / float(v[0])))
        for k, v in V.items(): RES[f"xcop|{f}|{nm(k)}"] = float(np.mean(v)); P(f"[{f}] {nm(k):20s} mean {np.mean(v):+.3f}{' ok' if abs(np.mean(v)) <= .05 else ''}")
    P("\n== 4. Groups at R2500 (gas slope from R2500 and R500, stars a point)")
    for f in FEET:
        memo = {}
        def one(q, s):
            k = (q["name"], s)
            if k not in memo:
                st = s * N.T27.kvm(q["M5"]); sl = math.log(q["g5"] / q["g25"]) / math.log(q["R5"] / q["R25"]); g = gas(q["g5"], q["R5"], sl, None); memo[k] = solve(np.array([q["R25"]]), shells(float(N.lump_hot(q["g5"])), q["z"]), q["z"], f, point=st, bs=g[0], bm=g[1])
            return memo[k]
        for k in [None] + CANDS:
            B, w = N.T27.gline(lambda s=.75, low=0.: {q["name"]: math.log10(q["M25"] * (1 - low) / float(one(q, s)[k][0])) for q in N.GRP}); m = B["s 0.75"]; RES[f"groups|{f}|{nm(k)}"] = [m[0], m[1], w]; P(f"[{f}] {nm(k):20s} {m[0]:+.3f} +- {m[1]:.3f} {w}")
P(f"\nchecks failed: {BAD}"); json.dump(RES, open(os.path.join(HERE, f"pkw5_{PART}.json"), "w"), indent=0, default=float); open(os.path.join(HERE, f"pkw5_{PART}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
