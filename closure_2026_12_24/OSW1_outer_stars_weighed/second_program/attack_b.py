"""OSW1, second program: attack on its own word, after the reading. No votes.
python3 -B attack_b.py canonical|alt
Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import osw1b as B
import numpy as np
P = print; ft = sys.argv[1]; Q = ("record", "free")
L = B.with_x(B.load()); sg = np.load(B.fpre(ft))["sg"]; raw = {c: np.load(B.fsky(ft, c))[:, :1] for c in B.CAUSES}; S = B.samples(L); full = lambda M, R, idx=None, mask=S[0]: B.fine(B.ten(M, R, sg, mask, idx).reshape(10, 29, len(B.SN)))
R = B.residuals(L, L.logV, B.A0[ft]); n = full(L, R); rng = np.random.default_rng(B.seed(ft, "attack")); cal, f = B.calibrate(L, ft, 0, raw, sg)
C0 = B.redraws(L, [r[:, B.S0:B.S0 + 1] for r in R], sg, S[0], rng); ra = np.maximum(1, np.sqrt(np.diag(C0) / np.diag(cal["Cr"]))); ex = cal["Cr"] * np.outer(ra, ra) - cal["Cr"]; K = B.ready(cal, ex); ln = B.lines(f, cal, ex, rng); o = B.judge(n, K)
def say(tag, o, ln): P(f"  {tag:<46}" + " | ".join(f"{q}: {B.word(o[q], ln[q]['hi'], ln[q]['lo']):<11} M {o[q]['M']:6.1f} {o[q]['at'][0]:<5} k {o[q]['at'][1]:.2f} s {o[q]['at'][2]:+.2f} (> {ln[q]['hi']:.1f} / < {ln[q]['lo']:.1f}) best {o[q]['best']:.1f} none {o[q]['none']:.1f} loss {o[q]['loss']:.1f}" for q in Q), flush=True)
P(f"==== {ft} ===="); say("as read", o, ln)
P("0. share of skies with outer stars whose M is at least the measured one (scatter as measured)")
w_, U_ = np.linalg.eigh(ex); root = U_ * np.sqrt(np.maximum(w_, 0)); MS = {c: np.array([[B.judge(m + (root @ rng.normal(size=10))[:, None, None, None], K)[q]["M"] for q in Q] for m in f[c]]) for c in ("RISE", "STEP2", "STEP3", "RISEw", "STEP2w", "STEP3w", "loss", "lossweak")}
for a, q in enumerate(Q): P(f"  {q}: ", {c: round(float((v[:, a] >= o[q]["M"]).mean()), 3) for c, v in MS.items()})
P("1. which numbers carry it (lines worked out again each time)")
for tag, u in dict(slopes_only=B.KEEP["slopes"], levels_only=B.KEEP["levels"], edge_only=np.arange(4), edge_level_and_gas=np.array([0, 1]), no_edge_level=np.delete(np.arange(10), 0), no_levels_edge_mid=np.delete(np.arange(10), [0, 4]), no_mass_slopes=np.delete(np.arange(10), [2, 6, 9]), no_star_factor=np.arange(7), no_reach=np.delete(np.arange(10), 3), no_mid=np.delete(np.arange(10), [4, 5, 6])).items(): say(tag, B.judge(n, B.ready(cal, ex, u)), B.lines(f, cal, ex, rng, u))
P("2. what each shape says at the edge where the trend is gone (dex less zero: " + ", ".join(B.NAMES) + ")")
d = n - cal["z"]
for i, s in enumerate(B.SHAPES):
    for w in (0., -.3, -.6):
        j = int(np.argmin(abs(B.SF - w))); k = np.where((abs(d[1, i, :, j]) <= K["sd"][i]) & (np.arange(B.NKF) > 0))[0]
        if len(k): a = k[0]; P(f"  {s:<5} s {w:+.1f}: gone from k = {B.KF[i, a]:.2f}  " + "".join(f"{v:8.3f}" for v in d[:, i, a, j]))
        else: a = int(np.argmin(abs(d[1, i, :, j]))); P(f"  {s:<5} s {w:+.1f}: never gone; nearest k = {B.KF[i, a]:.2f}  " + "".join(f"{v:8.3f}" for v in d[:, i, a, j]))
P("3. a common error that would have to be there: all outside speeds listed too slow by d dex (edge and 0.7 ring alike, inside right)")
for q in (.02, .04, .06, .08, .10, .12):
    m = n.copy(); m[0] += q; m[4] += q; say(f"d = {q:.2f}", B.judge(m, K), ln)
P("   shared errors twice and three times as large (lines worked out again)")
for q in (2, 3): e2 = ex + (q * q - 1) * cal["Cs"]; say(f"shared errors x {q}", B.judge(n, B.ready(cal, e2)), B.lines(f, cal, e2, rng))
P("4. one disc at a time (lines as read)")
J = np.where(S[0])[0]; v = []
for a in J: x = B.judge(full(L, R, J[J != a]), K); v.append([x["record"]["M"], x["free"]["M"], x["record"]["trend"]] + [["DO IT", "CANNOT TELL", "NO TREND", "DO NOT"].index(B.word(x[q], ln[q]["hi"], ln[q]["lo"])) for q in Q])
v = np.array(v)
for a, q in enumerate(Q): w = np.argsort(abs(v[:, a] - o[q]["M"]))[::-1][:4]; P(f"  {q}: M without one disc runs {v[:, a].min():.1f} to {v[:, a].max():.1f}; largest movers", [(str(L.name[J[b]]), round(float(v[b, a] - o[q]['M']), 1)) for b in w], "; words", {t: int((v[:, 3 + a] == b).sum()) for b, t in enumerate(["DO IT", "CANNOT TELL", "NO TREND", "DO NOT"])})
P("5. other ways to read (lines as read; only the measured side changes)")
for p in (.12, .5): B.PRIOR = p; say(f"prior on each disc's stars {p:.2f} dex", B.judge(full(L, B.residuals(L, L.logV, B.A0[ft])), K), ln)
B.PRIOR = .25; hv = L.erel[-L.n:] < .06; say(f"edges with speed error under 14 per cent ({int(hv.sum())})", B.judge(full(L, R, None, hv), K), ln)
hs = np.bincount(L.dsc[:L.ni], minlength=L.n) >= 3; say(f"three inner rings or more ({int(hs.sum())})", B.judge(full(L, R, None, hs), K), ln)
P("6. gas-poor, middle, gas-rich third at the edge: median miss (dex) with listed stars, s = 0; and at each question's best place")
T = np.digitize(L.x, np.percentile(L.x, (33.3, 66.7)))
P("  listed stars:", [round(float(np.median(R[0][T == a, B.S0])), 3) for a in range(3)])
for q in Q: sh, k, s = o[q]["at"]; i = B.SHAPES.index(sh); a = int(np.argmin(abs(B.KN[i] - k))); b = int(np.argmin(abs(B.SN - s))); r = R[0][:, B.place(i, a) * len(B.SN) + b]; P(f"  {q}: nearest worked place {sh} k {B.KN[i, a]} s {B.SN[b]}:", [round(float(np.median(r[T == c])), 3) for c in range(3)])
