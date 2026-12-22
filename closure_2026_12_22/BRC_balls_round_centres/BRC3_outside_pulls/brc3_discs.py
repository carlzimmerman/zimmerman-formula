"""BRC3 step 3: 3,968 straight discs against balls round the centre. nice -n 10 python3 -W ignore -B brc3_discs.py control | weight | main | mutate -> brc3_discs_<mode>.out. Rules: CANDIDATES.md sections 2, 5, 6.
control: SYN14's own forecast and the quick look's vector sum come back. weight: which discs carry the forecast (writes heavy.npy). main: real balls. mutate: T2 pulls stars and gas only; the word must change, exit 1.
SYN14's likelihood, sign flips and cut on discs its halo could not hold are its own code, read only. A = bend found over forecast; E = larger of likelihood and sign-flip error; distance (0.55 - A)/E, height 0.55/E. The kinder slope counts.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, math, time, io, contextlib, json
import brc3_lib as B, numpy as np
MODE = sys.argv[1]; np.seterr(all="ignore"); HERE = B.HERE; S14 = os.path.join(B.REPO, "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN14_real_discs"); ED = os.path.join(B.REPO, "_external_data", "syn14_warps"); OUT = []; BAD = 0; t0 = time.time(); FEET = B.FEET; SL = (.5, 1.); FL = 1000 if MODE != "weight" else 0
def P(*a): print(*a, flush=True); OUT.append(" ".join(str(q) for q in a))
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
def end(code=None): P(f"[{time.time()-t0:.0f} s] " + ("ALL PASS" if not BAD else f"{BAD} FAIL")); open(os.path.join(HERE, f"brc3_discs_{MODE}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit((BAD > 0) if code is None else code)
def grader(foot):
    """SYN14's own fit for one footing"""
    s = open(os.path.join(S14, "syn14_fit.py")).read(); s = s[:s.index("def fc(run, n")]; s = s.replace('O = open(os.path.join(HERE, f"syn14_fit_{mode}_{foot}.out"), "w")', "O = open(os.devnull, 'w')").replace("mode, foot = sys.argv[1], sys.argv[2]", f"mode, foot = 'mock', '{foot}'"); assert "devnull" in s and "'mock'" in s; g = {"__name__": "g", "__file__": os.path.join(S14, "syn14_fit.py")}; exec(compile(s, "syn14_fit", "exec"), g); return g
GR = {f: grader(f) for f in FEET}; BN = np.load(ED + "/bend.npz"); w, e = GR["canonical"]["data"]("r"); n = len(w); cnt = GR["canonical"]["cnt"]; HELD = {f: GR[f]["held"] for f in FEET}; RES = {}
def line(foot, tag, D, ok=None, sel=None, show=True):
    """D [disc, draw] forecast bend; ok [disc, draw] draws that exist"""
    ok = np.ones_like(D, bool) if ok is None else ok; k = ok.sum(1); D = np.where(ok, D, 0); F = D.sum(1) / np.maximum(k, 1); s = np.sqrt(np.maximum((D ** 2).sum(1) / np.maximum(k, 1) - F ** 2, 0) * np.where(k > 1, k / np.maximum(k - 1, 1), 1)); keep = HELD[foot] & (k > 0) & (True if sel is None else sel); A, er, ef, cen, _ = GR[foot]["fit"](w, e, F, s, keep, FL, np.random.default_rng(14)); E = max(er, ef) if FL else er; o = dict(A=A, E=E, height=.55 / E, dist=(.55 - A) / E, n=int(keep.sum()))
    if show: P(f"   {tag:56s} A {A:+8.3f} +- {E:7.3f} | 0.55 is {o['dist']:5.1f} errors away, {o['height']:5.1f} tall | {o['n']} discs")
    RES[f"{foot}|{tag}"] = o; return o
def word(a, b):
    """word of two slopes: the kinder one counts"""
    q = lambda o: 0 if o["height"] < 3 else 3 if o["dist"] >= 5 else 2 if o["dist"] >= 3 else 1; k = min(q(a), q(b)); return ("NO POWER", "HOLDS", "STRAINED", "RULED OUT")[k]
P(f"BRC3 discs, {MODE}. {n} real edge-on discs (SYN14). Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
Q = np.load(os.path.join(B.SC, "quick.npz"))["Q"]                                    # vector sum [disc, foot, X, draw, 3]
if MODE == "control":
    dA = np.load(ED + "/fc_main.npz")["dA"]; want = {"canonical": -.0077, "alt": -.0127}; near = {("canonical", 0): 7.0, ("alt", 0): 7.9, ("canonical", 1): 3.7, ("alt", 1): 4.1, ("canonical", 2): .9, ("alt", 2): 1.2}
    for f, ft in enumerate(FEET):
        P(f"\n[{ft}]"); o = line(ft, "SYN14's own forecast, live halo, slope 0.5", dA[:, :, f, 0] * BN[f"{ft}|0.5|live"][:, None]); ck(abs(o["A"] - want[ft]) < .003, f"SYN14's own forecast comes back: {o['A']:+.4f}, on record {want[ft]:+.4f}")
        for j, X_ in enumerate((1, 10, 100)):
            r = [line(ft, f"quick look, T1 at X = {X_}, slope {g}", Q[:, f, j, :, 0] * BN[f"{ft}|{g}|live"][:, None]) for g in SL]; d = min(q["dist"] for q in r); ck(abs(d - near[ft, j]) < .4, f"quick look comes back at X = {X_}: 0.55 is {d:.1f} errors away on the kinder slope, on record {near[ft, j]}")
        r = line(ft, "turned by 90 degrees, T1 at X = 1, slope 0.5", Q[:, f, 0, :, 1] * BN[f"{ft}|0.5|live"][:, None]); ck(abs(r["A"]) < 3 * r["E"], "a forecast turned by 90 degrees finds nothing")
    json.dump(RES, open(os.path.join(HERE, "brc3_discs_control.json"), "w"), indent=1); end()
if MODE == "weight":
    W = np.zeros(n); IN = np.zeros(n, bool)
    for f in range(2):
        s2 = np.nanpercentile(np.abs(w - np.nanmedian(w)), 68) ** 2 + e ** 2
        for j, X_ in enumerate((1, 10, 100)): D = Q[:, f, j, :, 0] * BN[f"{FEET[f]}|0.5|live"][:, None]; v = D.mean(1) ** 2 / (s2 + D.var(1)); v = np.where(np.isfinite(v) & HELD[FEET[f]], v, 0); o = np.argsort(-v); m = [int(np.searchsorted(np.cumsum(v[o]) / v.sum(), q)) + 1 for q in (.5, .9)]; W = np.maximum(W, v / v.sum()); IN[o[:m[1]]] = True; P(f"[{FEET[f]}] T1 at X = {X_}: half of the vector sum's weight is in {m[0]} discs, 90 per cent in {m[1]}")
    h = np.where(IN)[0]; h = h[np.argsort(-W[h])]; r = np.random.default_rng(3).choice(n, 300, replace=False); r = r[~np.isin(r, h)]; k = np.concatenate([np.arange(len(h)) / len(h), np.arange(len(r)) / len(r)]); hv = np.concatenate([h, r])[np.argsort(k, kind='stable')]; np.save(os.path.join(B.SC, "heavy.npy"), hv); P(f"in any of these lists: {len(h)}; with 300 at random {len(hv)} (heavy.npy, heaviest first, the random ones strewn in)"); end()
C = np.load(os.path.join(B.SC, "bend3.npz"))["C"]; Z = np.load(os.path.join(B.SC, "pull.npz")); A1, A2, ok = Z["A1"], Z["A2"], Z["done"]                                                             # pulls [disc, draw, foot, case, 1 + 7, 3]
from brc3_bend import Mb
LAY = np.stack([B.gauss(m)[0] for m in Mb]); LAY = LAY / LAY.sum(1, keepdims=True)                                       # share of each layer in the cold halo
def lay(a, f, g, kind): return np.einsum("idk,ik->id", a[:, :, f, :, 0], C[f, g, kind])            # layered: a [disc, draw, foot, 1 + 7, 3]
def harsh(a, f, g, ax=0): return (a[:, :, f, 0, ax] - np.einsum("idk,ik->id", a[:, :, f, 1:, ax], LAY)) * BN[f"{FEET[f]}|{SL[g]}|live"][:, None]
MUT = MODE == "mutate"
if MUT: A2 = A2.copy(); A2[:, :, :, :, 1:] = 0; P("MUTATE: T2 pulls stars and gas only, its pull on cold layers set to zero")
P(f"draws per disc: {dict(zip(*[v.tolist() for v in np.unique(ok.sum(1), return_counts=True)]))}; failed peak searches {int(Z['bad'].sum())}; mean bodies per draw {Z['nb'][ok].mean():.0f}"); W_ = {}
pc = lambda x: "(16, 50, 84, 99 per cent) " + " ".join("%.1e" % v for v in np.percentile(x, [16, 50, 84, 99]))
for f, ft in enumerate(FEET):
    P(f"\n== [{ft}]"); a2 = A2[:, :, :, 0]; m2 = np.linalg.norm(a2[:, :, f, 0], axis=2)[ok]; d2 = a2[:, :, f, :1] - np.einsum("idkx,ik->idx", a2[:, :, f, 1:], LAY)[:, :, None]; P(f"   size of the pulls, m/s^2: T1 on the disc at X = 100 {pc(np.linalg.norm(A1[:, :, f, 2, 0], axis=2)[ok])}; T2 on the disc {pc(m2)}; T2 on the disc less on its halo {pc(np.linalg.norm(d2[:, :, 0], axis=2)[ok])}; bent law of SYN14 for scale {pc(np.linalg.norm(np.load(ED+'/fc_main.npz')['dA'][:, :, f], axis=2))}")
    b1, b2 = (np.where(ok, d, 0).sum(1)[ok.any(1)] / ok.sum(1)[ok.any(1)] for d in (lay(A1[:, :, :, 2], f, 0, 0), lay(a2, f, 0, 1))); bh = np.where(ok, harsh(a2, f, 0), 0).sum(1)[ok.any(1)] / ok.sum(1)[ok.any(1)]; r_ = np.linalg.norm(d2[:, :, 0], axis=2)[ok] / np.maximum(m2, 1e-30)
    P(f"   T2's pull on the disc less on its halo, over T2's pull on the disc {pc(r_)}. Bend, median of |mean over draws| (slope 0.5, live): T1 at X = 100 {np.median(np.abs(b1)):.1e}, T2 layered {np.median(np.abs(b2)):.1e}, T2 harsh {np.median(np.abs(bh)):.1e}; mean of the largest tenth {np.sort(np.abs(b1))[-len(b1)//10:].mean():.1e}, {np.sort(np.abs(b2))[-len(b2)//10:].mean():.1e}, {np.sort(np.abs(bh))[-len(bh)//10:].mean():.1e}")
    def two(tag, D): r = [line(ft, f"{tag}, slope {g}", D(j), ok) for j, g in enumerate(SL)]; W_[ft, tag] = word(*r); P(f"   -> {tag}: {W_[ft, tag]} (kinder: {min(q['dist'] for q in r):.1f} errors away, heights {r[0]['height']:.1f} and {r[1]['height']:.1f})"); return r
    for j, X_ in enumerate((1, 10, 100)): two(f"T1 alone, X = {X_}, real balls", lambda g, j=j: lay(A1[:, :, :, j], f, g, 0))
    two("T1 alone, X = 1, pull on the disc only, vector sum", lambda g: Q[:, f, 0, :, 0] * BN[f"{ft}|{SL[g]}|live"][:, None]); two("T1 alone, X = 1, pull on the disc only, real balls", lambda g: A1[:, :, f, 0, 0, 0] * BN[f"{ft}|{SL[g]}|live"][:, None])
    for j, X_ in ((1, 10), (2, 100)): two(f"T1 alone, X = {X_}, pull on the disc only, vector sum", lambda g, j=j: Q[:, f, j, :, 0] * BN[f"{ft}|{SL[g]}|live"][:, None]); two(f"T1 alone, X = {X_}, pull on the disc only, real balls", lambda g, j=j: A1[:, :, f, j, 0, 0] * BN[f"{ft}|{SL[g]}|live"][:, None])
    two("T2 alone, layered", lambda g: lay(a2, f, g, 1)); two("T2 alone, harsh", lambda g: harsh(a2, f, g)); two("BOTH (votes)", lambda g: lay(A1[:, :, :, 2], f, g, 0) + lay(a2, f, g, 1)); two("both, T2 harsh", lambda g: lay(A1[:, :, :, 2], f, g, 0) + harsh(a2, f, g)); two("both, own grip, push even", lambda g: lay(A1[:, :, :, 2] + a2, f, g, 2))
    big = np.where((np.linalg.norm(A1[:, :, :, 2, :1], axis=-1) > np.linalg.norm(a2[:, :, :, :1], axis=-1))[..., None], A1[:, :, :, 2], a2); two("only the larger of the two (information)", lambda g: lay(big, f, g, 0)); two("both, mean inside rho_s (beside)", lambda g: lay(A1[:, :, :, 3], f, g, 0) + lay(A2[:, :, :, 1], f, g, 1))
    r = line(ft, "both, turned by 90 degrees, slope 0.5", np.einsum("idk,ik->id", A1[:, :, f, 2, :, 1], C[f, 0, 0]) + np.einsum("idk,ik->id", a2[:, :, f, :, 1], C[f, 0, 1]), ok); ck(abs(r["A"]) < 3 * r["E"], "a forecast turned by 90 degrees finds nothing")
    for nm, sl in (("alone", cnt == 1), ("pairs to 4", (cnt > 1) & (cnt < 5)), ("groups of 5 or more", cnt >= 5)):
        for j, X_ in ((0, 1), (2, 100)): line(ft, f"T1 X = {X_}, real balls, slope 0.5, {nm}", lay(A1[:, :, :, j], f, 0, 0), ok, sl); line(ft, f"T1 X = {X_}, vector sum, slope 0.5, {nm}", Q[:, f, j, :, 0] * BN[f"{ft}|0.5|live"][:, None], ok, sl)
        line(ft, f"both, slope 0.5, {nm}", lay(A1[:, :, :, 2], f, 0, 0) + lay(a2, f, 0, 1), ok, sl)
    P("   real balls against the vector sum, pull on the disc's stars and gas along its axis:")
    for j, X_ in enumerate((1, 10, 100)):
        x, y = Q[:, f, j, :, 0][ok].astype(float), A1[:, :, f, j, 0, 0][ok].astype(float); c = np.clip; T_ = 5e-12; P(f"      X = {X_:3d}: rms real over vector {math.sqrt((c(y,-T_,T_)**2).mean()/(c(x,-T_,T_)**2).mean()):.2f}; slope of real on vector {(c(x,-T_,T_)*c(y,-T_,T_)).sum()/(c(x,-T_,T_)**2).sum():.2f}; correlation {np.corrcoef(c(x,-T_,T_),c(y,-T_,T_))[0,1]:.2f}; sign agrees, weighted by the vector sum, {np.average(np.sign(x)==np.sign(y),weights=np.abs(c(x,-T_,T_))):.2f}; " + ", ".join(f"{nm} {math.sqrt((c(A1[sl][:, :, f, j, 0, 0][ok[sl]],-T_,T_)**2).mean()/max((c(Q[sl][:, f, j, :, 0][ok[sl]],-T_,T_)**2).mean(),1e-60)):.2f}" for nm, sl in (("alone", cnt == 1), ("pairs", (cnt > 1) & (cnt < 5)), ("groups", cnt >= 5))))
P("\nWORDS: " + "; ".join(f"[{ft}] {W_[ft,'BOTH (votes)']} (T2 harsh {W_[ft,'both, T2 harsh']}, own grip {W_[ft,'both, own grip, push even']})" for ft in FEET)); json.dump(dict(RES=RES, WORDS={f"{a}|{b}": v for (a, b), v in W_.items()}), open(os.path.join(HERE, f"brc3_discs_{MODE}.json"), "w"), indent=1)
if MUT:
    M = json.load(open(os.path.join(HERE, "brc3_discs_main.json")))["WORDS"]; ch = all(M[f"{ft}|BOTH (votes)"] != W_[ft, "BOTH (votes)"] for ft in FEET); P("MUTATE: " + ("words changed on both footings, exit 1" if ch else "NOT CHANGED on both footings: the test is blind")); end(1 if ch else 0)
end()
