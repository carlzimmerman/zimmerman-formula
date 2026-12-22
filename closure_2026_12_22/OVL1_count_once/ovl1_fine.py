"""OVL1, light, section 14 of FROZEN_CRITERIA_LIGHT.md: the lens word of the fourth version from fine boxes. Uses the functions of ovl1_placed.py unchanged.
python3 ovl1_fine.py cell43 FOOT SEED | zoom FOOT SEED WAVE [192]   (runs, into cache_light/placed);   python3 ovl1_fine.py [MUTATE]   (grade: ovl1_fine[_MUTATE].out/.json)"""
import sys, os
ARGS = sys.argv[1:]; sys.argv = ["ovl1_placed.py"]; HERE_ = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE_, "ovl1_placed.py")).read(); F_ = os.path.join(HERE_, "ovl1_placed.py")
def cut(a, b): i = src.index(a); j = src.index(b, i); return src[i:j]
def change(s, o, n): assert s.count(o) == 1, (s.count(o), o); return s.replace(o, n)
head = src[:src.index('P(f"OVL1 light, fourth version')]; exec(compile(head.replace("os.path.abspath(__file__)", repr(F_)), "ovl1_placed.py", "exec"))
# the second set: other galaxies of the same solves, and the cell test; only the random start and the name of the file differ from zoom()
z2 = change(change(cut("def zoom(", "\ndef get("), "+ int(1e4 * float(wave)))", "+ int(1e4 * float(wave)) + (500000 if N == 128 else 0))"), 'f"zoom_{foot}_{seed}_{wave}_long.json"', 'f"zoom{2 if N == 128 else 192}_{foot}_{seed}_{wave}_long.json"').replace("def zoom(", "def zoom_new(")
exec(compile(z2, "zoom_new", "exec"))
if ARGS and ARGS[0] == "cell43": solve(ARGS[1], 40.0, int(ARGS[2]), 0.3, "rms", 43); sys.exit(0)
if ARGS and ARGS[0] == "zoom": zoom_new(ARGS[1], int(ARGS[2]), ARGS[3], N=int(ARGS[4]) if len(ARGS) > 4 else 128); sys.exit(0)
MUT = "MUTATE" in ARGS; OUT.clear(); BAD.clear(); RES.clear()
P(f"OVL1 light, section 14: what is left of the law round 48 isolated galaxies per footing, in fine boxes, and the isolated lenses{' MUTATE (q = 1 / formula: nothing taken away)' if MUT else ''}. Not blind. The word of sections 12 and 13 stays NOT EVALUABLE. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED\n\n== Known answers")
def Sbox(f, L, N, r0=1.0):
    t = np.zeros(2)
    for q in (11, 12): T = get(f, L, q, 0.3, "rms", N); mb = np.array(T["mb"]); ok = (mb >= 1.5e10) & (mb <= 2e11); x0 = alone(mb[ok], np.array(T["m200"])[ok], 0.3, f)[2]; i = int(np.argmin(abs(RAD - r0))); t += (np.array(T["X"])[ok][:, i].sum(), x0[:, i].sum())
    return t[0] / t[1]
s = {f: (Sbox(f, 40, 43), Sbox(f, 120, 128)) for f in A0}
check("F1", all(abs(a - b) < 0.05 for a, b in s.values()), "same cell (0.93 Mpc), S at 1 Mpc round centrals of 1.5e10 to 2e11 Msun, 40 and 120 Mpc boxes: " + "; ".join(f"{f} {a:.3f}, {b:.3f}" for f, (a, b) in s.items()))
RI = (RAD >= 0.2) & (RAD <= 2.8); RQ = RAD[RI]; W2 = "0.5625"
def boxes(f, pre): return {(q, w): json.load(open(os.path.join(C, f"{pre}_{f}_{q}_{w}_long.json"))) for q, w in LENS if os.path.exists(os.path.join(C, f"{pre}_{f}_{q}_{w}_long.json"))}
def sums(f, G_):
    """summed extra pull of these boxes and of the formula with the pulls measured there, a0"""
    mb, m2, X, ev, pv = (np.array([g[k] for g in G_]) for k in ("mb", "m200", "X", "ev", "pv")); b, c, x0 = alone(mb, m2, 0.3, f); return X.sum(0)[RI], fchunk(b, c, ev, pv).sum(0)[RI], x0.sum(0)[RI]
d = {}
for f in A0: a = json.load(open(os.path.join(C, f"zoom192_{f}_11_{W2}_long.json"))); b = boxes(f, "zoom")[(11, W2)]; assert [q["mb"] for q in a] == [q["mb"] for q in b]; (xa, _, x0), (xb, _, _) = sums(f, a), sums(f, b); d[f] = np.where((RQ >= 0.25) & (RQ <= 2.0), (xa - xb) / x0, 0)
check("F2", all(np.abs(v).max() < 0.10 for v in d.values()), "cells of 0.04 against 0.06 Mpc, three galaxies per footing, extra pull over the pull alone, largest change from 0.25 to 2 Mpc: " + "; ".join(f"{f} {v[np.argmax(np.abs(v))]:+.3f}" for f, v in d.items()))
for f in A0: P(f"     [{f}] the change at " + " ".join(f"{r:.2f}" for r in RQ) + " Mpc: " + " ".join(f"{v:+.3f}" for v in d[f]))
kr = np.array([0.3, 0.5, 1.0]); Rk = lambda f, L, N: np.mean([np.interp(np.log(kr), np.log(get(f, L, q, 0.3, "rms", N)["k"]), get(f, L, q, 0.3, "rms", N)["R"]) for q in (11, 12)], 0); r4 = {f: (Rk(f, 40, 43), Rk(f, 120, 128)) for f in A0}; F4 = all(np.abs(a / b - 1).max() < 0.05 for a, b in r4.values())
P(f"{'PASS' if F4 else 'FAIL'} F4 (section 15): R at k 0.3, 0.5, 1 per Mpc, 40 and 120 Mpc boxes at the same cell: " + "; ".join(f"{f} " + " ".join(f"{v:.3f}" for v in a) + " and " + " ".join(f"{v:.3f}" for v in b) for f, (a, b) in r4.items()))
SS = {}
for f in A0: _a, _b, _, _c, _d = stack(f, LENS, True); SS[f, True] = (_a, _b, _c, _d)
part = cut('s = open(os.path.join(HERE, "ovl1_where.py"))', "LW = {}; say ="); exec(compile(part.replace("os.path.abspath(__file__)", repr(F_)), "lens part", "exec"))
base = table
klass_ = lambda d, rob: "EXCLUDED" if d >= 9 and min(rob) >= 9 else "TENSION" if d >= 4 else "CONSISTENT" if d < 4 and max(rob) < 9 else "NOT DIAGNOSTIC"      # section 12, as in ovl1_light.py
word = lambda n: "KEPT" if n == 6 else "PARTLY" if n >= 3 else "LOST"
def line_(f, q, scale=1.0):
    """six set-ups and G11a with formula x q(r)"""
    global table
    w = np.interp(np.log(RG / 1e3), np.log(RQ), q)[None]; table = lambda f_, iso, hl, sc=1.0: np.clip(base(f_, iso, hl, sc) * w, 0, 1); out = lenses(f, True, True, how="formula", scale=scale); table = base; return out
say = lambda q: ", ".join(f"{v:.1f}" for v in q[0]) + f" ({sum(v <= 30.58 for v in q[0])} of 6 pass); G11a {q[1]:.0f}"; n_ = lambda q: sum(v <= 30.58 for v in q[0]); LAST = {}
P("\n== q(r) = extra pull in the fine boxes over the formula's, and the lenses (line 30.58; G11a 73.68)\nr, Mpc              " + " ".join(f"{r:6.2f}" for r in RQ))
for f in A0:
    B1, B2 = boxes(f, "zoom"), boxes(f, "zoom2"); seen = {(k, round(g["mb"])) for k, v in B1.items() for g in v}; G1 = {k: list(v) for k, v in B1.items()}; G2 = {k: [g for g in v if (k, round(g["mb"])) not in seen] for k, v in B2.items()}; al = lambda *D_: [g for D in D_ for v in D.values() for g in v]
    both = {k: G1.get(k, []) + G2.get(k, []) for k in LENS}; X, Fm, x0 = sums(f, al(both)); q = X / Fm; jk = np.array([(lambda t: t[0] / t[1])(sums(f, al({a: v for a, v in both.items() if a != k}))) for k in LENS]); er = np.sqrt((len(LENS) - 1) / len(LENS) * ((jk - jk.mean(0)) ** 2).sum(0))
    if MUT: q = x0 / Fm
    P(f"[{f}] {len(al(both))} galaxies, median pull of the web {np.median([np.linalg.norm(g['ev']) for g in al(both)]):.4f} a0\n  left, fine boxes  " + " ".join(f"{v:6.2f}" for v in X / x0) + "\n  left, formula     " + " ".join(f"{v:6.2f}" for v in Fm / x0) + "\n  q                 " + " ".join(f"{v:6.2f}" for v in q) + "\n  its error         " + " ".join(f"{v:6.2f}" for v in er))
    best, kind = line_(f, q), line_(f, np.maximum(q, 1)); wd = [word(n_(v)) for v in (best, kind)]; LAST[f] = "NOT EVALUABLE" if BAD else wd[0] if wd[0] == wd[1] else f"BETWEEN {wd[0]} AND {wd[1]}"
    P(f"[{f}] best line, formula x q:            {say(best)}: {wd[0]}\n[{f}] kindest line, formula x max(q, 1): {say(kind)}: {wd[1]}")
    h1, h2 = (line_(f, (lambda t: t[0] / t[1])(sums(f, al(g)))) for g in (G1, G2)); same = word(n_(h1)) == word(n_(h2)); P(f"{'PASS' if same else 'FAIL'} F3 [{f}]: first set {n_(h1)} of 6, second set {n_(h2)} of 6"); LAST[f] += "" if same or BAD else " (FRAGILE)"
    P(f"[{f}] beside the word: q less its error {say(line_(f, np.maximum(q - er, 0)))}; q plus its error {say(line_(f, q + er))}\n[{f}]   web's pulls x 0.9: best {say(line_(f, q, 0.9))}; kindest {say(line_(f, np.maximum(q, 1), 0.9))}")
    P(f"[{f}] SECTION 14, lens advantage: {LAST[f]}"); RES[f] = dict(word=LAST[f], q=q, err=er, r=RQ, best=best, kindest=kind, left=X / x0, formula=Fm / x0)
P("\n== Section 15: shear, Planck and the door, read off ovl1_placed.json"); g_ = json.load(open(os.path.join(HERE, "ovl1_placed.json"))); t_ = open(os.path.join(HERE, "ovl1_placed.out")).read(); old_ok = all(f"PASS {k}:" in t_ for k in ("P1", "P2", "P3", "P5")) and float(t_.split("R below k 5 within ")[1].split(",")[0]) < 0.05; miss_ = json.load(open(os.path.join(HERE, "ovl1_settled.json")))
for f in A0:
    q2 = [g_[f"{k}|{f}"] for k in ("even", "shear")]; w2 = [klass_(v["d"], list(v["robust"].values())) for v in q2]; pl = all(v["passes"] for v in q2); door = "NOT EVALUABLE" if not (old_ok and F4) else "OPEN" if not miss_[f]["missed"] and pl and w2 == ["CONSISTENT"] * 2 else "AJAR" if not miss_[f]["missed"] and pl and "EXCLUDED" not in w2 else "CLOSED"; RES[f"door|{f}"] = dict(door=door, shear=w2, d=[v["d"] for v in q2], planck=[v["planck"] for v in q2])
    P(f"[{f}] " + "; ".join(f"{n}: d {v['d']:+.1f}, robust tests up to {max(v['robust'].values()):+.1f}, {w}, Planck {100 * (v['planck'] - 1):+.1f} per cent" for n, v, w in zip(("spread evenly", "in galaxies"), q2, w2)) + f" -> SECTION 15, door {door} (after two failed checks, not blind)")
RES["words"] = LAST; t = "_MUTATE" if MUT else ""
P(f"exit {int(bool(BAD))}"); json.dump(RES, open(os.path.join(HERE, f"ovl1_fine{t}.json"), "w"), indent=0, default=lambda v: v.tolist() if hasattr(v, "tolist") else float(v)); open(os.path.join(HERE, f"ovl1_fine{t}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(int(bool(BAD)))
