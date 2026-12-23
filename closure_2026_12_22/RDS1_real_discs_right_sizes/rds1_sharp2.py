"""RDS1, addendum A3: the sharper disc test with the tables held fixed and the truth behind them drawn. Uses the table of bends, the likelihood and the statistic of rds1_sharp.py (committed; run unedited up to its forecasts).
python3 -B rds1_sharp2.py run   <foot> <halo> <live1|live2> <S|P> [h slope err [x1|i|plant]]  -> rds1_sharp2_*.out ; plant = control: a bend of the table's size on the real sky, must not be ruled out
                          check <foot> <halo> <live1|live2>                                  -> rds1_sharp2_check_*.out ; made-up skies only: truth first, then a table with errors
                          word  <foot>                                                      -> rds1_sharp2_word_<foot>.out ; joins the runs ; RDS1_MUTATE=1 grades the real sky with a true bend put into it (the plant runs; table and c5) by the same lines: must give neither RULED OUT nor STRAINED (exit 1)
halo = table, c1 .. c5. Rules: FROZEN_CRITERIA_ADDENDUM_3.md. Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
import sys, os, json, time, re, glob; import numpy as np; t0 = time.time(); HERE = os.path.dirname(os.path.abspath(__file__)); mode, foot = sys.argv[1:3]; L = []; MUT = os.environ.get("RDS1_MUTATE") == "1"
def P(*a): s = " ".join(map(str, a)); L.append(s); print(s, flush=True)
def save(fn): open(os.path.join(HERE, fn), "w").write("\n".join(L) + "\n")
if mode == "word":
    XD = os.path.join(HERE, "..", "..", "_external_data", "rds1"); J = lambda *k: json.load(open(os.path.join(XD, "sharp2_" + "_".join(map(str, k)) + ".json"))); RK = {"NO POWER": 0, "NOT DECIDED": 0, "STRAINED": 1, "RULED OUT": 2, "NOT USABLE": 3}
    def grade(q): return "NOT USABLE" if not q["usable"] and not MUT else "NO POWER" if q["power"] < 3 else "RULED OUT" if q["z"] >= 5 and q["top"] == 0 else "STRAINED" if q["z"] >= 3 else "NOT DECIDED"
    def kindest(halo, *rest): c = [(RK[grade(q)], q["z"], grade(q), md, rd, q) for md in ("live1", "live2") for rd in "SP" for q in [J(foot, halo, md, *(rest[:3] or (0.2, 0.5, 1.0)), rd, *(rest[3:] or (("plant",) if MUT else ())))]]; return min(c, key=lambda x: x[:2])
    show = lambda k: f"{k[2]} ({k[3]}, reading {k[4]}: {k[1]:.1f} errors from the skies with 0.55 of the bend, {k[5]['z1']:.1f} from those with all of it; power {k[5]['power']:.1f}; T real {k[5]['T']:+.1f})"
    P(f"RDS1 sharper test, words, {foot}{' MUTATED' if MUT else ''}. Least allowed bend 0.55 of the forecast; kindest of two live halos and two readings"); HS = ("table", "c5") if MUT else ("table", "c1", "c2", "c3", "c4", "c5"); H_ = {h: kindest(h) for h in HS}
    for h, k in H_.items(): P(f"{h:6s}: {show(k)}")
    if MUT: top_ = {h: max(grade(J(foot, h, md, 0.2, 0.5, 1.0, rd, "plant")) in ("RULED OUT", "STRAINED") for md in ("live1", "live2") for rd in "SP") for h in HS}; P(f"MUTATED, {foot}: a sky with a true bend is called strained or ruled out: {top_}"); save(f"rds1_sharp2_word_{foot}_MUTATE.out"); sys.exit(0 if any(top_.values()) else 1)
    kc = min((H_[f"c{i}"] for i in range(1, 6)), key=lambda x: x[:2]); at = [f"c{i}" for i in range(1, 6) if H_[f"c{i}"] is kc][0]; W1, W2 = H_["table"][2], kc[2]
    for nm, h, W in (("WORD A (the table's halos)", "table", W1), (f"WORD B (TTG1's written theory, kindest amount {at})", at, W2)):
        att = {}
        for lab, r in (("height 0.1", (0.1, 0.5, 1.0)), ("height 0.3", (0.3, 0.5, 1.0)), ("slope 1", (0.2, 1.0, 1.0)), ("table errors x 1.5", (0.2, 0.5, 1.5)), ("strongest 1 per cent out", (0.2, 0.5, 1.0, "x1")), ("i band", (0.2, 0.5, 1.0, "i"))):
            try: att[lab] = kindest(h, *r)
            except FileNotFoundError: P(f"   {lab}: not run")
        [P(f"   {h}, {lab}: {show(k)}") for lab, k in att.items()]; fr = [lab for lab in ("table errors x 1.5", "strongest 1 per cent out", "i band") if lab in att and att[lab][2] != W]; P(f"{nm}, {foot}: {W}{' [FRAGILE: changes with ' + ', '.join(fr) + ']' if fr else ''}")
    save(f"rds1_sharp2_word_{foot}{'_MUTATE' if MUT else ''}.out"); sys.exit(0)
halo, md = sys.argv[3:5]; a_ = sys.argv[5:]; RD = a_[0] if mode == "run" else "S"; ex = a_[1:4] if len(a_) >= 4 else ["0.2", "0.5", "1.0"]; cut = a_[4] if len(a_) > 4 else ""
src = open(os.path.join(HERE, "rds1_sharp.py")).read(); src = src[:src.index("def errs(rng, n):")] + src[src.index("def blur(u):"):src.index("def forecasts(")] + src[src.index("class Sky:"):src.index('if mode == "mock":\n    c0')]
g_ = {"__name__": "sharp", "__file__": os.path.join(HERE, "rds1_sharp.py")}; old = sys.argv; sys.argv = ["x", "mock" if mode == "check" else "real", foot, halo, md] + (["0", "1"] if mode == "check" else ["1"]) + ex + ([cut] if cut in ("x1", "i") else []); exec(compile(src, "rds1_sharp", "exec"), g_); sys.argv = old
globals().update({k: g_[k] for k in "math w e wi ei tr med siz tb ob ix o rk nd k B0 S0 blur Sky EX NK NS Mb T50 fi h g kept y1 e1 PB".split()})
# DEPARTURES 9: the quadratic in the logs runs away for a few discs of the first live halo; a bend is now held below twice the largest at the 31 sets of errors the table was made from
_r5 = np.random.default_rng(5); _un = np.concatenate([np.zeros((4, 1)), _r5.uniform(-2.2, 2.2, (4, 30))], 1); _co, _po = g_["co"], g_["poly"]; TOPB = np.log(2) + (_po(_un).T @ _co).max(0); HIT = [0, 0]
def blur(u): q = np.einsum("pd,pnd->nd", _co, _po(np.clip(u, -4, 4))); HIT[0] += int((q > TOPB)[:, kept0].sum()); HIT[1] += q.size; return np.exp(np.minimum(q, TOPB))
kept0 = np.asarray(g_["k"], bool)
def lam(sd, spread): return max(1 - (EX * sd / spread) ** 2, 0.05)
lm = np.log10(Mb); cm = np.polyfit(lm, np.log10(T50), 1); dm, ds = lm - lm.mean(), np.log10(T50) - np.polyval(cm, lm); LM, LS = lam(0.2, dm.std()), lam(0.1, ds.std())
s6, o1 = siz[ix], ob.mean(1); u6 = s6 > 0; ed = np.quantile(s6[u6], [0, 0.25, 0.5, 0.75, 1]); mid, sb, vo, ve = [], [], [], []
for a, b in zip(ed[:-1], ed[1:]): q = u6 & (s6 >= a) & (s6 <= b); wt = 1 / s6[q] ** 2; mid.append(np.median(s6[q])); sb.append((tb[q] * o1[q] * wt).sum() / (tb[q] ** 2 * wt).sum()); vo.append((tb[q] ** 2 * wt).mean()); ve.append(((o1[q] - sb[-1] * tb[q]) ** 2 * wt).mean())
at = lambda y, x: np.interp(np.log(np.maximum(x, 1e-20)), np.log(mid), y); sb, vo, ve = map(np.array, (sb, vo, ve)); ve = np.minimum(EX ** 2 * ve, 0.9 * vo)
# the tables are observed pulls, so their spread vo holds the errors ve: true spread vt = (vo - ve) / sb^2, slope of the true pull on the table's lb = (1 - ve / vo) / sb, left over sqrt(vt ve / vo)
vt = (vo - ve) / sb ** 2; lb = (1 - ve / vo) / sb; sl = np.sqrt(vt * ve / vo); ro = np.where(u6, (o1 - at(sb, s6) * tb) * np.sign(tb) / np.where(u6, s6, 1), 0) * EX; rt = ro / np.sqrt(at(ve, s6)); rt = rt * (np.abs(rt) < 6); lE, sE, sB = at(lb, siz), at(sl, siz), at(sb, siz); assert max(np.abs(rt).max(), np.abs(ro).max()) < 10
def donors(rng, n): return o[np.clip(rk + rng.integers(-20, 21, (n, nd)), 0, len(o) - 1)]
def truth(rng, n, P0, um, us, rd):
    """n draws of the truth behind a table: pulls [n, disc] from the table's draws P0 [disc, 24]; errors [4, n, disc] in units of the error, relative to the table; um, us: how far the table's mass and size lie from the average"""
    d = rng.integers(0, 24, (n, nd)); s_ = np.sign(P0.mean(1)); a = lE * P0[np.arange(nd), d] + sE * rt[donors(rng, n)] * siz * s_; z = EX * rng.normal(size=(4, n, nd))
    if rd == "S": z[0] = -(1 - LM) * um / 0.2 + math.sqrt(LM) * z[0]; z[1] = -(1 - LS) * us / 0.1 + math.sqrt(LS) * z[1]
    return a, z
tag = f"{foot}_{halo}_{md}_{h}_{g}_{EX}"; hw = lambda v: max(v.std(ddof=1), 0.5 * np.diff(np.percentile(v, [16, 84]))[0])
if mode == "check":
    c0 = np.median(w); GA = np.array([0, 0.4, 0.7, 1.0, 1.3, 1.7]); out = {}
    for r in range(20):
        rng = np.random.default_rng([61, fi, len(halo), r]); a1, z1 = truth(rng, 1, tr, dm, ds, "S"); a1, z1 = a1[0], z1[:, 0]; bt = a1 * blur(z1[:, None])[0]; er = EX * rng.normal(size=(2, nd)); zo = np.array([z1[0] + er[0], z1[1] + er[1], 0 * er[0], 0 * er[0]]); Po = tr - tr.mean(1)[:, None] + (sB * a1 + ro[donors(rng, 1)[0]] * siz * np.sign(a1))[:, None]; y0 = (w - c0) * rng.choice([-1, 1], nd)
        for rd in "SP":
            a, z = truth(rng, NK, Po, dm + 0.2 * zo[0], ds + 0.1 * zo[1], rd); G = (a * blur(zo[:, None] + z)).T; kk = kept(G)
            for A in (0.0, 1.0): sk = Sky(y0 + A * bt, e, G, kk); f = np.array([sk.best(x) for x in GA]); j = min(max(int(f.argmin()), 1), len(GA) - 2); q = np.polyfit(GA[j-1:j+2], f[j-1:j+2], 2); out.setdefault((rd, A), []).append((np.clip(-q[1] / (2 * q[0]), 0, 2) if q[0] > 0 else GA[f.argmin()], 2 * (f[0] - f[3])))
    P(f"RDS1 sharper test, check the other way round, {tag}: 20 skies; share of the table kept in reading S: mass {LM:.2f}, size {LS:.2f}; true pull on the table's {np.round(lb, 2)}, left over {np.round(sl, 2)}")
    for (rd, A), v in out.items(): v = np.array(v); P(f"{'' if rd == 'P' or A == 0 else 'PASS ' if 0.85 <= v[:, 0].mean() <= 1.15 else 'FAIL '}reading {rd}, true A {A:.0f}: found {v[:, 0].mean():.2f} +- {v[:, 0].std(ddof=1)/20**0.5:.2f} (scatter {v[:, 0].std(ddof=1):.2f}); T at 1 {-v[:, 1].mean():+.1f} +- {v[:, 1].std(ddof=1):.1f}")
    P(f"[{time.time()-t0:.0f} s]"); save(f"rds1_sharp2_check_{tag}.out"); sys.exit(0)
# DEPARTURES 8: what the check still loses is taken off the bend that must be seen: factor = smallest (found - its error) of reading S over all checks
cf = [float(a) - float(b) for f in glob.glob(os.path.join(HERE, "rds1_sharp2_check_*_1.0.out")) for a, b in re.findall(r"reading S, true A 1: found ([0-9.]+) \+- ([0-9.]+)", open(f).read())]; assert len(cf) >= 5; FC = min(1.0, *cf)
rng = np.random.default_rng([62, fi, len(halo), int(md[-1])]); a, z = truth(rng, NK, tr, dm, ds, RD); G = (a * blur(z)).T; kk = kept(G); c0 = np.median(y1[kk]); a, z = truth(rng, NS, tr, dm, ds, RD); BT = np.nan_to_num(a * blur(z)); R = {}
if os.environ.get("RDS1_COUNT"): print(f"COUNT {tag}_{RD}{'_' + cut if cut else ''}: {HIT[0]} of {HIT[1]} bends at the cap"); sys.exit(0)
for A in (0.0, 0.55, 1.0): R[A] = np.array([Sky((y1 - c0) * rng.choice([-1, 1], nd) + A * FC * BT[r], e1, G, kk).T() for r in range(NS)])
ys = y1 if cut != "plant" else (w - np.median(w)) * rng.choice([-1, 1], nd) + FC * BT[0]; T = Sky(ys, e1, G, kk).T(); s5, s1 = hw(R[0.55][:, 0]), hw(R[1.0][:, 1]); z5, zz1 = (T[0] - R[0.55][:, 0].mean()) / s5, (T[1] - R[1.0][:, 1].mean()) / s1; pw = (R[0.0][:, 0].mean() - R[0.55][:, 0].mean()) / s5; low = [float(np.mean(R[0.0][:, j] < T[j])) for j in (0, 1)]; top = int((R[0.55][:, 0] >= T[0]).sum())
q = dict(z=z5, z1=zz1, power=pw, top=top, usable=all(0.01 <= x <= 0.99 for x in low), T=T[0], T1=T[1], n=int(kk.sum())); fn = f"{tag}_{RD}" + (f"_{cut}" if cut else ""); json.dump(q, open(os.path.join(g_["XD"], f"sharp2_{fn}.json"), "w"))
P(f"RDS1 sharper test, {fn}: {kk.sum()} discs, {NS} made-up skies of each kind; quadratic against exact bends {PB[md+'|err'].round(3)}; bends of the skies x {FC:.2f} (what the check still loses)")
for j, A, zz in ((0, 0.55, z5), (1, 1.0, zz1)): P(f"   true bend {A}: T real {T[j]:+.1f}; skies without a bend {R[0.0][:, j].mean():+.1f} +- {hw(R[0.0][:, j]):.1f} (share below the real one {low[j]:.2f}); skies with it {R[A][:, j].mean():+.1f} +- {hw(R[A][:, j]):.1f}, highest {R[A][:, j].max():+.1f}; real sky {zz:.1f} errors from them" + (f", power {pw:.1f}" if j == 0 else ""))
P(f"[{time.time()-t0:.0f} s]"); save(f"rds1_sharp2_{fn}.out")
