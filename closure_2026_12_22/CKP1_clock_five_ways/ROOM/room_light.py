"""CKP1 ROOM, light. Law's halo to R1 plus a free outer charge, on CLF5's lenses and fit (imported unchanged). See board/ROOM.md PLAN.
python3 -B room_light.py real | mutate | extra -> room_light_<mode>.json, .out"""
import os, sys, json, math; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(HERE)); sys.path[:0] = [os.path.join(UP, "CLF5_lone_galaxies_weigh_the_clock")]
import clf5_fit as F5; from clf5_fit import *; HERE = os.path.dirname(os.path.abspath(__file__))
END = "CKP1 ROOM; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"; LG = []
def P(s=""): print(s, flush=True); LG.append(s)
R1S = (30., 50., 100., 170., 300.); RULES = ("FIXED", "SCALED"); GS = (0., 1., 2., 2.5, 3., 4., 6.); YG = np.r_[0., np.geomspace(.3, 300, 70)]; MP = 5e10      # g = 0. stands for no outer charge
r1 = lambda M, R, rule: R * (np.sqrt(np.asarray(M, float) / MP) if rule == "SCALED" else np.ones_like(np.asarray(M, float))); rend = lambda M: 1000. * (M / MP) ** (1 / 3)
KF = 9; ND = np.array([ED[r] + (ED[r + 1] - ED[r]) * (np.arange(KF) + .5) / KF for r in range(NR)]); PF = ND.ravel(); rav = lambda y: (y.reshape(y.shape[:-1] + (NR, KF)) * ND).sum(-1) / ND.sum(1)
def outer(R, E_, g):
    """projected mass less pi p^2 Sigma of a unit charge with density r^-g between R and E_, at PF"""
    lx = np.linspace(math.log(R / 50), math.log(E_), 1500); x = np.exp(lx); k = 3 - g; f = (lambda z: np.log(z / R)) if abs(k) < 1e-9 else (lambda z: z ** k - R ** k)
    ell = np.where(x > R, f(np.maximum(x, R)) / f(E_), 0.); q = PF / E_; o = np.ones(len(PF)); i = q < 1; o[i] = project(lx, ell, E_, q[i]); return o
_b = {}
def parts(ft, R, rule, g):
    """per ordinary mass 10^LB: ring averages of the law's part and of a unit Y, Msun/pc^2"""
    kL, kO = ("L", ft, R, rule), ("O", R, rule, g)
    if kL not in _b:
        a = np.zeros((len(LB), NR))
        for i, l in enumerate(LB):
            M = 10 ** l; rm = rM(M, ft); x1 = float(r1(M, R, rule)) / rm; q = PF / (x1 * rm); G_ = np.full(len(PF), ell0(x1)); j = q < 1
            if j.any(): G_[j] = project(T, ell0(XI), x1, q[j])
            a[i] = rav((G_ * M / np.pi / PF ** 2 / 1e6)[None])[0]
        _b[kL] = a
    if kO not in _b:
        o = np.zeros((len(LB), NR))
        for i, l in enumerate(LB):
            M = 10 ** l; R_, E_ = float(r1(M, R, rule)), rend(M)
            if g and R_ < .97 * E_: o[i] = rav((outer(R_, E_, g) * M / np.pi / PF ** 2 / 1e6)[None])[0]
        _b[kO] = o
    return _b[kL], _b[kO]
def rmodel(ft, R, rule, g, h):
    a, o = parts(ft, R, rule, g); A_ = np.array([(h.T * a[k:k + NM]).sum(0) for k in range(33)]); O_ = np.array([(h.T * o[k:k + NM]).sum(0) for k in range(33)]); y = YG if g else YG[:1]; return A_[:, None] + y[None, :, None] * O_[:, None]
SET = [(R, u, g) for u in RULES for R in R1S for g in GS]; nm_ = lambda s: f"{s[1]}|{s[0]:g}|{s[2]:g}"
ROWS = lambda c: {"main": {}, "A 1 +- 0.3": dict(sA=.3), "without rings inside 84 kpc": dict(r=V[2:]), "without rings beyond 400 kpc": dict(r=V[:10]), "lone rule 0.6 dex": dict(sel=c["l6"], co=1), "sources behind z + 0.3": dict(src="0.3"), "scatter 0.25 dex": dict(scat=.25)}
EXTRA = lambda c: {"old sky": dict(sel=~c["fresh"]), "fresh sky": dict(sel=c["fresh"]), "red": dict(sel=c["red"]), "blue": dict(sel=~c["red"]), "star masses 0.1 dex up": dict(sh=5), "star masses 0.1 dex down": dict(sh=-5), "N held to 1 to 1.5": dict(rows=np.flatnonzero((NG > .99) & (NG < 1.51)))}
if __name__ == "__main__":
    mode = sys.argv[1]; D = Data(); CO = CP["CO"]; c = D.c; memo = {}; J = {}; e = np.geomspace(1e-3, 1, 1500); q = np.array([.1, .3, .7]); x = project(np.log(e), e, 1., q)
    P("check, density r^-2 out to 1: program " + " ".join(f"{v:.4f}" for v in x) + "; by hand " + " ".join(f"{1 - math.sqrt(1 - v * v) + v * math.acos(v) / 2:.4f}" for v in q))
    for nm, o in (EXTRA if mode == "extra" else ROWS)(c).items():
        sel = o.get("sel"); key = (None if sel is None else sel.tobytes(), o.get("src", "0.2"), o.get("scat", .15), o.get("sh", 0))
        if key not in memo:
            B = [D.bin(b, 0, sel, key[1], key[2]) for b in range(NB)]
            if key[3]: B = [dict(x, h=np.roll(x["h"], key[3], 1)) for x in B]
            memo[key] = B, {(f, s): [rmodel(f, *s, B[b]["h"]) for b in range(NB)] for f in FT for s in [(R, u, g) for R, u, g in SET]}, [model("ORD", None, None, B[b]["h"]) for b in range(NB)]
        B, M, MO = memo[key]; r = o.get("r", V); F = Fit([x["y"] for x in B], [inv(x["C"], x["n"], r) for x in B], r, CO[o.get("co", 0)], o.get("sA", .15), rows=o.get("rows"))
        for ft in FT:
            if mode == "mutate": i_ = int(round(math.log10(1.3 / .7) / DN)); F.y = [3 * M[FT[1 - FT.index(ft)], (100., "SCALED", 3.)][b][i_, 40] for b in range(NB)]
            od = F(MO, True); d = {nm_(s): F(M[ft, s], True) for s in SET}; best = min(od["chi2"], min(v["chi2"] for v in d.values()))
            for v in [od, *d.values()]: v["S"] = math.sqrt(max(v["chi2"] - best, 0))
            for v in d.values(): v["Y"] = [float(YG[j]) for j in v.pop("X")]
            od["Y"] = [float(YF[j]) for j in od.pop("X")]; J.setdefault(ft, {})[nm] = dict(ORD=od, R=d); k = min(d, key=lambda k: d[k]["chi2"])
            P(f"{nm}, {ft}: chi-square ordinary {od['chi2']:.1f} (S {od['S']:.2f}); best free {d[k]['chi2']:.1f} at {k}, N {np.round(d[k]['N'], 2).tolist()}, Y {np.round(d[k]['Y'], 1).tolist()}, A {d[k]['A']:.2f}")
    W = {}
    for ft in FT:
        n0 = next(iter(J[ft])); P(f"\n{ft}: S of light, weakest row (first row); columns g = none, " + " ".join(f"{g:g}" for g in GS[1:])); w = W[ft] = {"ORD": min(J[ft][n]["ORD"]["S"] for n in J[ft])}; P(f"  ordinary {w['ORD']:.2f} ({J[ft][n0]['ORD']['S']:.2f})")
        for u in RULES:
            for R in R1S:
                t = []
                for g in GS: k = nm_((R, u, g)); w[k] = min(J[ft][n]["R"][k]["S"] for n in J[ft]); t.append(f"{w[k]:.2f} ({J[ft][n0]['R'][k]['S']:.2f})")
                P(f"  {u:6s} {R:4g}: " + "  ".join(t))
    bad = 0
    if mode == "mutate":
        Q = json.load(open(HERE + "/room_light_real.json"))["weak"]; bad = 1
        for ft in FT: k = min((k for k in Q[ft] if k != "ORD"), key=lambda k: Q[ft][k]); P(f"{'PASS' if word(W[ft][k]) != word(Q[ft][k]) else 'FAIL'} sabotage {ft}: the setting the real light likes best ({k}) real {Q[ft][k]:.2f} {word(Q[ft][k])}, planted {W[ft][k]:.1f} {word(W[ft][k])}")
    json.dump(dict(rows=J, weak=W), open(f"{HERE}/room_light_{mode}.json", "w"), indent=0, default=float); P("Termination line: " + END); open(f"{HERE}/room_light_{mode}.out", "w").write("\n".join(LG) + "\n"); sys.exit(bad)
