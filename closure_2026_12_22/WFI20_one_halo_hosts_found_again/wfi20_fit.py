"""WFI20 step 3: light, speeds and numbers against one halo mass per star-mass class, hosts found again. WFI10's joint fit, words and rows, with this lane's tables put in. python3 -W ignore -B wfi20_fit.py light <kids|new> | checks | fit [desi|fresh]
(WFI10_STORE, WFI7_STORE, WFI7_CAT, WFI20_STORE: outside git). kappa = 1/2, 5.41 and L* are FITTED; footings never pooled; adopts nothing; "cold" means cold dark energy, never a particle."""
import os, sys, pickle; sys.dont_write_bytecode = True; H20 = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [H20, os.path.join(os.path.dirname(H20), "WFI10_one_halo_for_all")]
import wfi20_box as BX; import wfi10_fit as F; from wfi10_fit import *; import wfi7_grade as G7; UPS = BX.UPS; i0 = UPS.index(0.); F.K = np.array(UPS); E20 = os.environ["WFI20_STORE"]; H20 = os.path.dirname(os.path.abspath(BX.__file__))
fm = lambda x, d=2: " ".join(f"{v:.{d}f}" for v in np.atleast_1d(x)); CL = ("10.6 to 10.9", "10.9 to 11.2", "11.2 to 11.7"); nme = lambda n, w, u: f"{w}{n}_{u:+.2f}"
def simof(n, w, u):
    o = G7.STORE; G7.STORE = E20
    try: return Sim(nme(n, "A" if u <= 0 else w, u))
    finally: G7.STORE = o
def shapes(sk):
    """mean signal by ring and mean log halo mass of the hosts found at every raise, seen with the star masses and weights of the sky's lenses; kept in a file"""
    sky = Sky(sk); out = {}
    for n, w, us in ((0., "A", UPS), (0., "C", UPS[i0 + 1:]), (.1, "A", UPS)):
        for u in us:
            s = simof(n, w, u)
            for i in range(NC):
                k = np.flatnonzero(sky.kl == i); v = s.weights(i, sky.lm[k], sky.W[k]); ce = s.C[i]["sat"] == 0; out[n, w, u, i, "y"] = np.average(np.log10(s.C[i]["M"][ce]), weights=v[ce])
                for kern, kap in (("B", 1.), ("N", 9.)): out[n, w, u, i, kern] = s.halo(i, v, kern, kap)
            print(sk, nme(n, w, u), flush=True)
    pickle.dump(out, open(os.path.join(E20, f"shapes_{sk}.pkl"), "wb"))
SH, SK = {}, {}
def light20(sk, n=0., way="A", kern="B", rings=slice(0, IN)):
    """as wfi10_fit.light: amplitude against the untouched box, its error, and for each raise the halo's light over the untouched one's and the change of mean log halo mass"""
    if sk not in SH: SH[sk] = pickle.load(open(os.path.join(E20, f"shapes_{sk}.pkl"), "rb")); SK[sk] = Sky(sk)
    S, sky = SH[sk], SK[sk]; kap = dict(B=1., N=9.)[kern]; r = Run(sky, simof(n, "A", 0.), kern=kern, kap=kap, rings=rings); g = lambda u, i, q: S[n, "A" if u <= 0 else way, u, i, q]; G, D = np.zeros((2, len(UPS), NC))
    for i in range(NC):
        c = r.c[i, "all"]
        for t, u in enumerate(UPS): G[t, i] = (c["w"] * c["T"] * g(u, i, kern)).sum() / (c["w"] * c["T"] ** 2).sum(); D[t, i] = g(u, i, "y") - g(0., i, "y")
    return dict(a=np.array([r.c[i, "all"]["A"][0] for i in range(NC)]), s=np.array([r.c[i, "all"]["sig"] for i in range(NC)]), G=G, D=D, ess=np.ones_like(G))
TB = {}
def tab(nm, n=0., way="A"):
    if (nm, n, way) not in TB:
        B = BX.tables(nm, n, (1, 2) if nm == "desi" or n == 0 else (1,), way); B["fix"] = np.log(B["N"][i0, -1] / tab(nm)["N"][i0, -1]) if n else np.zeros(9); TB[nm, n, way] = B
    return TB[nm, n, way]
def speeds20(nm, cut="all", n=0., way="A", sky=None, B=None):
    B = tab(nm, n, way) if B is None else B; v = F.speeds(nm, B, cut, sky)
    if nm == "desi" and sky is None: w = 1 / E5.reshape(3, 3) ** 2; w /= w.sum(0); v["M"] = v["M"] - (B["fix"].reshape(3, 3) * w).sum(0)             # more scatter: DESI's numbers are set beside the untouched box (WFI13's repair)
    return v
def smooth(l, v):
    """tables replaced by parabolas in the raise through zero change at u = 0"""
    u = np.array(UPS); X = np.c_[u, u * u]; f = lambda y: X @ np.linalg.lstsq(X, y.reshape(len(u), -1), rcond=None)[0]; g = lambda y: (f(y - y[i0]).reshape(y.shape)) + y[i0]; return dict(l, G=np.exp(g(np.log(l["G"]))), D=g(l["D"])), dict(v, P=g(v["P"]), M=g(v["M"]), D=g(v["D"]))
def need(J, D, q): r = J.res(D, q); return np.exp(r["number"]), np.exp(r["speed"])
if __name__ == "__main__":
    np.seterr(all="ignore"); OUT = []; mode = sys.argv[1]
    def P_(s): print(s, flush=True); OUT.append(s)
    if mode == "light": shapes(sys.argv[2]); sys.exit()
    if mode == "checks":
        e = []
        for nm in ("desi", "fresh"):
            B, Z = tab(nm), boxes(nm); K10 = np.sort(np.r_[np.round(np.arange(-1., 3.01, .4), 1), 0.]); z = list(K10).index(0.); e += [np.abs(B["Y"][:, i0] - Z["Y"][:, z]).max(), np.abs(np.log(B["N"][i0] / Z["N"][z])).max()]
        P_(f"{'PASS' if max(e) < .002 else 'FAIL'} (a) raise 0 against WFI10's tables, ln: speeds and numbers, both skies, largest difference {max(e):.1e}")
        l = light20("kids"); d = np.abs(l["a"] - np.array([Run(SK["kids"], Sim()).c[i, "all"]["A"][0] for i in range(NC)])).max(); P_(f"{'PASS' if d < .001 else 'FAIL'} (a) light's amplitudes {fm(l['a'], 3)} against WFI7's own box, largest difference {d:.1e}; light over itself at raise 0 {fm(l['G'][i0], 4)}")
        for way in "AC":
            l, v = light20("kids", way=way), speeds20("desi", way=way); P_(f"way {way}, by class, for raises {fm(UPS)}")
            for i in range(3):
                q = lambda k, t: np.exp(v[k][i0, t, i] - v[k][:, t, i]); P_(f"   {CL[i]}: D lenses' hosts {fm(l['D'][:, i])} | light {fm(l['G'][:, i])} | D speeds' hosts {fm(v['D'][:, i])} | pull, all orphans {fm(q('P', -1))}, none {fm(q('P', 0))} | numbers, all {fm(q('M', -1))}, none {fm(q('M', 0))}")
            pw = [np.polyfit(v["D"][i0:i0 + 4, i], -v["M"][i0:i0 + 4, -1, i], 1)[0] / np.log(10) for i in range(3)]; pl = [np.polyfit(l["D"][i0:i0 + 4, i], np.log(l["G"][i0:i0 + 4, i]), 1)[0] / np.log(10) for i in range(3)]; P_(f"{'PASS ' if min(pw) > .5 and max(pw) < 1 else 'FAIL '}(d) way {way}: companions go as halo mass to the power {fm(pw)}; light {fm(pl)}" if way == "A" else f"   way {way}: companions go as halo mass to the power {fm(pw)}; light {fm(pl)} (no line)")
        l = light20("kids"); Z = BX.tables("desi", 0., (3,)); at = lambda A: np.array([np.interp(-.2, Z["D"][::-1, c], A[::-1, c]) for c in range(9)]); mk = dict(y=at(Z["Y"][0][:, 2]), n=at(Z["N"][:, 2])); lp = dict(l, a=np.array([np.interp(-.2, l["D"][::-1, i], l["G"][::-1, i]) for i in range(3)])); vp = speeds20("desi", sky=mk); J = Joint(lp, vp); b = J.best(); w, p = word(b[0], 5); ok = np.abs(b[1] + .2).max() < .05 and abs(b[2] - .5) < .15 and w.startswith("ONE"); P_(f"{'PASS' if ok else 'FAIL'} (b) planted D -0.20, q 0.50 (draw 3): found D {fm(b[1])}, q {b[2]:.2f}, chi-square {b[0]:.2f}, {w}")
        J = Joint(dict(lp, a=.7 * lp["a"]), vp); m, e, n, *_ = J.slip(); P_(f"(c) light planted at 0.70 of what matter feels: found {m:.2f} +- {e:.2f}, {n:.1f} errors, {sword(m, n)} (WFI10: 0.73 +- 0.14, 2.8 errors)")
        # the graft of part 2, tried on the box with 0.1 dex more scatter, on made data only here: size of the difference of the tables
        l0, l1 = light20("kids"), light20("kids", .1); P_("changes with D in the box with 0.1 dex more scatter less those in the untouched one, at the same D, ln light " + " | ".join(fm(np.log(np.interp((-.2, -.4), l1["D"][::-1, i], l1["G"][::-1, i]) / np.interp((-.2, -.4), l0["D"][::-1, i], l0["G"][::-1, i])), 3) for i in range(3)) + " (at D -0.2 and -0.4)")
    if mode == "fit":
        R = {}; L0 = light20("kids"); NMS = sys.argv[2:] or ["desi", "fresh"]; mode = "_".join(["fit"] + sys.argv[2:])          # one sky at a time, so that both can run side by side
        for nm in NMS:
            rows = {"as graded": (L0, speeds20(nm), {}), "light without 60 to 95 kpc": (light20("kids", rings=slice(2, IN)), speeds20(nm), {}), "speeds within 1000 km/s": (L0, speeds20(nm, "slow"), {}), "speeds inside 150 kpc": (L0, speeds20(nm, "inner"), {}), "speeds beyond 150 kpc": (L0, speeds20(nm, "outer"), {}), "other recipe for the halo": (light20("kids", kern="N"), speeds20(nm), {}), "common errors halved": (L0, speeds20(nm), dict(half=.5)), "no numbers": (L0, speeds20(nm), dict(use=("light", "speed"))), "0.1 dex more scatter in the box": (light20("kids", .1), speeds20(nm, n=.1), {}), "all galaxies raised (way C)": (light20("kids", way="C"), speeds20(nm, way="C"), {}), "(no vote) DECADE's light": (light20("new"), speeds20(nm), {}), "(no vote) tables smoothed": (*smooth(L0, speeds20(nm)), {}), "(no vote) way C, DECADE's light": (light20("new", way="C"), speeds20(nm, way="C"), {})}
            for r, (a, v, kw) in rows.items():
                J = Joint(a, v, **kw); b = J.best(); dof = 5 if "use" not in kw else 2; w, p = word(b[0], dof); m, e, n, *_ = J.slip(); R[nm, r] = (w, sword(m, n)); c = J.chi(b[1], b[2], parts=True); P_(f"[{nm}] {r}: chi-square {b[0]:.1f} for {dof} (chance {p:.2g}) {w}; D {fm(b[1])}, orphans kept {b[2]:.2f}; parts " + " ".join(f"{k} {x:.1f}" for k, x in c.items()) + f"; light over what matter feels {m:.2f} +- {e:.2f}, {n:.1f} errors: {sword(m, n)}")
                if r in ("as graded", "all galaxies raised (way C)", "(no vote) DECADE's light"):
                    g = J.res(b[1], b[2]); P_(f"     range of D {fm(J.lo)} to {fm(J.hi)}; left over: light {fm(g['light'])} (own {fm(a['s'])}), ln pull {fm(g['speed'])} (own {fm(v['ep'])}), ln numbers {fm(g['number'])} (own {fm(v['en'])})")
                    for u in ("light", "speed", "number"): J.use = (u,); P_(f"     {u} alone asks for D " + " | ".join(f"q {q:g}: {fm(J.best(qs=[q])[1])}" for q in ((1.,) if u == "light" else (0., .5, 1.))))
                    J.use = ("light",); DL = J.best(qs=[1.])[1]; J.use = ("light", "speed", "number")
                    for q in (0., .5, 1.): x, y = need(J, DL, q); P_(f"     light's halo (D {fm(DL)}), orphans kept {q:g}: companions on the sky over its forecast {fm(x)}; pull on the sky over its {fm(y)}")
        for nm in NMS:
            for t in (0, 1): V = [r for (n_, r) in R if n_ == nm and r != "as graded" and not r.startswith("(")]; ch = [r for r in V if R[nm, r][t] != R[nm, "as graded"][t]]; P_(f"[{nm}] counted rows that change '{R[nm, 'as graded'][t]}': {len(ch)} of {len(V)}{': ' + ', '.join(ch) if ch else ''}")
    open(os.path.join(H20, f"wfi20_{mode}.out"), "w").write("\n".join(OUT) + "\n")
