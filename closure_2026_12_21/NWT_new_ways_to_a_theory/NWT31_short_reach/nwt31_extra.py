#!/usr/bin/env python3
"""NWT31, beside the words (no word uses any of this): the best settings through the real G11a harness; who carries the pull where; KRR with all data lowered (asked for mid-lane, DEPARTURES D4); s 1, cf 1 with nothing fitted but kappa. -> nwt31_extra.out"""
from nwt31_rank import *
OUT = []; R = json.load(open(os.path.join(HERE, "nwt31.json")))
def P(s=""): print(s, flush=True); OUT.append(str(s))
S7 = os.path.join(UP, "NWT7_capped_cold", "nwt7_g11a.py"); t = open(S7).read(); n = {"__file__": os.path.join(HERE, "x.py"), "__name__": "x"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(t[:t.index("mode = sys.argv[1]")], os.path.join(HERE, "x.py"), "exec"), n)
def harness(S, f):
    def M3(f_, Mb, z, k=3, sup="R6cX", mult_=1.0, t1=False): return lambda r: total(np.atleast_1d(np.asarray(r, float)) * 1e3, lambda x: Mb + 0 * x, Mb, M200(Mb, S["bud"]), 0.3, S, f)
    m = n["vec"](n["build"](f, M3)); return float(n["g_krr"](m)["chi2"]), float(n["g_raw"](m)["chi2"])
def krr_low(m, q): r = DK * (1 - q) - m; return float(r @ PK @ r)
TK = lambda k: S_of(R[k]["law"][2], k.split("|")[1]); NK = lambda k: S_of(R[k]["no"][2], k.split("|")[1])
for f in FEET:
    one = dict(arm="M", ruler="none", val=0.0, s=1.0, cf=1.0); L = [("law alone", dict(one, arm="L", s=0.0, **VAR["main"]))]
    for v in ("main", "ext"): L += [(f"best law, {v}", TK(f"{f}|{v}|H|krr")), (f"best law with a reach, {v}", TK(f"{f}|{v}|H|krr|reach only")), (f"best no law, {v}", NK(f"{f}|{v}|H|krr")), (f"yielding, s 1, cf 1, {v}", dict(one, **VAR[v])), (f"no law, no core, s 1, cf 1, {v}", dict(one, arm="N", **VAR[v]))]
    P(f"\n[{f}] setting: G10a | KRR / raw by matrix, by the harness itself | Li | KRR with all data lowered by 0, 5, 10, 15 per cent (information) | KRR by lens bin alone")
    for nm, S in L:
        m = kids_vec(S, f); k = kids(S, f, m); h = harness(S, f); r = DK - m; bb = [float(r[BIN == b] @ np.linalg.inv(KD["CK"][np.ix_(IX[BIN == b], IX[BIN == b])]) @ r[BIN == b]) for b in range(4)]
        P(f"  {nm:32s} {S['arm']} {S['ruler']} {S['val']:g} s {S['s']:g} cf {S['cf']:g}: {g10a(S, f):.4f} | {k[0]:.2f} / {k[1]:.2f}, {h[0]:.2f} / {h[1]:.2f} | {li(S, f)[0]:.1f} | " + " ".join(f"{krr_low(m, q):.0f}" for q in (0, .05, .10, .15)) + " | " + " ".join(f"{b:.0f}" for b in bb))
        assert abs(h[0] / k[0] - 1) < 1e-3, "matrix and harness differ"
    A = load(f, "ext"); P("  ties: lump to 4 R200 with raw D7, cells that fail none of the six rows (the frozen order has no rule among them); by arm: number, lowest G10a among those that also pass or were not run on G13a")
    for a in "FDMN":
        q = sorted((c[5], c) for c in A if c[0] == a and not verdict(c[5:], None, "H", "raw")); q = [(x, c) for x, c in q[:40] if not verdict(c[5:], mw_of(c, "ext", f), "H", "raw")]; z = []
        for x, c in q[:3]: fn = os.path.join(CACHE, "g13a_" + ":".join([c[0], c[1], *(f"{y:g}" for y in c[2:5]), "1", "H"]).replace(":", "_") + ".json"); z.append(json.load(open(fn))["Z"][f] if os.path.exists(fn) else None)
        P(f"     {a}: {len(q)} (of the 40 lowest) " + "; ".join(f"{c[1]} {c[2]:g} s {c[3]:g} cf {c[4]:g} G10a {x:.4f} KRR {c[6]:.0f} raw {c[7]:.1f} G13a {'not run' if k is None else '/'.join(f'{y:+.1f}' for y in k)}" for (x, c), k in zip(q[:3], z)))
    S = TK(f"{f}|main|H|krr"); C = lump(sR, sMr, M200(sMb, S["bud"]), 0.0, S, np.sqrt(sMb / QU[f])); ex = E(sMr, sR, QU[f]); j = 0 + int(np.argmin(abs(UPS - 0.5))); win = ex[:, j] > C[:, j]; lm = np.log10(sMb[:, j]); w = sW[:, j]
    P(f"  who pulls harder in SPARC at the best setting (star mass-to-light 0.5; share of points where the law's extra beats the lump, all / by lg M_b): {win.mean():.2f}; " + ", ".join(f"{a}-{b}: {win[(lm >= a) & (lm < b)].mean():.2f}" for a, b in ((7, 9), (9, 10), (10, 10.75), (10.75, 12))) + f"; median lg(law's extra / lump) {np.median(np.log10(ex[:, j] / C[:, j])):+.2f}, scatter {np.std(np.log10(np.maximum(ex[:, j], 1e-9) / C[:, j])):.2f}")
    r = np.array([5, 10, 20, 40, 80, 150, 300, 600, 1000, 2000.]); P("  law's extra over lump at " + ", ".join(f"{x:g}" for x in r) + " kpc, point baryons, z 0.3:")
    for lg in (9.0, 10.0, 10.75, 11.15): Mb = 10 ** lg; c = lump(r, Mb + 0 * r, M200(Mb, "a"), .3, S, 1.); P(f"     lg M_b {lg}: " + " ".join(f"{x:.2f}" for x in E(Mb, r, QU[f]) / c))
    P("  per-point data over model, KRR, best law (main): " + " | ".join(" ".join(f"{x:.2f}" for x in (DK / kids_vec(S, f))[BIN == b]) for b in range(4)))
    for a in "MN": P(f"  arm {a}, s 1, cf 1: G10a by lg M_b <9, 9-10, 10-10.75, >10.75: " + " ".join(f"{g10a(dict(one, arm=a, **VAR['main']), f, sel=(np.log10(gMb[:, j]) >= x) & (np.log10(gMb[:, j]) < y)):.4f}" for x, y in ((0, 9), (9, 10), (10, 10.75), (10.75, 13))))
open(os.path.join(HERE, "nwt31_extra.out"), "w").write("\n".join(OUT) + "\n")
