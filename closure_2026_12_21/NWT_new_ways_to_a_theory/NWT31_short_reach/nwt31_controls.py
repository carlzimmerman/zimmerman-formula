#!/usr/bin/env python3
"""NWT31 controls (CANDIDATES.md section 5), fast rows. -> nwt31_controls.out"""
from nwt31_lib import *
import time
OUT = []; BAD = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def ck(n, v, ref, tol): ok = abs(v - ref) <= tol; P(f"{'PASS' if ok else 'FAIL'} {n}: {v:.5g} vs {ref:.5g}"); BAD.extend([] if ok else [n])
L0 = dict(arm="L", ruler="none", val=0, s=0.0, cf=1.0, con=False, bud="a"); N1 = dict(L0, arm="N", s=1.0)
for i, f in enumerate(FEET):
    ck(f"law G10a {f}", g10a(L0, f), (.0541, .0537)[i], 6e-5); k = kids(L0, f); ck(f"law KRR {f}", k[0], (127.03, 95.08)[i], .02); ck(f"law raw {f}", k[1], (84.61, 85.09)[i], .02); ck(f"law Li {f}", li(L0, f)[0], (74.0, 58.7)[i], .1)
    ck(f"law X-COP {f}", xcop(L0, f), (.467499, .434523)[i], 1e-3); g = groups_E(L0, f); g0 = H27.group_E(A0[f], 1e9, "none"); ck(f"law groups {f}", max(abs(g[n] - g0[n]) for n in g), 0, 1e-6)
    F = dict(L0, arm="F", ruler="kpc", val=1e9); ck(f"reach infinite G10a {f}", g10a(F, f), g10a(L0, f), 1e-12); ck(f"reach infinite, decay {f}", g10a(dict(F, arm="D", val=1e7), f), g10a(L0, f), 1e-4); ck(f"reach infinite, decay, KRR {f}", kids(dict(F, arm="D", val=1e8), f)[0], k[0], .3)
    for s, v in ((0.5, (.0590, .0630)[0]), (0.45, .0630)):
        if (s == .5) == (i == 0): ck(f"NWT28R 20 kpc, s {s} {f} (its own rule)", g10a(dict(F, val=20., s=s), f, legacy=True), v, 6e-4)
    P(f"     the same with the reach interpolated between points: {g10a(dict(F, val=20., s=(.5, .45)[i]), f):.4f}")
f = "canonical"; ck("lump, no law, G10a, s 1 (NWT28R's grid value 0.0680 to 0.0691 near s 1.05, 0.0707 law off)", g10a(dict(N1, s=1.05), f), .0680, 6e-4)
FULL = dict(N1, s=1 / FC); P(f"     no law, 0.844: G10a {g10a(N1, f):.4f}, KRR / raw {kids(N1, f)[0]:.1f} / {kids(N1, f)[1]:.1f}")
from nwt31_lib import M200 as _M
sv = sys.modules["nwt31_lib"].lump; mod = sys.modules["nwt31_lib"]                # NWT28's own amount, M_200 - M_b, back in for one check
mod.lump = lambda r, Mbr, M2, z, S, a=None: S["s"] * (M2 - S["_mb"](r, M2)) * nfw(r, M2, z, S["cf"])[0]
S0 = dict(N1, _mb=lambda r, M2: sMb); ck("NWT28's Newton row G10a", g10a(S0, f), .0688, 6e-5)
inv = lambda r, M2: 10 ** float(np.interp(math.log10(M2), np.linspace(8, 13, 4001) + np.interp(np.linspace(8, 13, 4001), *BUD["a"]), np.linspace(8, 13, 4001)))
for nm, ar, v in (("Newton", "N", 506.30), ("law, canonical", "L", 1392.82)): ck(f"NWT28's {nm} + (a) KRR", kids(dict(N1, arm=ar, _mb=inv), f)[0], v, .5)
mod.lump = sv
q = H27.GRP[7]; M2 = hot_M200(q["g5"], q["z"]); x = np.array([100., 200., 500.]); h = H27.haloH(q["g5"], q["R5"], q["z"]); ck("reading H's halo equals NWT27's (one group, 100 to 500 kpc)", float(max(abs(M2 * nfw(x, M2, q["z"], 1.)[0] / np.array([float(h(v)) for v in x]) - 1))), 0, 1e-6)
P(f"     no law, reading H, s 1, 0.844 of the total plus the baryons seen: groups {groups_fast(N1, f):+.3f} (NWT27, total halo: -0.006)"); ck("X-COP, reading H", xcop(N1, f), -.032, .03); ck("X-COP, reading L", xcop(N1, f, "L"), -.007, 1e-3); ck("groups, reading L", groups_fast(N1, f, "L"), .132, 1e-3)
# decay table against NWT26's shooting solver, and contraction against LFL1's pinned implicit form
src = open(os.path.join(UP, "NWT26_shrinking_reach", "nwt26.py")).read(); n = {"__file__": os.path.join(CACHE, "x.py"), "__name__": "x"}; a_, sys.argv = sys.argv, ["x"]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:src.index("# ---- growth, all pairs")], "nwt26", "exec"), n)
sys.argv = a_
for Lk in (20., 60.):
    m = (3.0856775814913673e22 / (Lk * 3.0856775814913673e19) / n["hc"]) ** 2 / 4.5; R = np.array([.01, .02, .05, .1]); a = n["ratio"](1e11 * n["MS"], m, 9.3603e-11, R); rM = math.sqrt(1e11 / QU["canonical"] * (9.3603e-11 / 9.3603e-11)); b = T(R * 1e3 / rM, (rM / Lk) ** 2 + 0 * R); P(f"     decay L {Lk:.0f} kpc, 1e11 Msun, at 10, 20, 50, 100 kpc: NWT26 {a.round(4)}, table {b.round(4)}"); ck(f"decay table L {Lk:.0f}", float(np.max(abs(a - b))), 0, .01)
r = np.geomspace(1, 200, 60); M2 = 1.5e12; Mb = lambda x: 6e10 * (1 - np.exp(-x / 3) * (1 + x / 3)); m0 = M2 * nfw(r, M2, 0, 1.)[0]; md = FC * m0; q = md.copy()
for _ in range(200): q = .5 * q + .5 * 1.023 * (m0 / (q + Mb(r))) ** -.54 * md
S = dict(N1, con=True); e = lump(r, Mb(r), M2, 0., S); P("     contraction, 6e10 in 1.5e12, at 3, 10, 30, 100 kpc: this form " + " ".join(f"{np.interp(x, r, e / md):.2f}" for x in (3, 10, 30, 100)) + "; implicit form " + " ".join(f"{np.interp(x, r, q / md):.2f}" for x in (3, 10, 30, 100))); ck("contraction forms agree (largest relative difference beyond 3 kpc)", float(np.max(abs(e / q - 1)[r > 3])), 0, .06)
for a in ("F", "D"):
    for ru, v in (("kpc", 20.), ("rM", 2.), ("w", 5e4), ("g", 1.)):
        S = dict(arm=a, ruler=ru, val=v, s=.6, cf=.8, con=True, bud="a"); t = time.time(); x = (g10a(S, f), *kids(S, f), li(S, f)[0], xcop(S, f), groups_fast(S, f)); P(f"     sample {a} {ru} {v:g}: " + " ".join(f"{y:.4g}" for y in x) + f"  {time.time() - t:.2f} s")
P(f"controls failed: {BAD or 'none'}"); open(os.path.join(HERE, "nwt31_controls.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if BAD else 0)
