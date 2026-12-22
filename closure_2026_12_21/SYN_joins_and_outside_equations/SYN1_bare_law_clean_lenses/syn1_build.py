#!/usr/bin/env python3
"""SYN1 step 1 (CANDIDATES.md, committed alone first): lensing tables of the baryons-only arms. No grade is made here.
Arms from NWT7's nwt7_g11a.py (M3_arm), external field from EFG1's efg1_core.py, both executed read-only.
    nice -n 10 python3 -B syn1_build.py   -> cache/arms.npz (git-ignored) and syn1_build.out
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Cold dark energy is a gravitating field component. Adopts nothing."""
import contextlib, importlib.util, io, math, os, sys, time
sys.dont_write_bytecode = True; T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
F7 = os.path.join(REPO, "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT7_capped_cold/nwt7_g11a.py"); s = open(F7).read()
Z = {"__file__": F7, "__name__": "nwt7_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index("mode = sys.argv[1]")], F7, "exec"), Z)
np, NS, FOOTS, M3_arm, M3_BASE, A0 = (Z[k] for k in ("np", "NS", "FOOTS", "M3_arm", "M3_BASE", "A0")); NCNT = Z["NCNT"]["B2_ISO1"]
sp = importlib.util.spec_from_file_location("efg1_core", os.path.join(REPO, "closure_2026_12_08/EFG1_external_field_on_g11a/efg1_core.py")); C = importlib.util.module_from_spec(sp); sp.loader.exec_module(C)
OUT = []; OKS = []
def P(x): x = f"[{time.time() - T0:4.0f} s] {x}"; OUT.append(x.split("] ", 1)[1]); print(x, flush=True)
def ctl(n, ok, m): OKS.append(bool(ok)); P(f"{'PASS' if ok else 'FAIL'} {n}: {m}")
P("harness loaded")
# ---------------- the harness projection as a matrix (Sigma is linear in the shell densities)
RG, RMID, RS, UU, RO, RN, RR = (NS[k] for k in ("RG", "RMID", "RS", "UU", "RO", "RN", "RR")); lr = np.log(RMID); W = np.zeros((len(RS), len(RMID)))
tw = np.ones(len(UU)); tw[[0, -1]] = 0.5
for i, R in enumerate(RS):
    U = math.acosh(max(RG[-1] / R, 1.0)); r = R * np.cosh(UU * U); w = 2 * tw * r * U * (UU[1] - UU[0]); x = np.log(r)
    lo, hi = x < lr[0], x > lr[-1]; k = ~lo & ~hi; W[i, 0] += w[lo].sum(); j = np.clip(np.searchsorted(lr, x[k], side="right") - 1, 0, len(lr) - 2); t = (x[k] - lr[j]) / (lr[j + 1] - lr[j])
    np.add.at(W[i], j, w[k] * (1 - t)); np.add.at(W[i], j + 1, w[k] * t)
VOL = 4 * math.pi * RMID ** 2 * np.diff(RG); lrs = np.log(RS); dl = np.diff(lrs)
def cyl_batch(M, grid):
    Sg = (np.diff(M, axis=1) / VOL) @ W.T; q = Sg * RS ** 2; cum = np.concatenate([np.zeros((len(M), 1)), np.cumsum(0.5 * (q[:, 1:] + q[:, :-1]) * dl, axis=1)], 1) * 2 * math.pi
    M2 = M[:, :1] + math.pi * RS[0] ** 2 * Sg[:, :1] + cum; return np.array([np.interp(np.log(grid), lrs, m) for m in M2])
slow = NS["cyl_from_M3"]
def fast(M3, grid=None): return cyl_batch(np.asarray(M3(RG), float)[None, :], RO if grid is None else grid)[0]
e = 0.0
for f in FOOTS:
    for arm in ("LAW", "DB", "core60"):
        for lg in (9.7, 11.05): m3 = M3_arm(arm)(f, 10 ** lg, 0.3); a, b = NS["esd_from_M2"](slow(m3)), NS["esd_from_M2"](fast(m3)); k = (RO > 0.03) & (RO < 5); e = max(e, float(np.max(np.abs(b / a - 1)[k])))
ctl("projection matrix against the harness, 0.03-5 Mpc", e <= 1e-6, f"max rel {e:.1e}")
NS["cyl_from_M3"] = fast
# ---------------- arms
GE = {"canonical": 1.191e-12 / 9.3603e-11, "alt": 1.191e-12 / 1.1312e-10}; PT = {}
def law_field(g):
    def M3(f, Mb, z, k=3, sup="R6cX", mult=1.0, t1=False):
        v = GE[f] if g == "web" else float(g)
        if v not in PT: PT[v] = C.PhantomTable(C.eN_of_g(v))
        rM = NS["rM_Mpc"](Mb, A0[f]); return lambda r: Mb * (1.0 + PT[v].Mph(np.asarray(r, float) / rM))
    return M3
def law_cut(Rc):
    def M3(f, Mb, z, *a, **k): m = M3_arm("LAW")(f, Mb, z); return lambda r: m(np.minimum(np.asarray(r, float), Rc))
    return M3
def law_half(f, Mb, z, *a, **k): m = M3_arm("LAW")(f, Mb, z); return lambda r: Mb + 0.5 * (m(r) - Mb)
ARMS = {"LAW": M3_arm("LAW"), "CAP60": M3_arm("core60"), "CAP100": M3_arm("core100"), "DB": M3_arm("DB"), "HALF": law_half, **{f"FIELD{g}": law_field(g) for g in ("0", "0.003", "0.005", "web", "0.03", "0.05")}, **{f"CUT{c}": law_cut(float(c)) for c in (3, 10, 30)}}
LG = np.round(np.arange(7.80, 12.801, 0.01), 2); LGH = np.round(np.arange(7.8, 12.81, 0.1), 1); out = dict(LG=LG, LGH=LGH, g_web=np.array([GE[f] for f in FOOTS]))
def host_of(M3, lg):                                        # nwt12_build.py's host_of
    Rh = min(3.0, math.sqrt(NS["G"] * 10 ** lg * NS["MS"] / 1e-15) / NS["MPC"]); s_ = 0.68 * Rh; c = fast(M3, NS["PG"])
    return NS["esd_from_M2"](c[0] * (RN > s_) + NS["frac"](RN[:, None], s_, NS["PM"][None, :]) @ np.diff(c), RN)
NS["NCNT"] = NCNT; dnb = 0.095 + 0.5 * 0.15
for f in FOOTS:
    m3 = M3_arm("LAW")(f, 1e10, 0.3); e_ = NS["esd_from_M2"](fast(m3)); rM = NS["rM_Mpc"](1e10, A0[f]); k = (RO > 0.2) & (RO < 3); ref = (1e10 / rM / (4 * RO) + 0.5e10 / (math.pi * RO ** 2)) / 1e12
    d = float(np.max(np.abs(e_ / ref - 1)[k])); ctl(f"LAW against its closed form V^2/(4 G R) + M_b/(2 pi R^2) [{f}], 0.2-3 Mpc", d <= 0.01, f"max rel {d:.1e}")
    for nm, M3 in [("B", M3_BASE)] + list(ARMS.items()):
        if nm != "B":
            out[f"T|{nm}|{f}"] = np.array([NS["esd_from_M2"](x) for x in cyl_batch(np.array([np.broadcast_to(M3(f, 10 ** l, 0.3)(RG), RG.shape) for l in LG]), RO)])
            out[f"H|{nm}|{f}"] = np.array([host_of(M3(f, 3 * 10 ** l, 0.3), l) for l in LGH])
        NS["M3_formB"] = M3; NS["_cache"].clear()
        try:
            cl = NS["components"]("B", f, 3, "central", "R6cX")
            full = [NS["nb_esd"](NCNT[i], NS["nb_M3list"]("B", f, 3, b["z"], dnb, "R6cX")) for i, b in enumerate(NS["BINS"])] if nm in ("B", "LAW", "FIELDweb") else [c["a1"] for c in cl]
        finally: NS["M3_formB"] = M3_BASE; NS["_cache"].clear()
        out[f"K|{nm}|{f}"] = np.array([[c["base"] for c in cl], [c["a1"] for c in cl], [c["host"] for c in cl], full]); P(f"[{f}] {nm} done")
    d = float(np.max(np.abs(out[f"T|FIELD0|{f}"] / out[f"T|LAW|{f}"] - 1))); ctl(f"external field 0 returns LAW [{f}]", d <= 1e-4, f"max rel {d:.1e}")
out["ok"] = np.array(all(OKS)); os.makedirs(os.path.join(HERE, "cache"), exist_ok=True); np.savez_compressed(os.path.join(HERE, "cache", "arms.npz"), **out)
P(f"controls {sum(OKS)} of {len(OKS)}"); open(os.path.join(HERE, "syn1_build.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0 if all(OKS) else 1)
