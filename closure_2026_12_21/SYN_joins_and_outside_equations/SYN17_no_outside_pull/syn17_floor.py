"""SYN17 A: the least screen length L* from Pal 4, Pal 14 and NGC 2419 when NO outside pull enters the law. D10's own code (doors_push_2026_10_22/D10_native_Lstar), its isolated branch. python3 -B syn17_floor.py solve <foot> <cluster 0-3> <efe|iso> ; python3 -B syn17_floor.py read
Known answer: D10's stored tables with the Milky Way's pull give 21.68 / 22.85 pc through the same lines, and 'efe' re-solves cells of them. Information only; kappa = 1/2 and L* FITTED; footings never pooled."""
import os, sys, json, math, io, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, *[".."] * 3)); DD = os.path.join(REPO, "doors_push_2026_10_22", "D10_native_Lstar"); SC = os.environ["SYN17_SCRATCH"]; sys.path.insert(0, DD); args = sys.argv[1:]; src = open(DD + "/d10_native_lstar.py").read(); sys.argv = ["x"]
a, b, c, d = (src.index(s) for s in ("# ------------------------------------------------------------------ K1 sympy", "# ------------------------------------------------------------------ production", "def prior_of(pk, name):", 'if not MUT:\n    P("\\n--- L*_95')); G = {"__file__": DD + "/d10_native_lstar.py", "__name__": "d10"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:a], "head", "exec"), G)
S, np, GC, A0, PC, Msun = (G[k] for k in ("S", "np", "GC", "A0", "PC", "Msun")); UPSG = np.geomspace(0.1, 8.0, 15); LG = np.geomspace(2.0, 500.0, 24); GR = S.Grid2D(nper=24, Nt=16); OLD = json.load(open(DD + "/d10_native_lstar_results.json"))
if args[0] == "solve":
    foot, ic, kind = args[1], int(args[2]), args[3]; g = GC[ic]; a0 = A0[foot]; r = g["rhl"] * PC; xe = 0.0 if kind == "iso" else G["g_mw"](g["RGC"], 6e10, a0) / a0; unit = math.sqrt(a0 * r) / 1e3; IU = range(15) if kind == "iso" else (3, 9, 12); tab = np.full((3, 15, 26), np.nan); worst = 0
    for iu in IU:
        y = G["G"] * UPSG[iu] * g["LV"] * Msun / (r * r * a0); U = None
        for il, L in enumerate([0.0] + list(LG)): sv = S.Solver2D(GR, y, xe, L * PC / r, isolated=(kind == "iso")); U, res, _ = sv.solve() if U is None else sv.solve(U0=U); worst = max(worst, res); rf, gr = sv.field_monopole(); s2, v, wo = S.jeans(rf, gr, [g["Rbin"]]); tab[:, iu, il] = [s2[0], v, wo]
        s2, v, wo = S.jeans(rf, S.plummer_gN(rf, y), [g["Rbin"]]); tab[:, iu, 25] = [s2[0], v, wo]
    np.savez(f"{SC}/{kind}_{foot}_{ic}.npz", sig=np.sqrt(tab) * unit, worst=worst, xe=xe); print(kind, foot, g["name"], f"worst residual {worst:.1e}"); sys.exit()
O = open(HERE + "/syn17_floor.out", "w"); BAD = 0
def P(*x): print(*x, flush=True); print(*x, file=O, flush=True)
def ck(ok, m):
    global BAD; P(("PASS " if ok else "FAIL ") + m); BAD += not ok
G.update(UPSG=UPSG, LG=LG, SIGI=np.array(OLD["sigma_int_grid"]), LIK={(k.split("|")[0], float(k.split("|")[1])): np.array(v) for k, v in OLD["lik_tables"].items()}); exec(compile(src[c:d], "lik", "exec"), G)
N = [g["name"] for g in GC]; efe = {tuple(k.split("|")): np.array(v) for k, v in OLD["sigma_tables"].items()}; Z = {(f, i): np.load(f"{SC}/iso_{f}_{i}.npz") for f in A0 for i in range(4)}; iso = {(f, ek, N[i]): z["sig"] for (f, i), z in Z.items() for ek in ("E_lo", "E_mid", "E_hi")}; ck(max(float(z["worst"]) for z in Z.values()) < 1e-8, f"isolated solves converged: worst residual {max(float(z['worst']) for z in Z.values()):.1e}")
dv = max(np.nanmax(np.abs(np.load(f"{SC}/efe_{f}_{i}.npz")["sig"] / efe[f, "E_mid", N[i]] - 1)) for f in A0 for i in range(4)); ck(dv < 1e-3, f"cells with the Milky Way's pull solved again: largest difference from D10's table {dv:.1e}")
RES = {}
for nm, T in (("with the Milky Way's pull (D10)", efe), ("no outside pull", iso)):
    G["SIGT"] = T; P(f"\n{nm}")
    for f in A0:
        cell = {}
        for pk in ("P1", "P2", "P3"):
            for ek in (("E_lo", "E_mid", "E_hi") if T is efe else ("E_mid",)): x = G["chi2_curve"](f, ek, pk, 0.3, 0, G["PRIMARY"]); l, dd = G["L95"](x); cell[pk, ek] = l; P(f"   {f:9s} prior {pk} {ek if T is efe else '':5s}: least L* {l:7.2f} pc; chi2 above the best: no screen {dd[0]:6.2f}, 24 pc {np.interp(math.log(24), np.log(LG), dd[1:-1]):5.2f}, 90 pc {np.interp(math.log(90), np.log(LG), dd[1:-1]):5.2f}, Newton {dd[-1]:5.2f}")
        se = {f"binaries {b_}": G["L95"](G["chi2_curve"](f, "E_mid", "P1", b_, 0, G["PRIMARY"]))[0] for b_ in (0.0, 0.1, 0.3, 0.5)}; se.update({e_: G["L95"](G["chi2_curve"](f, "E_mid", "P1", 0.3, i, G["PRIMARY"]))[0] for i, e_ in enumerate(("profile", "virial", "Wolf"))}); se["without Pal 14 (post hoc: PAL1 reads it NOT EVALUABLE, tides)"] = G["L95"](G["chi2_curve"](f, "E_mid", "P1", 0.3, 0, ["Pal 4", "NGC 2419"]))[0]; se["the same, Wolf"] = G["L95"](G["chi2_curve"](f, "E_mid", "P1", 0.3, 2, ["Pal 4", "NGC 2419"]))[0]; se["all four"] = G["L95"](G["chi2_curve"](f, "E_mid", "P1", 0.3, 0, N))[0]; P(f"   {f:9s} other choices: " + ", ".join(f"{k} {v:.2f}" for k, v in se.items())); RES[nm, f] = (cell, se); iu = 9
        P(f"   {f:9s} speed spread at M/L {UPSG[iu]:.2f} [km/s], no screen / 24 pc / 30 pc / 90 pc / Newton: " + "; ".join(f"{n} " + " / ".join(f"{v:.2f}" for v in [T[f, 'E_mid', n][0, iu, 0]] + [float(np.interp(math.log(x), np.log(LG), T[f, 'E_mid', n][0, iu, 1:-1])) for x in (24, 30, 90)] + [T[f, 'E_mid', n][0, iu, 25]]) + f" (seen {[g for g in GC if g['name'] == n][0]['so']:.2f})" for n in N))
k = RES["with the Milky Way's pull (D10)", "canonical"][0]["P1", "E_mid"], RES["with the Milky Way's pull (D10)", "alt"][0]["P1", "E_mid"]; ck(abs(k[0] / 21.68 - 1) < 0.01 and abs(k[1] / 22.85 - 1) < 0.01, f"D10's central values come back: {k[0]:.2f} / {k[1]:.2f}")
for f in A0: l = RES["no outside pull", f][0]["P1", "E_mid"]; P(f"WORD {f}: {'NO CHANGE' if l <= 24 else 'L* MUST MOVE' if l <= 90 else 'G6 LOST'}  (least L* {l:.2f} pc; over the priors {min(RES['no outside pull', f][0].values()):.1f} to {max(RES['no outside pull', f][0].values()):.1f})")
P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(BAD > 0)
