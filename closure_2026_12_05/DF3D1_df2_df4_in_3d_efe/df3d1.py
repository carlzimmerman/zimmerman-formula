"""DF3D1 -- DF2 and DF4 in 3D with the external field solved natively (no sweep).  Criteria FROZEN_CRITERIA.md; D1.
Run: python3 -I -B df3d1.py  (-> df3d1.out / .json);  python3 -I -B df3d1.py --mutate  (x_e x 0; df3d1_MUTATE.*).
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import os, sys, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE); REPO = os.path.dirname(CL)
sys.path.insert(0, os.path.join(REPO, "doors_push_2026_10_22", "D10_native_Lstar"))
import d10_solver as S  # noqa: E402 (unedited)
MUT = "--mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
G, MS, KPC = 6.674e-11, 1.989e30, 3.0857e19
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
LFLOOR = {"canonical": 21.68, "alt": 22.85}
DFG = {"DF2": dict(Ms=2.0e8, Re=2.0, obs=(8.5, 2.3, 3.1)), "DF4": dict(Ms=1.5e8, Re=1.6, obs=(6.3, 2.5, 1.6))}
MH = 1e11; MHB = (0.5, 1.0, 2.0)
SCEN = {"S-HST": dict(DF2=(21.7, 1.2), DF4=(20.0, 1.6), N1052=(20.4, 1.0)),
        "S-JWST": dict(DF2=(17.6, 0.6), DF4=(20.0, 1.6), N1052=(17.9, 0.5)),
        "S-SBF": dict(DF2=(21.7, 1.2), DF4=(20.0, 1.6), N1052=(21.3, 1.7))}
ON = json.load(open(os.path.join(CL, "MVG1_hosted_rows_under_move", "runs", "mvg1_run_ON.json")))
GRID = S.Grid2D(nper=17, Nt=16)
D3 = np.geomspace(50, 3000, 40)
FAIL = []

def zof(so, up, lo, sp):
    e = lo if so > sp else up
    return 2 * math.log(so / sp) / (2 * e / so)

def gwolf_from_solver(y, xe, Lam):
    sv = S.Solver2D(GRID, y, xe, Lam); sv.solve(tol=1e-11)
    if not (sv.res < 1e-10): FAIL.append((y, xe, Lam, sv.res))
    rf, gr = sv.field_monopole()
    return float(np.exp(np.interp(math.log(1.30477), np.log(rf), np.log(gr))))

R = dict(lane="DF3D1", mutate=MUT, footings={}); CHK = {}
P("=" * 100); P("DF3D1  DF2 / DF4 in 3D with the external field solved (no sweep)" + ("   *** MUTATE: x_e x 0 ***" if MUT else "")); P("=" * 100)
words = {}
for f, a0 in A0.items():
    P(f"\n--- footing {f}")
    rec = {}
    for nm, g in DFG.items():
        r12 = 4 / 3 * g["Re"] * KPC; aP = r12 / 1.30477
        y = G * g["Ms"] * MS / (aP ** 2 * a0); Lam = LFLOOR[f] * 3.0857e16 / aP
        so, up, lo = g["obs"]
        sig = lambda gg: math.sqrt(r12 * gg * a0 / 3) / 1e3
        sN = sig(float(S.plummer_gN(1.30477, y))); sI = sig(float(S.law_v(S.plummer_gN(1.30477, y))))
        ref = ON["footings"][f]["df"][nm]
        if f == "canonical":
            k1 = max(abs(sN / ref["sigma_pred_N"] - 1), abs(sI / ref["sigma_pred_iso"] - 1))
            CHK[f"K1_{nm}"] = k1 < 0.02
            P(f"[K1_{nm}] {'PASS' if k1 < 0.02 else 'FAIL'}  N {sN:.3f} vs RB2 {ref['sigma_pred_N']:.3f}; ISO {sI:.3f} vs RB2 {ref['sigma_pred_iso']:.3f} (max rel {k1:.4f})")
        dproj = ref["d_proj_kpc"]
        curves = {}
        for mb in MHB:
            sE = []
            for d in D3:
                gN = G * MH * mb * MS / (d * KPC) ** 2
                xe = 0.0 if MUT else 0.5 * (gN + math.sqrt(gN * gN + 4 * gN * a0)) / a0
                sE.append(sig(gwolf_from_solver(y, xe, Lam)))
            curves[mb] = np.array(sE)
        # at projection
        def sE_at(d, mb=1.0):
            return float(np.exp(np.interp(math.log(d), np.log(D3), np.log(curves[mb])))) if d >= D3[0] else float(curves[mb][0])
        zE = {mb: np.array([zof(so, up, lo, s) for s in curves[mb]]) for mb in MHB}
        dmax = {mb: (float(D3[np.where(np.abs(zE[mb]) < 2)[0].max()]) if (np.abs(zE[mb]) < 2).any() else None) for mb in MHB}
        sp_proj = sE_at(dproj); zp = zof(so, up, lo, sp_proj)
        P(f"  {nm}: d_proj {dproj:.1f} kpc; sigma_obs {so} (+{up}/-{lo}); N {sN:.2f} (z {zof(so, up, lo, sN):+.2f}); ISO {sI:.2f} (z {zof(so, up, lo, sI):+.2f})")
        P(f"      EFE at projection: {sp_proj:.2f} km/s (z {zp:+.2f}) -> {'consistent' if abs(zp) < 2 else 'INCONSISTENT'}")
        for mb in MHB:
            P(f"      MH x{mb}: sigma_EFE at d3 = 50 / 100 / 300 / 1000 / 3000 kpc: " + " / ".join(f"{sE_at(d, mb):.2f}" for d in (50, 100, 300, 1000, 3000))
              + f"; d3_max (|z| < 2) {dmax[mb]}")
        # scenarios
        rng = np.random.default_rng(20261205); sc = {}
        for sn, sv in SCEN.items():
            Dd = rng.normal(*sv[nm], 20000); Dh = rng.normal(*sv["N1052"], 20000)
            d3 = np.sqrt(dproj ** 2 + (1000 * (Dd - Dh)) ** 2)
            sp = np.exp(np.interp(np.log(np.clip(d3, D3[0], D3[-1])), np.log(D3), np.log(curves[1.0])))
            z = np.array([zof(so, up, lo, s) for s in sp]); pE = float((np.abs(z) < 2).mean())
            q = np.percentile(d3, [16, 50, 84])
            sc[sn] = dict(d3_16_50_84=[float(x) for x in q], P_EFE=pE)
            P(f"      {sn:7s}: d3 median {q[1]:.0f} kpc (16-84 % {q[0]:.0f}-{q[2]:.0f}); P_EFE {pE:.3f}")
        if abs(zp) >= 2 or all(v["P_EFE"] < 0.5 for v in sc.values()): w = "EFE FAILS"
        elif all(v["P_EFE"] >= 0.5 for v in sc.values()): w = "EFE SUFFICES (NO SWEEP NEEDED)"
        else: w = "DISTANCE DECIDES"
        P(f"      WORD [{nm}, {f}]{' (MUTATE: not a word)' if MUT else ''}: {w}")
        # K3
        if f == "canonical" and not MUT:
            k3a = abs(curves[1.0][-1] / sI - 1) < 0.05; k3b = all(sN <= s <= sI * 1.0001 for s in curves[1.0])
            CHK[f"K3_{nm}"] = bool(k3a and k3b)
            P(f"[K3_{nm}] {'PASS' if CHK[f'K3_{nm}'] else 'FAIL'}  EFE at 3000 kpc / ISO - 1 = {curves[1.0][-1] / sI - 1:+.4f}; EFE between N and ISO on the grid: {k3b}")
        if MUT:
            CHK[f"MUT_{nm}_{f}"] = bool(np.all(np.abs(curves[1.0] / sI - 1) < 0.01))
        rec[nm] = dict(sigma_N=sN, sigma_ISO=sI, sigma_EFE_proj=sp_proj, z_proj=zp, d3_max=dmax, scenarios=sc,
                       curve={str(mb): [float(x) for x in curves[mb]] for mb in MHB}, word=w)
    wd = [rec[n]["word"] for n in DFG]
    lw = ("STATIC FORM B HOSTS DF2 AND DF4" if all(w.startswith("EFE SUFFICES") for w in wd) else
          "STATIC FORM B DOES NOT HOST THEM" if any(w == "EFE FAILS" for w in wd) else "DISTANCE DECIDES")
    words[f] = lw; P(f"  LANE WORD [{f}]{' (MUTATE: not a word)' if MUT else ''}: {lw}")
    R["footings"][f] = dict(galaxies=rec, word=lw)
CHK["K2"] = not FAIL
P(f"\n[K2] {'PASS' if CHK['K2'] else 'FAIL'}  unconverged solves: {len(FAIL)}")
ok = all(CHK.values())
P(f"  gates: {'ALL PASS' if ok else 'FAIL: ' + str([k for k, v in CHK.items() if not v])}")
P("  kappa = 1/2 and 5.41 FITTED; adopts nothing. No line here says the data confirm, support or rule out a theory.")
R.update(d3_grid=[float(x) for x in D3], checks=CHK, words=words)
open(os.path.join(HERE, f"df3d1{TAG}.out"), "w").write("\n".join(OUT) + "\n")
json.dump(R, open(os.path.join(HERE, f"df3d1{TAG}.json"), "w"), indent=1, default=str)
sys.exit(0 if ok else 1)
