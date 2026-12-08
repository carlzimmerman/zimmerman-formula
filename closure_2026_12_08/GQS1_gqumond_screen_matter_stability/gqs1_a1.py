"""GQS1 addendum A1 (criteria GQS1_A1_CRITERIA.md, committed alone first): the trace-free-key control row and the
magnetic / turbulent support rows for GQS1's M1 sheet.
    python3 -I -B gqs1_a1.py            -> gqs1_a1.json, gqs1_a1.out
    python3 -I -B gqs1_a1.py --mutate   -> gqs1_a1_MUTATE.json, gqs1_a1_MUTATE.out  (v_A applied for k parallel to B)
    python3 -I -B gqs1_a1.py --grade    -> gqs1_a1_grade.json, gqs1_a1_grade.out
gqs1.py's definitions are exec'd unchanged (its run block is not executed).
kappa = 1/2 and 5.41 FITTED. Information only. Changes no gate word. Adopts nothing."""
import os, sys, json, math, random
HERE = os.path.dirname(os.path.abspath(__file__))
argv = list(sys.argv); sys.argv = ["gqs1.py"]
L = {"__file__": os.path.join(HERE, "gqs1.py"), "__name__": "gqs1_lib"}
exec(open(os.path.join(HERE, "gqs1.py")).read().split('if MODE in ("main", "mutate"):')[0], L)
sys.argv = argv
import numpy as np, sympy as sp
G, MH, PC, YR, A0, TSTARS, GEXT, T_HOST, C23 = (L[k] for k in ("G", "MH", "PC", "YR", "A0", "TSTARS", "GEXT", "T_HOST", "C23"))
Nclosed, W_Q, cs_iso, second_var_H, hs, gs, Hmat = (L[k] for k in ("Nclosed", "W_Q", "cs_iso", "second_var_H", "hs", "gs", "Hmat"))
MODE = "grade" if "--grade" in argv else ("mutate" if "--mutate" in argv else "main")
MU0 = 4e-7 * math.pi; UG = 1e-10  # 1 microgauss in tesla
OUT = []; CHK = {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, m): CHK[n] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {n}: {m}")
SIGS = (0.1e3, 0.2e3, 0.5e3); BS = (10, 30, 100); GRADED_B = (10, 30); ORIENT = ("B-par", "B-perp-exact", "B-in-plane")

def branches(a2, vA2, cth):
    disc = math.sqrt(max((a2 + vA2) ** 2 - 4 * a2 * vA2 * cth ** 2, 0.0))
    return 0.5 * (a2 + vA2 - disc), 0.5 * (a2 + vA2 + disc)   # omega^2 / k^2
def mhd_matrix(a2, vA, th):
    k = np.array([0.0, 1.0]); va = vA * np.array([math.sin(th), math.cos(th)])   # (x, z), k along z
    M = np.zeros((2, 2))
    for j, e in enumerate(np.eye(2)):
        v = e; M[:, j] = (a2 + vA ** 2) * (k @ v) * k + (k @ va) ** 2 * v - (k @ va) * ((va @ v) * k + (k @ v) * va)
    return np.sort(np.linalg.eigvalsh(0.5 * (M + M.T)))

RES = {"mode": MODE}
if MODE in ("main", "mutate"):
    if MODE == "main":
        P("== Control TF: trace-free key ==")
        Ts, W, Th, lam, d = sp.symbols("Tstar W Th lam delta", positive=True)
        Hm = Hmat(hs); HTF = Hm - (Hm.trace() / 3) * sp.eye(3)
        TFk = sp.sqrt(sp.Rational(2, 3) * sum(HTF[i, j] ** 2 for i in range(3) for j in range(3)))
        Eg = sum(x * x for x in gs) + W / (1 + (TFk + Th) / Ts)
        sheet = {hs[0]: lam, hs[1]: 0, hs[2]: 0, hs[3]: 0, hs[4]: 0, hs[5]: 0}
        eps = sp.Symbol("e", real=True)
        Tline = sp.simplify(TFk.subs(sheet).subs(lam, lam + eps))
        d2T = sp.simplify(sp.diff(Tline, eps, 2))
        P(f"  key on the sheet line h nn: T_F = {Tline}; d2T/deps2 = {d2T}")
        N_sheet = second_var_H(Eg, (1, 0, 0))
        rows = {}
        for f in ("canonical", "alt"):
            for Tst in TSTARS[f]:
                Wv = W_Q(GEXT, A0[f]); l0 = sp.Float(Tst, 60)  # 60-digit evaluation (15-digit floats flipped the sphere-centre sign); rho0 = T*/(4 pi G): lambda = 4 pi G rho0 = T*
                vals = {Ts: sp.Float(Tst, 60), W: sp.Float(Wv, 60), Th: sp.Float(T_HOST, 60)}
                ns = sp.N(N_sheet.subs(sheet).subs({lam: l0}).subs(vals), 60); c2s = float(l0 * ns)
                fil = {hs[0]: l0 / 2, hs[1]: 0, hs[2]: 0, hs[3]: l0 / 2, hs[4]: 0, hs[5]: 0}
                nf = sp.N(second_var_H(Eg, (0, 0, 1)).subs(fil).subs(vals), 60); c2f = float(l0 * nf)
                dl = l0 * sp.Rational(1, 10 ** 8); sph = {hs[0]: l0 / 3 - 2 * dl, hs[1]: 0, hs[2]: 0, hs[3]: l0 / 3 + dl, hs[4]: 0, hs[5]: l0 / 3 + dl}
                nsp = sp.N(second_var_H(Eg, (1, 0, 0)).subs(sph).subs(vals), 60); c2c = float(l0 * nsp)
                rows[f"{f}|{Tst!r}"] = dict(sheet=c2s, filament=c2f, sphere_centre=c2c)
                P(f"  [{f} T* {Tst:.3g}] trace-free key: sheet c* {math.sqrt(c2s) / 1e3:+.4f} km/s; filament (k on axis) {math.copysign(math.sqrt(abs(c2f)), c2f) / 1e3:+.4f}; sphere-centre limit {math.copysign(math.sqrt(abs(c2c)), c2c) / 1e3:+.4f} (information)")
        check("TF", d2T == 0 and all(v["sheet"] > 0 for v in rows.values()), "trace-free key does not escape: linear along the sheet normal, sheet c*^2 > 0 on every row")
        RES["TF"] = rows
        P("== Control KM: branch formula vs 2x2 MHD eigen-solve ==")
        rng = random.Random(7); e = 0.0
        for _ in range(5):
            a2 = rng.uniform(-1, 1); vA = rng.uniform(0.1, 2); th = rng.uniform(0, math.pi / 2)
            ev = mhd_matrix(a2, vA, th); br = branches(a2, vA * vA, math.cos(th)); e = max(e, abs(ev[0] - br[0]), abs(ev[1] - br[1]))
        check("KM", e < 1e-10, f"max abs difference {e:.2e}")
    G0 = json.load(open(os.path.join(HERE, "gqs1.json")))
    phis = np.linspace(0, math.pi / 2, 901); RES["rows"] = {}; k0err = 0.0
    for f in ("canonical", "alt"):
        for Tst in TSTARS[f]:
            key = f"{f}|{Tst!r}"; a0 = A0[f]; rho = Tst / (4 * math.pi * G); cs = cs_iso(10, 2.33); Lc = 0.1 * PC; k = 10 / Lc
            tff = math.sqrt(3 * math.pi / (32 * G * rho)); W = W_Q(GEXT, a0); TF = math.sqrt(C23) * Tst
            c2 = np.array([Tst * Nclosed(W, math.cos(p) ** 4, TF, Tst) for p in phis])
            # K0
            g0 = G0["b"][key]["M1"]["sheet"]; k0err = max(k0err, abs(math.sqrt(c2[0]) / 1e3 / g0["cstar_kms"] - 1), abs(1 / (k * math.sqrt(c2[0] - cs * cs)) / YR / g0["tg_yr"] - 1))
            P(f"\n== {f} T* {Tst:.3g}: rho0 {rho:.3e} kg/m^3 (n_H2 {rho / (2.8 * MH) * 1e-6:.0f} cm^-3), sheet c*(normal) {math.sqrt(c2[0]) / 1e3:.4f} km/s, c_s {cs / 1e3:.4f}, t_ff {tff / YR:.4g} yr ==")
            R = {}
            for sg in SIGS:
                for B in BS:
                    vA = B * UG / math.sqrt(MU0 * rho)
                    for o in ORIENT:
                        best = 0.0; bphi = None
                        for p, cc in zip(phis, c2):
                            a2 = cs * cs + sg * sg - cc
                            if o == "B-perp-exact":
                                if p > 0: break
                                cth = 0.0
                            elif o == "B-par": cth = math.cos(p)
                            else: cth = math.sin(p)
                            if MODE == "mutate" and o == "B-par": w2 = a2 + vA * vA   # MUTATE: B 'supports' k parallel to B
                            else: w2 = branches(a2, vA * vA, cth)[0]
                            if -w2 > best: best = -w2; bphi = p
                        gam = k * math.sqrt(best) if best > 0 else 0.0; tg = 1 / gam if gam > 0 else math.inf
                        r = dict(sigma_kms=sg / 1e3, B_uG=B, vA_kms=vA / 1e3, orient=o, growth_speed_kms=math.sqrt(best) / 1e3, phi_deg=None if bphi is None else math.degrees(bphi),
                                 tg_yr=tg / YR, tff_yr=tff / YR, unstable=bool(gam > 0 and tg < tff), margin=(cs * cs + sg * sg - c2.max()) / 1e6)
                        R[f"{sg / 1e3}|{B}|{o}"] = r
                        P(f"  sigma_NT {sg / 1e3:.1f} B {B:>3} uG (v_A {vA / 1e3:.3f}) {o:13s}: growth speed {r['growth_speed_kms']:.4f} km/s at phi {r['phi_deg'] if r['phi_deg'] is None else round(r['phi_deg'], 1)} deg, t_g {r['tg_yr']:.3g} yr -> {'UNSTABLE' if r['unstable'] else 'stable'}  (c_s^2+sigma^2-c*^2max {r['margin']:+.4f} (km/s)^2)")
            RES["rows"][key] = R
    if MODE == "main": check("K0", k0err < 1e-10, f"sheet c* and t_g vs gqs1.json, max rel {k0err:.2e}")
    RES["checks"] = CHK
    nm = "gqs1_a1" if MODE == "main" else "gqs1_a1_MUTATE"
    json.dump(RES, open(os.path.join(HERE, nm + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, nm + ".out"), "w").write("\n".join(OUT) + "\n")

if MODE == "grade":
    J = json.load(open(os.path.join(HERE, "gqs1_a1.json"))); JM = json.load(open(os.path.join(HERE, "gqs1_a1_MUTATE.json")))
    ok = all(v for k_, v in J["checks"].items() if k_ != "TF"); W = {}; LEAN = {}
    for f in ("canonical", "alt"):
        keys = [k_ for k_ in J["rows"] if k_.startswith(f + "|")]
        graded = lambda R: {s: v for s, v in R.items() if v["B_uG"] in GRADED_B}
        mut = any(graded(J["rows"][k_])[s]["unstable"] != graded(JM["rows"][k_])[s]["unstable"] for k_ in keys for s in graded(J["rows"][k_]))
        CHK[f"MUTATE_{f}"] = mut; P(f"[{f}] MUTATE changes a verdict: {mut}")
        un = {}
        for k_ in keys:
            for s, v in graded(J["rows"][k_]).items():
                if v["unstable"]: un.setdefault((v["sigma_kms"], v["orient"]), set()).add(v["B_uG"])
        if not (ok and mut): w = "NOT EVALUABLE"
        elif not un: w = "M1 STABILISED BY OBSERVED SUPPORT"
        else:
            parts = []
            for sg in sorted({s for s, _ in un}):
                os_ = [f"{o} (B {', '.join(str(b) for b in sorted(un[(sg, o)]))} uG)" for o in ORIENT if (sg, o) in un]
                parts.append(f"sigma_NT {sg:g} km/s: " + "; ".join(os_))
            w = "M1 UNSTABLE IN " + " | ".join(parts)
        W[f] = w; P(f"[{f}] WORD: {w}")
        LEAN[f] = [(int(round(v["sigma_kms"] * 10)), v["B_uG"], ORIENT.index(v["orient"]), 1 if v["unstable"] else 0, int(math.ceil(v["tg_yr"] / v["tff_yr"] * 1e6)) if math.isfinite(v["tg_yr"]) else 10 ** 18)
                   for k_ in keys for v in graded(J["rows"][k_]).values()]
    json.dump(dict(words=W, lean=LEAN, checks=dict(J["checks"], **CHK)), open(os.path.join(HERE, "gqs1_a1_grade.json"), "w"), indent=1)
    open(os.path.join(HERE, "gqs1_a1_grade.out"), "w").write("\n".join(OUT) + "\n")
