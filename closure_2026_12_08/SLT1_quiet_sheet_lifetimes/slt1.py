"""SLT1 stage A (criteria SLT1_CRITERIA.md, committed alone first): GQS1's cold-sheet instability at form B-T's setting.
    python3 -I -B slt1.py            -> slt1.json, slt1.out
    python3 -I -B slt1.py --mutate   -> slt1_MUTATE.json, slt1_MUTATE.out   (W_Q -> -W_Q)
gqs1.py's definitions are exec'd unchanged (its run block is not executed). S generalised to exponent n.
kappa = 1/2, 5.41, n and T* FITTED. Information only. Changes no gate word. Adopts nothing."""
import os, sys, json, math, random
HERE = os.path.dirname(os.path.abspath(__file__))
GQ = os.path.join(HERE, "..", "GQS1_gqumond_screen_matter_stability")
MUT = "--mutate" in sys.argv
argv = list(sys.argv); sys.argv = ["gqs1.py"]
L = {"__file__": os.path.join(GQ, "gqs1.py"), "__name__": "gqs1_lib"}
exec(open(os.path.join(GQ, "gqs1.py")).read().split('if MODE in ("main", "mutate"):')[0], L)
sys.argv = argv
import sympy as sp
G, MH, PC, YR, A0, GEXT, T_HOST, C23, W_Q, cs_iso = (L[k] for k in ("G", "MH", "PC", "YR", "A0", "GEXT", "T_HOST", "C23", "W_Q", "cs_iso"))
MU0 = 4e-7 * math.pi; UG = 1e-10
OUT = []; CHK = {}
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(nm, ok, m): CHK[nm] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {nm}: {m}")
SGN = -1.0 if MUT else 1.0
N_ADOPT, T_ADOPT, T_INFO = 0.7, 4.22e-26, 5.62e-26
LSC = 0.1 * PC; K = 10 / LSC

def S12(T, Tst, n):
    x = T / Tst; xn = x ** n
    S1 = -n * x ** (n - 1) / (Tst * (1 + xn) ** 2)
    S2 = (n * (1 - n) * x ** (n - 2) / (1 + xn) ** 2 + 2 * n * n * x ** (2 * n - 2) / (1 + xn) ** 3) / Tst ** 2
    return S1, S2
def sheet_c2(nH2, f, Tst, n, g0=None):
    rho = nH2 * 1e6 * 2.8 * MH; lam = 4 * math.pi * G * rho
    TF = math.sqrt(C23) * lam; _, S2 = S12(TF + T_HOST, Tst, n)
    W = SGN * W_Q(GEXT if g0 is None else g0, A0[f])
    return lam * 0.5 * W * C23 * S2, rho          # q = 1: N = (W/2)(2/3) S''
def tff(rho): return math.sqrt(3 * math.pi / (32 * G * rho))
def tg(c2, a2, k=K): return 1 / (k * math.sqrt(c2 - a2)) if c2 > a2 else math.inf

RES = {"mode": "mutate" if MUT else "main", "n": N_ADOPT, "Tstar": T_ADOPT, "k_per_m": K}
P(f"SLT1 stage A ({RES['mode']}): n {N_ADOPT}, T* {T_ADOPT:g} s^-2, g0 {GEXT:g}, k = 10/(0.1 pc)")
if not MUT:
    P("== Controls ==")
    # K2: sympy S''
    xs, ns, Ts = sp.symbols("x n Ts", positive=True); Tv = sp.Symbol("T", positive=True)
    Ssym = 1 / (1 + (Tv / Ts) ** ns); d1 = sp.diff(Ssym, Tv); d2 = sp.diff(Ssym, Tv, 2)
    rng = random.Random(20261208); e = 0.0
    for _ in range(5):
        xv = 10 ** rng.uniform(-3, 1); nv = rng.uniform(0.3, 1.5); Tsv = 4e-26
        a1, a2 = S12(xv * Tsv, Tsv, nv); sub = {Tv: sp.Float(xv * Tsv, 40), Ts: sp.Float(Tsv, 40), ns: sp.Float(nv, 40)}
        e = max(e, abs(a1 / float(d1.subs(sub)) - 1), abs(a2 / float(d2.subs(sub)) - 1))
    check("K2", e < 1e-12, f"S', S'' vs sympy at 5 random (x, n): max rel {e:.1e} (1e-12)")
    # K1: reproduce GQS1 at n = 1
    gj = json.load(open(os.path.join(GQ, "gqs1.json")))["b"]; e1 = 0.0
    for f, Tst in (("canonical", 3.65e-26), ("canonical", 4.22e-26), ("alt", 2.98e-26), ("alt", 3.16e-26)):
        ref = gj[f"{f}|{Tst!r}"]["M1"]["sheet"]; rho = Tst / (4 * math.pi * G); nH2 = rho / (2.8 * MH) * 1e-6
        c2, _ = sheet_c2(nH2, f, Tst, 1.0); cs = cs_iso(10, 2.33)
        ck = math.sqrt(c2) / 1e3; t = tg(c2, cs * cs) / YR
        e1 = max(e1, abs(ck / ref["cstar_kms"] - 1), abs(t / ref["tg_yr"] - 1))
        P(f"  K1 {f} T* {Tst:g}: c* {ck:.6f} (GQS1 {ref['cstar_kms']:.6f}) km/s; t_g {t:.6g} (GQS1 {ref['tg_yr']:.6g}) yr")
    check("K1", e1 < 1e-10, f"n = 1 reproduces GQS1's M1 sheet c* and t_g: max rel {e1:.1e} (1e-10)")
    # KP planted
    cs = cs_iso(10, 2.33); a2 = cs * cs + 0.5e3 ** 2
    c2, _ = sheet_c2(1e4, "alt", T_ADOPT, N_ADOPT); okA = c2 < a2
    cs40 = cs_iso(40, 2.33); okB = all(sheet_c2(nn, f, T_ADOPT, N_ADOPT)[0] < cs40 ** 2 for f in A0 for nn in (3e3, 1e4, 3e4))
    tpl = tg(4 * cs * cs, cs * cs); okC = abs(tpl * K * math.sqrt(3) * cs - 1) < 1e-10
    check("KP", okA and okB and okC, f"sigma_NT 0.5 sheet stable: {okA}; 40 K sheets stable: {okB}; planted c* = 2 c_s: t_g = 1/(k sqrt3 c_s): {okC}")

grid = [10 ** (2 + 0.05 * i) for i in range(81)]
for f in ("canonical", "alt"):
    P(f"\n== {f} (a0 {A0[f]:g}) ==")
    R = {}
    rho0 = T_ADOPT / (4 * math.pi * G); n0 = rho0 / (2.8 * MH) * 1e-6
    for lab, Tst in (("adopted", T_ADOPT), ("info_5.62e-26", T_INFO)):
        rho0 = Tst / (4 * math.pi * G); n0 = rho0 / (2.8 * MH) * 1e-6
        c2, _ = sheet_c2(n0, f, Tst, N_ADOPT); cs = cs_iso(10, 2.33)
        R[lab] = dict(nH2_frozen=n0, cstar_kms=math.copysign(math.sqrt(abs(c2)), c2) / 1e3, tg_yr=tg(c2, cs * cs) / YR, tff_yr=tff(rho0) / YR,
                      sigma_stab_kms=math.sqrt(max(c2 - cs * cs, 0)) / 1e3)
        P(f"  [{lab}] frozen sheet n_H2 {n0:.0f}: c* {R[lab]['cstar_kms']:+.4f} km/s; sigma_stab {R[lab]['sigma_stab_kms']:.4f}; t_g {R[lab]['tg_yr']:.3g} yr; t_ff {R[lab]['tff_yr']:.3g} yr")
    # density grid
    rows = []
    for nn in grid:
        c2, rho = sheet_c2(nn, f, T_ADOPT, N_ADOPT); c2g, _ = sheet_c2(nn, f, T_ADOPT, N_ADOPT, g0=3 * A0[f])
        r = dict(nH2=nn, cstar_kms=math.copysign(math.sqrt(abs(c2)), c2) / 1e3, cstar_g3a0_kms=math.copysign(math.sqrt(abs(c2g)), c2g) / 1e3, tff_yr=tff(rho) / YR)
        for TK in (7, 10, 12, 15):
            cs = cs_iso(TK, 2.33); r[f"sig_stab_{TK}K"] = math.sqrt(max(c2 - cs * cs, 0)) / 1e3
        cs = cs_iso(10, 2.33)
        for s in (0.0, 0.05, 0.1, 0.2):
            r[f"tg_10K_s{s}"] = tg(c2, cs * cs + (s * 1e3) ** 2) / YR
        rows.append(r)
    R["grid"] = rows
    P("  n_H2     c*(km/s)  c*(g0=3a0)  s_stab@10K  s_stab@15K  t_g(s=0)  t_g(s=0.1)  t_ff (yr)")
    for r in rows[::4]:
        P(f"  {r['nH2']:8.3g}  {r['cstar_kms']:+.4f}   {r['cstar_g3a0_kms']:+.4f}     {r['sig_stab_10K']:.4f}      {r['sig_stab_15K']:.4f}     {r['tg_10K_s0.0']:.3g}   {r['tg_10K_s0.1']:.3g}    {r['tff_yr']:.3g}")
    win = {}
    for TK in (7, 10, 12, 15):
        cs = cs_iso(TK, 2.33); inside = [r["nH2"] for r in rows if r["cstar_kms"] * 1e3 > cs]
        win[f"{TK}K"] = [min(inside), max(inside)] if inside else None
        P(f"  window c* > c_s({TK} K): {win[f'{TK}K']}")
    R["window"] = win
    # sigma_NT margins at the frozen density (graded rows for Lean)
    c2, rho0 = sheet_c2(T_ADOPT / (4 * math.pi * G) / (2.8 * MH) * 1e-6, f, T_ADOPT, N_ADOPT); cs = cs_iso(10, 2.33)
    R["margin_m2s2"] = {str(s): cs * cs + (s * 1e3) ** 2 - c2 for s in (0.0, 0.1, 0.2, 0.5)}
    R["margin_parts"] = dict(c2=c2, cs2=cs * cs)
    P("  margin c_s^2 + sigma_NT^2 - c*^2 at frozen density ((km/s)^2): " + ", ".join(f"s {s}: {v / 1e6:+.4f}" for s, v in R["margin_m2s2"].items()))
    # in-plane B information (A1's method: c*^2 depends on the wave direction, q = cos^4 phi)
    lam0 = 4 * math.pi * G * rho0; TF0 = math.sqrt(C23) * lam0; S1, S2 = S12(TF0 + T_HOST, T_ADOPT, N_ADOPT); W0 = SGN * W_Q(GEXT, A0[f])
    phis = [math.radians(i * 0.1) for i in range(901)]
    c2phi = [lam0 * 0.5 * W0 * C23 * (S2 * math.cos(p) ** 4 + S1 * (1 - math.cos(p) ** 4) / TF0) for p in phis]
    mag = {}
    for B in (10, 30):
        vA2 = (B * UG) ** 2 / (MU0 * rho0)
        for s in (0.0, 0.1):
            fast_ok = (cs * cs + (s * 1e3) ** 2 - c2phi[0] + vA2) > 0
            best = 0.0; bphi = None
            for p, cc in zip(phis, c2phi):
                a2 = cs * cs + (s * 1e3) ** 2 - cc; cth = math.sin(p)
                disc = math.sqrt(max((a2 + vA2) ** 2 - 4 * a2 * vA2 * cth ** 2, 0.0)); slow = 0.5 * (a2 + vA2 - disc)
                if -slow > best: best = -slow; bphi = math.degrees(p)
            t_t = 1 / (K * math.sqrt(best)) / YR if best > 0 else math.inf
            mag[f"B{B}_s{s}"] = dict(vA_kms=math.sqrt(vA2) / 1e3, k_normal_protected=fast_ok, tilted_tg_yr=t_t, phi_deg=bphi)
            P(f"  in-plane B {B} uG, sigma_NT {s}: v_A {math.sqrt(vA2) / 1e3:.3f} km/s; k-normal fast branch protected: {fast_ok}; worst tilted mode phi {bphi} deg, t_g {t_t:.3g} yr (t_ff {tff(rho0) / YR:.3g})")
    R["inplane_B_info"] = mag
    RES[f] = R
if MUT:
    anyw = any(r["cstar_kms"] > 0 for f in ("canonical", "alt") for r in RES[f]["grid"])
    check("MUTATE", not anyw, f"W_Q -> -W_Q leaves no density with c* > 0: {not anyw}")
RES["checks"] = CHK
tag = "_MUTATE" if MUT else ""
json.dump(RES, open(os.path.join(HERE, f"slt1{tag}.json"), "w"), indent=1)
open(os.path.join(HERE, f"slt1{tag}.out"), "w").write("\n".join(OUT) + "\n")
