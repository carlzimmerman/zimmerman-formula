#!/usr/bin/env python3
"""DIP1: dipole radiation and strong-equivalence violation of the CONE1 khronon window (the item PFT1 left NOT EVALUABLE).

Charter FROZEN_CRITERIA.md; addendum CHARTER_ADDENDUM_A1.md (premise P-K as read, formulas, systems, bounds, M3).
Reuses three unedited slices of the committed PFT1 script (which executes C5's c5_health.py unedited up to H4):
its start up to the "O1 + O2" banner, detpoly_gen/roots_of, and the O4 block up to the graded loop. Both files must
equal HEAD. The dipole enters by rebinding the two names (QB, Jquad) that the solver looks up at call time.
Checks: D0a kernel calibration; D0b radiation paths; D1 sensitivities; D2 dipole radiation; D3 strong equivalence;
D4 margin; D5 window (information, normal run only). Information only; frozen v3s kappa = 1/2 FITTED; canonical and
alt footings computed separately, never pooled. Output files carry no wall-clock times.

  OMP_NUM_THREADS=1 nice -n 10 python3 -I -B dip1_dipole.py [--mutate M1|M2|M3]
"""
import hashlib, json, os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL_PF = "closure_2026_12_19/PFT1_preferred_frame_tests/pft1_frame.py"
REL_C5 = "covariant_push_2026_10_22/C5_health/c5_health.py"
PF = os.path.join(ROOT, REL_PF)
MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
assert MUT in (None, "M1", "M2", "M3"), MUT
TAG = f"_MUTATE_{MUT}" if MUT else ""
OUTF = os.path.join(HERE, f"dip1_dipole{TAG}.out")
JSONF = os.path.join(HERE, f"dip1_results{TAG}.json")
T_START = time.time()

# ------------------------------------------------------------------ committed machinery, unedited, equal to HEAD
blobs = {}
for rel in (REL_PF, REL_C5):
    disk = open(os.path.join(ROOT, rel), "rb").read()
    head = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True)
    if head.returncode != 0 or head.stdout != disk:
        sys.exit(f"NOT EVALUABLE: {rel} is not the file committed at HEAD")
    blobs[rel] = hashlib.sha256(disk).hexdigest()

src = open(PF).read()
B1 = "# =========================================================================== O1 + O2"
B2a, B2b = "def detpoly_gen(Cs, R, deg=24):", "def tensor_dev(par, kv):"
B3a = "# =========================================================================== O4: radiation into non-tensor modes"
B3b = "O4, o4w, o4_ok_n = {}, mp.mpf(0), True"
for b in (B1, B2a, B2b, B3a, B3b):
    assert src.count(b) == 1, b
lib_src = src[:src.index(B1)] + "\n" + src[src.index(B2a):src.index(B2b)] + "\n" + src[src.index(B3a):src.index(B3b)]
g = {"__name__": "pft1lib", "__file__": PF}
_argv, _out = sys.argv, sys.stdout
sys.argv, sys.stdout = [PF], open(os.devnull, "w")        # PFT1's own --mutate switch must stay off
try:
    exec(compile(lib_src, PF, "exec"), g)
finally:
    sys.stdout.close()
    sys.argv, sys.stdout = _argv, _out

mp = g["mp"]
assert mp.mp.dps == 300 and g["MUT"] is None and g["ALPHA"] == 0 and g["XIT"] == 1
M_at, src_vec, pfree, radiation = g["M_at"], g["src_vec"], g["pfree"], g["radiation"]
bg_a, bg_b, THS = g["bg_a"], g["bg_b"], g["THS"]
BETA, LSTAR_M, c_SI, GMSUN, MSUN_KG = g["BETA"], g["LSTAR_M"], g["c_SI"], g["GMSUN"], g["MSUN_KG"]
QB_ORIG, JQ_ORIG = g["QB"], g["Jquad"]

FOOTS = ["canonical", "alt"]
CANDS = {"subluminal (eta = 1.25 gamma_L)": "1.25", "superluminal causal (eta = 0.99 gamma_L)": "0.99"}
ALPHA_T = mp.mpf("1e-2") if MUT == "M1" else mp.mpf(0)      # M1: BPS alpha a_i a^i added to the theory, P kept
SUBTRACT = MUT != "M2"                                       # M2: reference subtraction dropped
DV = mp.mpf("1e-25")
PK_HOLDS = True                                              # addendum A1 sec. 1: premise P-K holds as read

lines, checks, res = [], [], {"mutate": MUT, "blobs_sha256": blobs, "premise_PK_holds_as_read": PK_HOLDS}
def log(s):
    print(s, flush=True); lines.append(s)
def check(cid, ok, val, thr):
    checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
    log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")
def ns(x, n=4): return mp.nstr(x, n)

log(f"DIP1  mutate={MUT}  beta={ns(BETA, 3)} gamma_F=gamma_L mu_K=0 L*=24 pc; candidates eta/gamma_L = "
    f"{list(CANDS.values())}; added alpha (theory side) = {ns(ALPHA_T, 3)}; reference subtraction = {SUBTRACT}")
log(f"  PFT1 C0 reproduced inside the reused slice: {bool(g['c0ok'])} (U k^2/m = {ns(g['G_norm'], 12)})")

# ------------------------------------------------------------------ the self-interaction kernel and kappa
def Lself(par, kv, v, alpha, nf):
    """L(k, v) = -1/2 c(v)^T M(omega = k v_z, k)^-1 c(v): self-interaction of a source moving with velocity v."""
    c = src_vec(mp.mpf(1), v, nf)
    Phi = -mp.lu_solve(M_at(par, mp.mpf(kv) * v[2], kv, alpha=alpha, nf=nf), c)
    return mp.re(sum(c[i] * Phi[i] for i in range(nf))) / 2

def kappa_raw(par, kv, alpha, nf):
    """v^2 coefficient of L(k, v)/L(k, 0), averaged over the three directions of v."""
    L0 = Lself(par, kv, (0, 0, 0), alpha, nf)
    parts = []
    for ax in range(3):
        vp, vm = [0, 0, 0], [0, 0, 0]
        vp[ax], vm[ax] = DV, -DV
        parts.append((Lself(par, kv, tuple(vp), alpha, nf) + Lself(par, kv, tuple(vm), alpha, nf) - 2 * L0)
                     / (2 * DV ** 2) / L0)
    return sum(parts) / 3

_ref = {}
def kappa(par, kv, alpha, bv=BETA, nf=10):
    """kappa = kernel coefficient minus the P-free alpha = 0 reference at the same lambda' (Lorentz kinematics only)."""
    key = (mp.nstr(kv, 40), mp.nstr(bv, 40))
    if key not in _ref:
        _ref[key] = kappa_raw(pfree(bv), kv, 0, 7)
    return kappa_raw(par, kv, alpha, nf) - (_ref[key] if SUBTRACT else 0)

# ------------------------------------------------------------------ D0a: kernel calibration (P-free khronometric)
K0 = mp.mpf("1e6")
PAIRS = (("1e-6", "1e-3"), ("1e-5", "1e-2"), ("1e-4", "1e-3"))
d0a_rows, d0a_ok, signs, d0a_worst = [], True, set(), mp.mpf(0)
for a_s, l_s in PAIRS:
    av, lv = mp.mpf(a_s), mp.mpf(l_s)
    kap = kappa(pfree(lv), K0, av, bv=lv, nf=7)
    tgt = (-4 * av - mp.mpf(2) / 3 * av * (av - lv) / (2 * lv)) / 2      # (alpha1 - 2 alpha2/3)/2, BPS / Yagi et al.
    tol = 10 * max(av, lv)
    ep, em = abs(kap / tgt - 1), abs(kap / (-tgt) - 1)
    sgn, err = (1, ep) if ep <= em else (-1, em)
    signs.add(sgn); d0a_worst = max(d0a_worst, err); d0a_ok &= err < tol
    d0a_rows.append({"alpha": a_s, "lambda'": l_s, "kappa": ns(kap, 10), "target_plus": ns(tgt, 10), "sign": sgn,
                     "rel_err": ns(err, 3), "tol": ns(tol, 3)})
    log(f"  D0a alpha={a_s} lambda'={l_s}: kappa {ns(kap, 8)} vs {'+' if sgn > 0 else '-'}(alpha1 - 2 alpha2/3)/2 = "
        f"{ns(sgn * tgt, 8)}; rel err {ns(err, 3)} < {ns(tol, 3)}: {err < tol}")
d0a_ok &= len(signs) == 1
res["D0a"] = {"rows": d0a_rows, "one_sign_for_all_pairs": len(signs) == 1, "sign": sorted(signs), "worst_rel_err": ns(d0a_worst, 3)}

# ------------------------------------------------------------------ D0b: radiation paths
def Jdip(Qb, wv, kv):
    c = mp.zeros(10, 1)
    c[1 + Qb] = 1                                            # unit current on N_x, N_y or N_z
    return c

def dip_power(par, w, alpha, nf=10):
    """solver power for the three unit currents on the shift, summed over modes, divided by w (A1 sec. 2)."""
    g["QB"], g["Jquad"] = [0, 1, 2], Jdip
    try:
        rad = radiation(par, (2 * w if MUT == "M3" else w), alpha=alpha, nf=nf)   # M3: quadrupole frequency
    finally:
        g["QB"], g["Jquad"] = QB_ORIG, JQ_ORIG
    if rad is None:
        return None, None
    return sum(o["power"] for o in rad) / w, rad

d0bi_rows, d0bi_ok, d0bi_worst = [], True, mp.mpf(0)
for w_s in ("1e5", "1e6", "1e7"):
    wv = mp.mpf(w_s)
    rad = radiation(pfree(BETA), wv, alpha=0, nf=7)
    ten = sum(o["power"] for o in (rad or []) if abs(o["k_over_w"] - 1) < mp.mpf("1e-3"))
    err = abs(ten / (wv ** 5 / 2) - 1) if rad else mp.inf
    d0bi_worst = max(d0bi_worst, err); d0bi_ok &= err < mp.mpf("1e-6")
    d0bi_rows.append({"omega_Lstar": w_s, "tensor_power_over_w5": ns(ten / wv ** 5, 12), "rel_err": ns(err, 3)})
    log(f"  D0b(i) omega L* = {w_s}: tensor power / omega^5 = {ns(ten / wv ** 5, 12)} (GR 1/2); rel err {ns(err, 3)}")
res["D0b_i"] = {"rows": d0bi_rows, "worst_rel_err": ns(d0bi_worst, 3)}

d0bii_rows, d0bii_ok, d0bii_worst = [], True, mp.mpf(0)
for a_s, l_s in PAIRS:
    av, lv = mp.mpf(a_s), mp.mpf(l_s)
    cs = mp.sqrt((2 - av) * lv / (av * (2 + 3 * lv)))
    tgt = 2 / (cs ** 3 * av * (2 - av))                      # (3/2) C, C = 4/[3 c_s^3 alpha (2 - alpha)]
    pw, rad = dip_power(pfree(lv), mp.mpf("1e6"), av, nf=7)
    tol = 10 * max(av, lv)
    err = abs(pw / tgt - 1) if pw is not None else mp.inf
    d0bii_worst = max(d0bii_worst, err); d0bii_ok &= err < tol
    d0bii_rows.append({"alpha": a_s, "lambda'": l_s, "c_s": ns(cs, 8), "P_dip_over_Omega": ns(pw, 10) if pw is not None else None,
                       "target": ns(tgt, 10), "rel_err": ns(err, 3), "tol": ns(tol, 3),
                       "modes_k_over_w": [ns(o["k_over_w"], 8) for o in (rad or [])]})
    log(f"  D0b(ii) alpha={a_s} lambda'={l_s}: P_dip/Omega {ns(pw, 8) if pw is not None else None} vs (3/2) C = {ns(tgt, 8)} "
        f"(c_s {ns(cs, 6)}); rel err {ns(err, 3)} < {ns(tol, 3)}: {err < tol}")
res["D0b_ii"] = {"rows": d0bii_rows, "worst_rel_err": ns(d0bii_worst, 3)}

# ------------------------------------------------------------------ D1: sensitivities (Part P, leading order)
NS_BODIES = [(R, M) for R in ("1.0e4", "1.2e4", "1.4e4") for M in ("1.2", "1.4", "2.0")]
WD_BODIES = [("1e7", "0.2"), ("1e7", "1.0")]
KFACS = (mp.mpf(1) / 2, mp.mpf(1), mp.mpf(2))
C_NS, C_WD = mp.mpf("0.5"), mp.mpf("1e-3")
BGS = (("a (record: Galactic x_e, local g)", bg_a), ("b (local saturation)", bg_b))

def smax(foot, etaf, bodies, cap, kfacs=KFACS):
    worst, where = mp.mpf(0), None
    for bname, bf in BGS:
        for th in THS:
            for R_s, M_s in bodies:
                R = mp.mpf(R_s)
                par = bf(foot, R, th, bv=BETA, ef=mp.mpf(etaf), M_kg=mp.mpf(M_s) * MSUN_KG)
                for kf in kfacs:
                    kap = abs(kappa(par, kf * LSTAR_M / R, ALPHA_T))
                    if kap > worst:
                        worst, where = kap, f"{bname}; theta {ns(th, 4)}; R {R_s} m; M {M_s} Msun; kR {ns(kf, 3)}"
    return 2 * worst * cap, worst, where

SYSTEMS = {
    "PSR J1738+0333": dict(Pb_d="0.3547907398724", m1="1.46", m2="0.181", bound="0.198", kinds=("NS", "WD")),
    "PSR J0737-3039A/B": dict(Pb_d="0.1022515592973", m1="1.338185", m2="1.248868", bound="8.9e-5", kinds=("NS", "NS")),
}
DELTA_BOUND = mp.mpf("1.3e-6")
MARGIN = mp.mpf("1e6")
THS5 = THS + [3 * mp.pi / 4, mp.pi]

def dipole(foot, etaf, s_ns, s_wd, ths):
    """D2: dipole power / GR quadrupole power = (5/48) dsigma^2 [P_dip(Omega)/Omega] / v^2, worst over backgrounds, theta."""
    out = {}
    for name, S in SYSTEMS.items():
        Om = 2 * mp.pi / (mp.mpf(S["Pb_d"]) * 86400)
        mtot = mp.mpf(S["m1"]) + mp.mpf(S["m2"])
        v = (mp.mpf(GMSUN) * mtot * Om) ** (mp.mpf(1) / 3) / c_SI
        w, r_wz = Om * LSTAR_M / c_SI, c_SI / Om
        dsig = sum(s_ns if k_ == "NS" else s_wd for k_ in S["kinds"])
        worst, solved, wmodes = mp.mpf(0), True, None
        for bname, bf in BGS:
            for th in ths:
                pw, rad = dip_power(bf(foot, r_wz, th, bv=BETA, ef=mp.mpf(etaf), M_kg=mtot * MSUN_KG), w, ALPHA_T)
                if pw is None:
                    solved = False; continue
                if pw >= worst:
                    worst, wmodes = pw, [(ns(o["k_over_w"], 6), o["mult"], ns(o["power"] / w, 4)) for o in rad]
        frac = mp.mpf(5) / 48 * dsig ** 2 * worst / v ** 2
        out[name] = {"v_over_c": v, "omega_Lstar": w, "P_dip_over_Omega_worst": worst, "dsigma": dsig, "fraction": frac,
                     "bound": mp.mpf(S["bound"]), "solved": solved, "worst_modes": wmodes}
    return out

D1, D2, D3 = {}, {}, {}
d2_ok = d3_ok = d4_ok = True
for foot in FOOTS:
    for cname, etaf in CANDS.items():
        key = f"{foot} | {cname}"
        s_ns, k_ns, w_ns = smax(foot, etaf, NS_BODIES, C_NS)
        s_wd, k_wd, w_wd = smax(foot, etaf, WD_BODIES, C_WD)
        D1[key] = {"s_max_neutron_star": ns(s_ns, 4), "max_abs_kappa_neutron_star": ns(k_ns, 4), "at_NS": w_ns,
                   "s_max_white_dwarf": ns(s_wd, 4), "max_abs_kappa_white_dwarf": ns(k_wd, 4), "at_WD": w_wd}
        log(f"  D1 {key}: s_max(NS) = {ns(s_ns, 4)} (max|kappa| {ns(k_ns, 4)} at {w_ns}); "
            f"s_max(WD) = {ns(s_wd, 4)} (max|kappa| {ns(k_wd, 4)} at {w_wd})")
        dd = dipole(foot, etaf, s_ns, s_wd, THS5)
        D2[key] = {}
        for name, o in dd.items():
            ok = o["solved"] and o["fraction"] < o["bound"]
            okm = o["solved"] and o["fraction"] * MARGIN ** 2 < o["bound"]
            d2_ok &= ok; d4_ok &= okm
            D2[key][name] = {"fraction": ns(o["fraction"], 4), "bound": ns(o["bound"], 4), "pass": bool(ok),
                             "fraction_with_margin": ns(o["fraction"] * MARGIN ** 2, 4), "pass_with_margin": bool(okm),
                             "dsigma": ns(o["dsigma"], 4), "P_dip_over_Omega_worst": ns(o["P_dip_over_Omega_worst"], 6),
                             "v_over_c": ns(o["v_over_c"], 6), "omega_Lstar": ns(o["omega_Lstar"], 6),
                             "all_roots_solved": bool(o["solved"]), "worst_modes(k/w, mult, P/Omega)": o["worst_modes"]}
            log(f"  D2 {key} | {name}: dipole/GR = {ns(o['fraction'], 4)} (bound {ns(o['bound'], 4)}; dsigma {ns(o['dsigma'], 4)}; "
                f"P_dip/Omega {ns(o['P_dip_over_Omega_worst'], 6)}; v/c {ns(o['v_over_c'], 5)}); with margin {ns(o['fraction'] * MARGIN ** 2, 4)}; "
                f"pass {ok}, with margin {okm}")
        delta = s_ns + s_wd
        ok3, ok3m = delta < DELTA_BOUND, delta * MARGIN < DELTA_BOUND
        d3_ok &= ok3; d4_ok &= ok3m
        D3[key] = {"abs_Delta_max": ns(delta, 4), "bound": ns(DELTA_BOUND, 4), "pass": bool(ok3),
                   "with_margin": ns(delta * MARGIN, 4), "pass_with_margin": bool(ok3m)}
        log(f"  D3 {key}: |Delta| <= {ns(delta, 4)} (bound {ns(DELTA_BOUND, 4)}); with margin {ns(delta * MARGIN, 4)}; "
            f"pass {ok3}, with margin {ok3m}")
res["D1"], res["D2"], res["D3"] = D1, D2, D3

# ------------------------------------------------------------------ D5: window (information; normal run only)
if MUT is None:
    D5 = {}
    for etaf in ("0.9", "0.5", "0.25", "0.1"):
        for foot in FOOTS:
            key = f"{foot} | eta/gamma_L = {etaf}"
            try:
                s_ns, _, _ = smax(foot, etaf, [("1.2e4", "1.4")], C_NS, kfacs=(mp.mpf(1),))
                s_wd, _, _ = smax(foot, etaf, [("1e7", "0.2")], C_WD, kfacs=(mp.mpf(1),))
                dd = dipole(foot, etaf, s_ns, s_wd, THS)
                D5[key] = {"s_max_neutron_star": ns(s_ns, 4), "s_max_white_dwarf": ns(s_wd, 4),
                           "abs_Delta_max": ns(s_ns + s_wd, 4)} | {
                    name: {"fraction": ns(o["fraction"], 4), "all_roots_solved": bool(o["solved"])} for name, o in dd.items()}
            except Exception as exc:                                   # information only: never stops the graded lines
                D5[key] = f"failed: {type(exc).__name__}"
            log(f"  D5 (info) {key}: {D5[key]}")
    res["D5_info"] = D5

# ------------------------------------------------------------------ checks and word
check("D0a", d0a_ok, f"worst rel err {ns(d0a_worst, 3)}; one sign for all pairs {len(signs) == 1} (sign {sorted(signs)})",
      "kappa = +-(alpha1 - 2 alpha2/3)/2 within 10 max(alpha, lambda'), same sign for the three pairs")
check("D0b(i)", d0bi_ok, f"worst rel err {ns(d0bi_worst, 3)}", "tensor power = omega^5/2 (GR quadrupole formula) to 1e-6")
check("D0b(ii)", d0bii_ok, f"worst rel err {ns(d0bii_worst, 3)}", "P_dip/Omega = (3/2) C (Yagi et al. Eq. 124) within 10 max(alpha, lambda')")
check("D2", d2_ok, "; ".join(f"{k_} {n_}: {v_['fraction']}" for k_, d_ in D2.items() for n_, v_ in d_.items()),
      "dipole/GR below 0.198 (PSR J1738+0333) and 8.9e-5 (double pulsar), both candidates, both footings")
check("D3", d3_ok, "; ".join(f"{k_}: {v_['abs_Delta_max']}" for k_, v_ in D3.items()), "|Delta| < 1.3e-6 (triple system)")
check("D4", d4_ok, "every s_max x 1e6", "D2 and D3 still pass")

if not (d0a_ok and d0bi_ok):
    word = "NOT EVALUABLE"
elif d2_ok and d3_ok:
    word = "DIP1-PULSARS-PASS" if (PK_HOLDS and d0bii_ok and d4_ok) else "DIP1-PASS-LEADING-ORDER"
else:
    word = "DIP1-CANDIDATE-EXCLUDED"
res["checks"], res["word"] = checks, word
log(f"WORD: {word}")

rc = 0 if (MUT is None and all(c["pass"] for c in checks)) else 1
if MUT is not None:
    j1738 = [mp.mpf(d_["PSR J1738+0333"]["fraction"]) for d_ in D2.values()]
    bites = {"M1": max(j1738) > 1, "M2": d0a_worst > 1, "M3": d0bii_worst > mp.mpf("0.1")}[MUT]
    reg = {"M1": "D2 fraction for PSR J1738+0333 above 1", "M2": "D0a relative error above 1",
           "M3": "D0b(ii) relative error above 0.1"}[MUT]
    res["mutation"] = {"registered_bite": reg, "bites": bool(bites)}
    log(f"MUTATION {MUT}: registered bite ({reg}): {bool(bites)}")
log(f"exit {rc}")
open(OUTF, "w").write("\n".join(lines) + "\n")
json.dump(res, open(JSONF, "w"), indent=1, sort_keys=True)
print(f"[elapsed {time.time() - T_START:.0f} s]", file=sys.stderr)
sys.exit(rc)
