#!/usr/bin/env python3
"""PA21: the forest row for a mixed cold amount (PA20's hot fermion daughters as need / 5.41 of the cold amount, the cold
field as the rest), read through the record's two forest graders (CRITERIA.md, committed alone before this file).
Usage: OMP_NUM_THREADS=1 nice python3 -I -B pa21.py stage1 [--d1] [--mutate] | stage2 [--d1] [--dry]
--d1 applies DEPARTURES.md D1 (K3's w_c = 0 sub-test moved to a stage-2 robustness row; K5's PASS twin at f = 2e-4), with
its own outputs (pa21_stage1_D1.*); stage 2 under D1 needs pa21_stage1_D1.json READY and labels every word "under D1".
Stage 1 = controls K0 to K5 only (no number at PA20's share). Stage 2 runs once and refuses to run again.
--dry substitutes the planted case f = 0.5, x0 = 1 for PA20's share and the central x0 and writes only pa21_dry.out.
Other lanes' code is loaded from its source at pinned sha256, never re-typed; no lane is re-run; nothing is fetched.
kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word."""
import os, sys, io, json, math, time, hashlib, contextlib, resource, signal, textwrap, gc, importlib.util
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
BANNER = "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."
KAPPA = "kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word."
C_KMS = 299792.458
FILES = {
    "x22.py": "rebuild_2026_10_22/X22_cosmic_dust_window/x22_cosmic_dust_window.py",
    "x22_results.json": "rebuild_2026_10_22/X22_cosmic_dust_window/x22_cosmic_dust_window_results.json",
    "X22_FROZEN_CRITERIA.md": "rebuild_2026_10_22/X22_cosmic_dust_window/FROZEN_CRITERIA.md",
    "L346.json": "real_research/g03_audit_2026/L346_switch_forest_gate_results.json",
    "ss1_cosmo.py": "closure_2026_11_09/SS1_self_shielded_conversion/ss1_cosmo.py",
    "ss1_core.py": "closure_2026_11_09/SS1_self_shielded_conversion/ss1_core.py",
    "qx3_iter2.py": "closure_2026_11_06/QX3_cmb_growth/iter2_kq_dust/iter2.py",
    "frz5_refit.py": "closure_2026_11_13/FRZ5_forest_nuisance_refit/frz5_refit.py",
    "frz4_grade.py": "closure_2026_11_13/FRZ4_forest_flux_graded/frz4_grade.py",
    "frz3r_grade.py": "closure_2026_11_12/FRZ3R_blind_flux_forest_regrade/frz3r_grade.py",
    "frz1_forest.py": "closure_2026_11_10/FRZ1_forest_redistribution_at_z/frz1_forest.py",
    "FRZ1_FROZEN_CRITERIA.md": "closure_2026_11_10/FRZ1_forest_redistribution_at_z/FROZEN_CRITERIA.md",
    "frz1_canonical_MUTATE.json": "closure_2026_11_10/FRZ1_forest_redistribution_at_z/frz1_forest_canonical_MUTATE.json",
    "frz1_alt_MUTATE.json": "closure_2026_11_10/FRZ1_forest_redistribution_at_z/frz1_forest_alt_MUTATE.json",
    "f1a_canonical_cold.json": "closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_canonical_cold.json",
    "f1a_alt_cold.json": "closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_alt_cold.json",
    "pa20.py": "particle_path_a/PA20_cold_parent_decay_after_nucleosynthesis/pa20.py",
    "pa20_stage2.json": "particle_path_a/PA20_cold_parent_decay_after_nucleosynthesis/pa20_stage2.json",
    "COLD_SECTOR_SPEC.md": "rebuild_2026_10_22/COLD_SECTOR_SPEC_2026-10-24.md",
}
PIN = {
    "x22.py": "1a29c437fb72c0ffd32833a4e9d3875835b58cf8f9a57179ecf55e8cb34439c2",
    "x22_results.json": "9b51c494b3ff5551397acb0c9b7dcfc6e141928676e0c94df9b07fa244fa0de7",
    "X22_FROZEN_CRITERIA.md": "8b1779323f3aa0e8e350d95863232ecd223238521241ac53cf2eaae6ff197227",
    "L346.json": "e0be3821894cd776637da7a65596ba4c2230da487ade8eb47d703fa0efa352e4",
    "ss1_cosmo.py": "c42cbad75661b847eb7687b6ecec7b2f8ead782205259326add6ad00a1b4a980",
    "ss1_core.py": "2ef2092c016121a2d6aa323d72c9888fb04eba95cb3e3c55f46a90c52bf1b3e0",
    "qx3_iter2.py": "26b59e8013cab10ddca7efc806bd9ef3e3fdbb19de6c7b2e6fc5ca4f20d45dfc",
    "frz5_refit.py": "8be21ba6936bc6604749232efb2bb1d51c75ab38a0d9c648d048610b09369d68",
    "frz4_grade.py": "2069499f5fb5600154ccbb05ba2c4263a17096bddbae5ae1aa69dfbcd2f0580e",
    "frz3r_grade.py": "394cfe57d8e4bd4598eb30dde457bcf94e81bec58b20331069dfbafb65e5df16",
    "frz1_forest.py": "909f2d00f8f9380439fa64e43b016c8cedc225e228679118db32eccbc1fd707a",
    "FRZ1_FROZEN_CRITERIA.md": "e6417365f1c364f34295161ec687e80aef87fe765c604a870ae4bc1336e37002",
    "frz1_canonical_MUTATE.json": "8c9da354ec838329c38515d7b7d686e48386f70e713e1e8175cdfc2754d8be8d",
    "frz1_alt_MUTATE.json": "8b23530649a6a54ee91753fb969f1eaa497ef8516fc7c25c98ff0f2c06666fa1",
    "f1a_canonical_cold.json": "be1ac159038b9fdcede4155ab5fe9b059b605768c95289b6bfd42f39e481da98",
    "f1a_alt_cold.json": "e05f9cdbb978247c1030053cb7973bab9e846fb7a9d6946913ccf1c84117e222",
    "pa20.py": "bac1a74a5e26005cedc090f25fb0740e33acb605bc06ceaefcf9ea87a9849d4a",
    "pa20_stage2.json": "fabcf3a81b86b61874600d03714400992bb28a23b384e47230ea9e27a1024268",
    "COLD_SECTOR_SPEC.md": "330d464eb7cf795ef4ed8fb344bcb9afe0956cd3f3b19a79e54d04c78a637bd3",
}
CRIT_PREFIX = {"x22.py": "1a29c437fb72c0ff", "ss1_cosmo.py": "c42cbad75661b847", "frz5_refit.py": "8be21ba6936bc660",
               "pa20_stage2.json": "fabcf3a81b86b618", "pa20.py": "bac1a74a5e26005c", "COLD_SECTOR_SPEC.md": "330d464eb7cf795e"}
LINES = {"X22_FROZEN_CRITERIA.md": [(7, "is absent at linear order on FRW (Q6 D0, X4)")],
         "FRZ1_FROZEN_CRITERIA.md": [(28, "form B's linear content is the cold reference (rule 3)")],
         "COLD_SECTOR_SPEC.md": [(28, "| R1 | Dust-like from z ≈ 1100 at the cosmic abundance | Ω_c/Ω_b = 5.364 |")]}
FOOTS = ("canonical", "alt")
ADEC = 1.0 / 1091.0                     # QX28's baryon release, mix and reference alike
AREC = 1.0 / 1090.0                     # I3's recombination epoch
THR = 1e4                               # slaving threshold on J_h
DATA_MD5 = "33d7fc21bfd3d745ed71a0bbe80ca433"
MUT_CH0 = False                         # MUTATE: fermions' pressure switched off

OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
def rel(p): return os.path.relpath(p, REPO)
def absf(k): return os.path.join(REPO, FILES[k])
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()
def rss_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1e9 if sys.platform == "darwin" else 1e6)
def el(): return f"[{time.time() - T0:.0f} s, {rss_gb():.2f} GB]"

def pins_ok():
    hs = {k: sha(absf(k)) for k in PIN}
    bad = [k for k in PIN if hs[k] != PIN[k]]
    badp = [k for k, v in CRIT_PREFIX.items() if not PIN[k].startswith(v)]
    return hs, bad, badp

def cut(src, start, end, include_end=False):
    assert src.count(start) == 1, f"slice start not found exactly once: {start[:60]!r}"
    i = src.index(start); j = src.index(end, i)
    if include_end: j += len(end)
    return src[i:j]

# ================================================================== X22 (grader A): slices of its source, verbatim
def load_x22():
    src = open(absf("x22.py")).read()
    ns = {"math": math, "np": np, "solve_ivp": solve_ivp, "MUT": False}
    sl = {}
    sl["constants"] = cut(src, "G_SI, KPC946, MSUN946, PC946 = ", "\n\n\ndef r_ta")
    sl["r346_KB346"] = cut(src, 'runs346 = L346["numbers"]["runs"]', "bands = {}")
    sl["L319_line"] = cut(src, "h19 = 0.6736", "T2_53 = float(T2cut(K5, alpha_wdm(5.3)))\n", include_end=True)
    sl["forest_class"] = cut(src, "def forest_class(t2bins_by_z, t2k5_by_z):", "\n\n\ndef cut_class")
    sl["Ea_grow"] = cut(src, "OL946 = 1.0 - OM946", "\n\n\n# C2: c_s = 0 -> T2 == 1")
    ns["L346"] = json.load(open(absf("L346.json")))                      # X22's rd() of the same file, pinned
    for k in ("constants", "r346_KB346", "L319_line", "forest_class", "Ea_grow"):
        exec(compile(sl[k], f"x22_{k}", "exec"), ns)
    R = json.load(open(absf("x22_results.json")))
    ns["CSNEED_canonical"] = float(R["step3B"]["per_footing"]["canonical"]["3.0"]["cs_z0_kms"])
    ns["X22_P3_STORED"] = R["step3B"]["per_footing"]["canonical"]["3.0"]
    return ns, sl

# ================================================================== PA20 (loaded at its pin, its b2_f used)
def load_pa20():
    spec = importlib.util.spec_from_file_location("pa20_for_pa21", absf("pa20.py")); m = importlib.util.module_from_spec(spec)
    with contextlib.redirect_stdout(io.StringIO()): spec.loader.exec_module(m)
    J = json.load(open(absf("pa20_stage2.json")))
    return m, J

def omega_r():
    """photons from T_cmb 2.7255 K (SI) plus 3.044 massless neutrino species, in units of (100 km/s/Mpc)^2."""
    G, sig, c, MPC = 6.67430e-11, 5.670374419e-8, 299792458.0, 3.0856775814913673e22
    H100 = 1e5 / MPC; rho_c100 = 3 * H100 ** 2 / (8 * math.pi * G)
    og = 4 * sig * 2.7255 ** 4 / c ** 3 / rho_c100
    return og * (1 + 3.044 * 7 / 8 * (4 / 11) ** (4 / 3)), og
OMR, OMG = omega_r()

def mean_beta(x):
    """mean speed / c over a uniformly filled sea with top x = p / (m c): (3 / x^3) int_0^x u^3 / sqrt(1 + u^2) du."""
    r = math.sqrt(1 + x * x); return x * (r + 2) / (r + 1) ** 2     # = 3 / x^3 (r^3 / 3 - r + 2 / 3) = (r - 1)^2 (r + 2) / x^3, no cancellation

# ================================================================== the three-fluid solver (criteria section 3)
def sea_cs(x0, af, b2):
    def cs(a):
        if MUT_CH0: return 0.0
        x = x0 if a < af else x0 * af / a
        return C_KMS * math.sqrt(b2(x) / 3.0)
    return cs

def model(om, f, x0=None, zF1=None, b2=None, birth="INHERIT", start="rad", thr=THR, rtol=1e-8, ai_fac=2.0, wc0=1.0,
          cs=None, af="sea", adec=ADEC):
    if af == "sea": af = 1.0 / (x0 * zF1)
    if cs is None: cs = sea_cs(x0, af, b2)
    return dict(om=om, f=f, af=af, cs=cs, birth=birth, start=start, thr=thr, rtol=rtol, ai_fac=ai_fac, wc0=wc0, adec=adec)

def evolve(k, M, zouts, atol=1e-12):
    """k in 1/Mpc. Returns {z: delta_m or None (output before the start)}. State [dc, wc, dh, wh, db, wb] in N = ln a."""
    om = M["om"]; oR, oB, oD, oL = om["r"], om["b"], om["d"], om["L"]; oM = oB + oD
    f, af, birth, thr, csf, adec = M["f"], M["af"], M["birth"], M["thr"], M["cs"], M["adec"]
    hasH = f > 0
    def E2(a): return oR * a ** -4 + oM * a ** -3 + oL
    def phi(a):
        if not hasH: return 0.0
        if af is None or a >= af: return f
        return f * (a / af) ** 3
    def J(a):
        c = csf(a); return (c * k / (100.0 * a * math.sqrt(E2(a)))) ** 2
    st = M["start"]
    if st == "rad":
        aH = 100.0 * math.sqrt(oR) / (C_KMS * k); ai = M["ai_fac"] * aH
        dc = math.log(0.594 * ai / aH); wc = M["wc0"]
        dh, wh = (dc, wc) if birth == "INHERIT" else (0.0, 0.0)
        db = wb = 0.0
    elif st == "x22":
        ai = 1e-3; dc = wc = dh = wh = db = wb = ai
    elif st == "lenient":
        ai = 1e-3; dc = wc = db = wb = ai; dh = wh = 0.0
    else: raise ValueError(st)
    Ni = math.log(ai)
    zN = {z: math.log(1.0 / (1.0 + z)) for z in zouts}
    res = {z: None for z in zouts}
    Nl = sorted(set(N for N in zN.values() if N >= Ni))
    if not Nl: return res
    Nend = Nl[-1]
    bps = set()
    if hasH and af is not None and Ni < math.log(af) < Nend: bps.add(math.log(af))
    if adec > 0 and Ni < math.log(adec) < Nend: bps.add(math.log(adec))
    if hasH and math.isfinite(thr) and Nend > Ni:
        Ng = np.linspace(Ni, Nend, 3001)
        g = np.array([J(math.exp(N)) for N in Ng])
        if np.any(g > 0):
            fn = lambda N: math.log(max(J(math.exp(N)), 1e-300)) - math.log(thr)
            v = np.array([fn(N) for N in Ng])
            for i in np.where(np.sign(v[:-1]) * np.sign(v[1:]) < 0)[0]:
                bps.add(brentq(fn, Ng[i], Ng[i + 1], xtol=1e-12))
    edges = [Ni] + sorted(b for b in bps if Ni < b < Nend) + [Nend]
    y = np.array([dc, wc, dh, wh, db, wb], float)

    def parts(a):
        e2 = E2(a); p = phi(a)
        return e2, oD * (1 - p) * a ** -3 / e2, oD * p * a ** -3 / e2, oB * a ** -3 / e2, p
    def slaved_dh(a, yy):
        e2, Oc, Oh, Ob, p = parts(a); return 1.5 * (Oc * yy[0] + Ob * yy[4]) / (J(a) - 1.5 * Oh)
    def dm_of(a, yy, slaved):
        p = phi(a); dhv = slaved_dh(a, yy) if slaved else yy[2]
        return (oD * (1 - p) * yy[0] + oD * p * dhv + oB * yy[4]) / oM

    prev_slaved = None
    for si, (s0, s1) in enumerate(zip(edges[:-1], edges[1:])):
        am = math.exp(0.5 * (s0 + s1))
        slaved = bool(hasH and J(am) > thr)
        bfree = am > adec
        rr = 3.0 if (hasH and af is not None and am < af) else 0.0        # phi' / phi
        if prev_slaved and not slaved:                                     # release from the slaved value with w_h = 0
            y[2] = slaved_dh(math.exp(s0), y); y[3] = 0.0
        prev_slaved = slaved
        def rhs(N, yy):
            a = math.exp(N); e2, Oc, Oh, Ob, p = parts(a)
            dlnH = (-4 * oR * a ** -4 - 3 * oM * a ** -3) / (2 * e2)
            dcv, wcv, dhv, whv, dbv, wbv = yy
            if slaved: dhv = 1.5 * (Oc * dcv + Ob * dbv) / (J(a) - 1.5 * Oh); whv = 0.0
            S = 1.5 * (Oc * dcv + Oh * dhv + Ob * dbv)
            if birth == "INHERIT":
                inj_c = 0.0; inj_h = rr * (dcv - dhv); injw_h = rr * (wcv - whv)
            else:
                inj_c = rr * p / (1 - p) * dcv if rr else 0.0; inj_h = -rr * dhv; injw_h = -rr * whv
            out = [wcv + inj_c, -(2 + dlnH) * wcv + S, 0.0, 0.0, 0.0, 0.0]
            if hasH and not slaved:
                out[2] = whv + inj_h; out[3] = -(2 + dlnH) * whv + S - J(a) * dhv + injw_h
            if bfree:
                out[4] = wbv; out[5] = -(2 + dlnH) * wbv + S
            return out
        te = [N for N in Nl if (s0 < N <= s1) or (si == 0 and N == s0)]
        if si == 0 and Ni in te:
            res_z = [z for z, N in zN.items() if N == Ni]
            for z in res_z: res[z] = dm_of(math.exp(Ni), y, slaved)
            te = [N for N in te if N != Ni]
        tev = sorted(set(te + [s1]))
        sol = solve_ivp(rhs, (s0, s1), y, method="LSODA", rtol=M["rtol"], atol=atol, t_eval=tev)
        if not sol.success: raise RuntimeError(f"solver failed at k {k}: {sol.message}")
        for j, N in enumerate(sol.t):
            if N in te:
                for z, NN in zN.items():
                    if NN == N: res[z] = dm_of(math.exp(N), sol.y[:, j], slaved)
        y = sol.y[:, -1].copy()
    return res

# ================================================================== grader A pieces
def gradeA_points(X):
    return [float(k) for k in X["KB346"]] + [float(X["K5"])]

def omA(X):
    hh = X["HH"]; return dict(r=OMR, b=X["OB946"] * hh ** 2, d=X["OC946"] * hh ** 2, L=X["OL946"] * hh ** 2)

REFA_CACHE = {}
def runA(X, M, Mref):
    """T^2 at A's six bins and k5, z = 3 and 2. M, Mref: mix and all-cold models. Returns (tb, tk, word)."""
    hh = X["HH"]; ks = gradeA_points(X); key = json.dumps({k: (v if not callable(v) else "fn") for k, v in Mref.items()}, default=str)
    if key not in REFA_CACHE:
        REFA_CACHE[key] = [evolve(kh * hh, Mref, (3.0, 2.0)) for kh in ks]
    ref = REFA_CACHE[key]; mix = [evolve(kh * hh, M, (3.0, 2.0)) for kh in ks]
    tb, tk = {}, {}
    for z, zs in ((3.0, "3"), (2.0, "2")):
        t2 = [(mix[i][z] / ref[i][z]) ** 2 for i in range(len(ks))]
        tb[zs] = t2[:-1]; tk[zs] = t2[-1]
    return tb, tk, X["forest_class"](tb, tk)

def refA(X, start="rad"):
    return model(omA(X), 0.0, cs=lambda a: 0.0, af=None, start=start)

# ================================================================== grader B: FRZ5's slice (FRZ4 prefix -> FRZ3R -> SS1 as FRZ1 loads it)
def load_B(foot):
    src5 = open(absf("frz5_refit.py")).read()
    c5 = src5.index("# ------------------------------------------------------------------ reading G")
    g5 = {"__file__": absf("frz5_refit.py"), "__name__": "frz5_prefix_pa21"}
    a_ = sys.argv; sys.argv = ["frz5_refit.py", foot]
    try:
        with contextlib.redirect_stdout(io.StringIO()): exec(compile(src5[:c5], "frz5_prefix", "exec"), g5)
    finally: sys.argv = a_
    signal.signal(signal.SIGTERM, lambda s, f: sys.exit(143))              # nothing partial is written anywhere
    G3 = g5["G3"]; NS = g5["NS"]
    ss1 = open(absf("ss1_cosmo.py")).read()
    fe = cut(ss1, "def forest_eval(FD, bg, Rkz):", "\n\n# ================================================================== run")
    old = 'return dict(dchi2=dch, status="PASS" if dch <= 4 else "FAIL", r_min=float(r.min()), r_max=float(r.max()))'
    assert fe.count(old) == 1
    fe_r = fe.replace("def forest_eval(FD, bg, Rkz):", "def forest_eval_r(FD, bg, Rkz):").replace(old, old[:-1] + ", r=r.copy())")
    exec(compile(fe_r, "ss1_forest_eval_r", "exec"), NS)
    f1 = open(absf("frz1_forest.py")).read()
    mz1 = textwrap.dedent(cut(f1, '    OmC = pr["oc"] / HB ** 2; mk = 3.0; NUV = 1.12', '    RES["MUTATE"]["MZ1"]'))
    B = dict(foot=foot, g5=g5, NS=NS, FD=g5["FD"], BGB=g5["BGB"], forest_eval=g5["forest_eval"], forest_eval_r=NS["forest_eval_r"],
             refit=g5["refit"], chi2_w=g5["chi2_w"], NB=g5["NB"], KG=np.array(NS["KG"]), ZG=np.array(NS["ZG"]), pr=G3["pr"], HB=G3["HB"],
             mz1_src=mz1, M_is_MB=bool(NS["M"] is G3["MB"] and NS["REFBG"] is G3["BGB"]))
    return B

def omB(B):
    pr = B["pr"]; h = pr["h"]; return dict(r=OMR, b=pr["ob"], d=pr["oc"], L=h * h - pr["ob"] - pr["oc"] - OMR)

def T_grid(B, M, Mref_rows=None):
    """amplitude ratio on KG (1/Mpc) x ZG; T = 1 for outputs before a mode's start."""
    KG, ZG = B["KG"], B["ZG"]; zl = [float(z) for z in ZG]
    T = np.ones((len(KG), len(ZG))); rows = []
    for i, k in enumerate(KG):
        ref = Mref_rows[i] if Mref_rows is not None else None
        mix = evolve(float(k), M, zl); rows.append(mix)
        if ref is None: continue
        for j, z in enumerate(zl):
            if mix[z] is not None and ref[z] is not None: T[i, j] = mix[z] / ref[z]
    return T, rows

def ref_rows(B, Mref):
    return T_grid(B, Mref)[1]

def mz1(B):
    ns = dict(pr=B["pr"], HB=B["HB"], KG=B["KG"], ZG=B["ZG"], forest_eval=B["forest_eval"], FD=B["FD"], BGB=B["BGB"], np=np, math=math)
    exec(compile(B["mz1_src"], "frz1_mz1", "exec"), ns); return float(ns["m1"]["dchi2"])

def b2_word(rf):
    if rf["dchi2"] > 4: return f"FAILS AFTER REFIT (Delta chi^2 {rf['dchi2']:.3f})"
    if rf["honest"]: return "PASSES AFTER REFIT"
    return "HOLDS ONLY WITH A PARAMETER AT ITS BOUND OR BEYOND THE FROZEN SHIFT"

def gradeB(B, T):
    e = B["forest_eval_r"](B["FD"], B["BGB"], T); rf = B["refit"](e["r"])
    b1 = e["dchi2"]
    return dict(B1=b1, B1_word=(f"PASSES (Delta chi^2 {b1:.3f})" if b1 <= 4 else f"FAILS (Delta chi^2 {b1:.3f})"),
                B2=rf["dchi2"], B2_word=b2_word(rf), B2_honest=rf["honest"], B2_violations=rf["honesty_violations"][:8],
                B2_max_absA_minus1=rf["max_absA_minus1"], B2_max_abs_alpha=rf["max_abs_alpha"], B2_max_abs_dR=rf["max_abs_dR"],
                r_min=e["r_min"], r_max=e["r_max"])

# ================================================================== stage 1
def stage1(mutate, d1=False):
    global MUT_CH0
    MUT_CH0 = mutate
    P(BANNER)
    P(f"PA21 stage 1 (controls K0 to K5){' UNDER DEPARTURE D1 (DEPARTURES.md)' if d1 else ''}{' MUTATE: the fermions pressure switched off (c_h = 0)' if mutate else ''}. {KAPPA}")
    if d1: P("D1: K3's a_i sub-tests keep the 0.10 line, its w_c = 0 sub-test is printed only (a stage-2 robustness row); K5: f = 2e-4 -> PASS, f = 0.001 -> UNDECIDED, f = 0.5 -> FAIL (all x0 = 1).")
    P("No number at PA20's share is computed or printed here; planted cases only (f = 0.5, x0 = 1; f = 0.001); grader B only with T = 1 and FRZ1's 3 keV cut-off.")
    ck = {}; info = {}
    # ---------------- K0
    hs, bad, badp = pins_ok()
    X, sl = load_x22()
    pa20, J20 = load_pa20()
    lines_ok = True
    for k, lst in LINES.items():
        L = open(absf(k), encoding="utf-8").read().split("\n")
        for (n, s) in lst: lines_ok &= s in L[n - 1]
    t253 = float(X["T2_53"])
    pf = J20["per_foot"]
    pa20_ok = all(all(isinstance(pf[f][q], (int, float)) and math.isfinite(pf[f][q]) for q in ("share", "one_plus_zF", "x_max", "need")) for f in FOOTS)
    share_ok = all(abs(pf[f]["share"] - pf[f]["need"] / 5.41) <= 1e-9 for f in FOOTS)
    ck["K0"] = dict(pass_=bool(not bad and not badp and lines_ok and abs(t253 - 0.99519) <= 5e-6 and len(X["KB346"]) == 6 and pa20_ok and share_ok),
                    pins_bad=bad, criteria_prefix_bad=badp, lines_verbatim=lines_ok, T2_53=t253, KB346_hMpc=[float(k) for k in X["KB346"]],
                    k5_hMpc=float(X["K5"]), pa20_read=pa20_ok, share_equals_need_over_5_41=share_ok,
                    pa20_one_plus_zF={f: pf[f]["one_plus_zF"] for f in FOOTS}, pa20_x_max={f: pf[f]["x_max"] for f in FOOTS},
                    x22_slices={k: hashlib.sha256(v.encode()).hexdigest()[:16] for k, v in sl.items()})
    P(f"K0 pins: {'all ' + str(len(PIN)) + ' match' if not bad else 'DO NOT MATCH: ' + ', '.join(bad)}; criteria prefixes {'match' if not badp else 'DIFFER: ' + ', '.join(badp)}; "
      f"quoted lines {'found verbatim' if lines_ok else 'NOT FOUND'}")
    P(f"K0 X22 slices exec'd from its source (MUT False): forest_class, KB346 {np.round(X['KB346'], 4).tolist()} h/Mpc, k5 {X['K5']:.4f} h/Mpc, "
      f"T2_53 {t253:.8f} (line 0.99519 +- 5e-6) -> {'PASS' if ck['K0']['pass_'] else 'FAIL'}")
    P(f"K0 PA20 read (not recomputed): 1 + z_F {pf['canonical']['one_plus_zF']:.2f} / {pf['alt']['one_plus_zF']:.2f}, x_max {pf['canonical']['x_max']:.6f} / {pf['alt']['x_max']:.6f}; "
      f"share = need / 5.41 {'checked' if share_ok else 'FAILS'} (value not printed in stage 1)")
    P(f"     omega_r = {OMR:.6e} (photons {OMG:.6e} from T_cmb 2.7255 K, 3.044 species); X22 OM946 {X['OM946']:.5f}, OL946 {X['OL946']:.5f}, h {X['HH']}")
    # mean speed closed form (I3) against quadrature (added by the builder)
    mb_dev = max(abs(mean_beta(x) - 3 / x ** 3 * quad(lambda u: u ** 3 / math.sqrt(1 + u * u), 0, x, epsabs=0, epsrel=1e-13)[0]) / mean_beta(x)
                 for x in (1e-4, 1e-3, 0.0203, 0.1, 0.5, 1.0, 1.26, 3.0, 30.0))
    b2_dev = max(abs(pa20.b2_f(x) - 3 / x ** 3 * quad(lambda u: u ** 4 / (1 + u * u), 0, x, epsabs=0, epsrel=1e-13)[0]) / pa20.b2_f(x) for x in (0.01, 0.1, 0.5, 1.0, 3.0))
    info["mean_beta_closed_vs_quad"] = mb_dev; info["pa20_b2_vs_quad"] = b2_dev
    P(f"     (builder's check) mean beta closed form vs quadrature {mb_dev:.1e}; PA20's b2_f vs quadrature {b2_dev:.1e}")
    print(el(), flush=True)

    # ---------------- K1: solver vs X22's grow
    c0 = X["CSNEED_canonical"]; p = 3.0
    csx = lambda a: c0 * a ** (p - 0.5)
    hh = X["HH"]; omK = dict(r=0.0, b=X["OB946"] * hh ** 2, d=X["OC946"] * hh ** 2, L=X["OL946"] * hh ** 2)
    Mk = model(omK, 1.0, cs=csx, af=None, start="x22", thr=math.inf, adec=0.0)
    Mk0 = model(omK, 1.0, cs=lambda a: 0.0, af=None, start="x22", thr=math.inf, adec=0.0)
    dev = 0.0; mine = {}; theirs = {}
    for kh in gradeA_points(X):
        g1 = X["grow"](kh, csx, zout=(3.0, 2.0)); g0 = X["grow"](kh, lambda a: 0.0, zout=(3.0, 2.0))
        m1 = evolve(kh * hh, Mk, (3.0, 2.0)); m0 = evolve(kh * hh, Mk0, (3.0, 2.0))
        for z in (3.0, 2.0):
            a_ = (g1[z] / g0[z]) ** 2; b_ = (m1[z] / m0[z]) ** 2
            theirs[f"{kh:.4f}|{z}"] = a_; mine[f"{kh:.4f}|{z}"] = b_; dev = max(dev, abs(a_ - b_))
    k5 = float(X["K5"]); tk3, tk2 = mine[f"{k5:.4f}|3.0"], mine[f"{k5:.4f}|2.0"]
    printed_ok = (round(tk3, 3) == 0.998 and round(tk2, 3) == 0.989)
    ck["K1"] = dict(pass_=bool(dev <= 1e-4 and printed_ok), max_abs_dT2=dev, line=1e-4, T2_k5_z3_z2_mine=[tk3, tk2], x22_printed=[0.998, 0.989],
                    c_need_canonical=c0, p=p, per_point_mine=mine, per_point_x22_grow=theirs)
    P(f"K1 solver vs X22's own grow (called from its source; c_s = {c0:.2f} a^(p - 1/2), p = 3, start a = 1e-3, no radiation, baryons free): "
      f"max |dT^2| over k5 and six bins at z = 3, 2 = {dev:.2e} (line 1e-4); T^2(k5) z3/z2 = {tk3:.3f}/{tk2:.3f} (X22 printed 0.998/0.989) -> {'PASS' if ck['K1']['pass_'] else 'FAIL'}  {el()}")

    # ---------------- K2: limits
    oA = omA(X); RA = refA(X)
    zF = {f: pf[f]["one_plus_zF"] for f in FOOTS}
    k2a = 0.0
    for foot in FOOTS:
        M0 = model(oA, 0.0, x0=0.5, zF1=zF[foot], b2=pa20.b2_f)
        tb, tk, _ = runA(X, M0, RA); k2a = max(k2a, max(abs(math.sqrt(v) - 1) for z in tb for v in tb[z] + [tk[z]]))
    P(f"K2a f = 0 on grader A's points: max |T - 1| = {k2a:.1e}  {el()}")
    k2b = 0.0
    for foot in FOOTS:
        Mz = model(oA, 0.5, x0=0.5, zF1=zF[foot], b2=pa20.b2_f, cs=lambda a: 0.0)
        tb, tk, _ = runA(X, Mz, RA); k2b = max(k2b, max(abs(math.sqrt(v) - 1) for z in tb for v in tb[z] + [tk[z]]))
    P(f"K2b fermions' speed zero (planted f = 0.5, x0 = 0.5, INHERIT): max |T - 1| = {k2b:.1e} (line 1e-6)  {el()}")
    k2c = k2d = 0.0; k2c_rows = {}
    for foot in FOOTS:
        base = runA(X, model(oA, 0.5, x0=1.0, zF1=zF[foot], b2=pa20.b2_f), RA)
        lo = runA(X, model(oA, 0.5, x0=1.0, zF1=zF[foot], b2=pa20.b2_f, thr=1e3), RA)
        hi = runA(X, model(oA, 0.5, x0=1.0, zF1=zF[foot], b2=pa20.b2_f, thr=1e5), RA)
        rA = refA(X); rA["rtol"] = 1e-10
        tl = runA(X, model(oA, 0.5, x0=1.0, zF1=zF[foot], b2=pa20.b2_f, rtol=1e-10), rA)
        bins = lambda r: [v for z in ("3", "2") for v in r[0][z]]
        k2c = max(k2c, max(abs(a / b - 1) for a, b in zip(bins(lo), bins(hi))))
        k2d = max(k2d, max(abs(a / b - 1) for a, b in zip(bins(base), bins(tl))))
        k2c_rows[foot] = dict(thr1e3=bins(lo), thr1e5=bins(hi))
        P(f"K2c/d [{foot}] planted f = 0.5, x0 = 1: T^2 bins z3 thr 1e3 {np.round(lo[0]['3'], 5).tolist()} / thr 1e5 {np.round(hi[0]['3'], 5).tolist()}  {el()}")
    k2f = 0.0
    if True:  # f = 0 on grader B's whole KG x ZG grid, both footings' constants (no pipeline needed for the transfer itself)
        KG = np.logspace(-4, math.log10(200.0), 100); ZG = np.linspace(0.02, 20.0, 120)
        for foot in FOOTS:
            pr = json.load(open(absf(f"f1a_{foot}_cold.json")))["pars"]; h = pr["h"]
            oB_ = dict(r=OMR, b=pr["ob"], d=pr["oc"], L=h * h - pr["ob"] - pr["oc"] - OMR)
            Bfake = dict(KG=KG, ZG=ZG)
            rr = ref_rows(Bfake, model(oB_, 0.0, cs=lambda a: 0.0, af=None))
            T, _ = T_grid(Bfake, model(oB_, 0.0, x0=0.5, zF1=zF[foot], b2=pa20.b2_f), rr)
            k2f = max(k2f, float(np.max(np.abs(T - 1))))
        P(f"K2a' f = 0 on grader B's KG x ZG grid (both footings): max |T - 1| = {k2f:.1e}  {el()}")
    # information: the slaving threshold where it acts (k5 and grader B's grid at the planted f = 0.5, x0 = 1, transfer only)
    sl_info = {}
    for foot in FOOTS:
        lo = runA(X, model(oA, 0.5, x0=1.0, zF1=zF[foot], b2=pa20.b2_f, thr=1e3), RA); hi = runA(X, model(oA, 0.5, x0=1.0, zF1=zF[foot], b2=pa20.b2_f, thr=1e5), RA)
        pr = json.load(open(absf(f"f1a_{foot}_cold.json")))["pars"]; h = pr["h"]
        oB_ = dict(r=OMR, b=pr["ob"], d=pr["oc"], L=h * h - pr["ob"] - pr["oc"] - OMR)
        Bfake = dict(KG=np.logspace(-4, math.log10(200.0), 100), ZG=np.linspace(0.02, 20.0, 120))
        rr = ref_rows(Bfake, model(oB_, 0.0, cs=lambda a: 0.0, af=None))
        Tl, _ = T_grid(Bfake, model(oB_, 0.5, x0=1.0, zF1=zF[foot], b2=pa20.b2_f, thr=1e3), rr)
        Th, _ = T_grid(Bfake, model(oB_, 0.5, x0=1.0, zF1=zF[foot], b2=pa20.b2_f, thr=1e5), rr)
        zc = (Bfake["ZG"] >= 2.0) & (Bfake["ZG"] <= 4.6)
        sl_info[foot] = dict(k5_rel=max(abs(lo[1][z] / hi[1][z] - 1) for z in ("3", "2")), gridB_max_rel_T2=float(np.max(np.abs((Tl[:, zc] / Th[:, zc]) ** 2 - 1))))
    info["slaving_where_it_acts"] = sl_info
    P("     (information) slaving 1e3 vs 1e5 where it acts, planted f = 0.5, x0 = 1: " + "; ".join(
        f"{f} k5 {v['k5_rel']:.1e}, grader-B grid z 2-4.6 max rel T^2 {v['gridB_max_rel_T2']:.1e}" for f, v in sl_info.items()) + f"  {el()}")
    ck["K2"] = dict(pass_=bool(max(k2a, k2f) <= 1e-8 and k2b <= 1e-6 and k2c < 1e-3 and k2d < 1e-4),
                    f0_gradeA=k2a, f0_gradeB_grid=k2f, speed0=k2b, slaving_1e3_vs_1e5_rel=k2c, rtol_1e8_vs_1e10_rel=k2d, slaving_rows=k2c_rows)
    P(f"K2 f = 0: {max(k2a, k2f):.1e} (1e-8); speed 0: {k2b:.1e} (1e-6); slaving 1e3 vs 1e5: {k2c:.2e} rel (< 1e-3); rtol 1e-8 vs 1e-10: {k2d:.2e} rel (< 1e-4) "
      f"-> {'PASS' if ck['K2']['pass_'] else 'FAIL'}")

    # ---------------- K3: start
    k3 = 0.0; k3rows = {}
    for foot in FOOTS:
        Mb = model(oA, 0.5, x0=1.0, zF1=zF[foot], b2=pa20.b2_f); base = runA(X, Mb, RA)
        bins = lambda r: [v for z in ("3", "2") for v in r[0][z]]
        rows = {}
        for lab, kw, kwr in (("a_i = 1.5 a_H", dict(ai_fac=1.5), dict(ai_fac=1.5)), ("a_i = 4 a_H", dict(ai_fac=4.0), dict(ai_fac=4.0)),
                             ("w_c = 0 at start", dict(wc0=0.0), dict(wc0=0.0))):
            rM = refA(X); rM.update(kwr)
            v = runA(X, model(oA, 0.5, x0=1.0, zF1=zF[foot], b2=pa20.b2_f, **kw), rM)
            d = max(abs(a / b - 1) for a, b in zip(bins(v), bins(base))); rows[lab] = d; k3 = max(k3, d)
        k3rows[foot] = rows
        P(f"K3 [{foot}] planted f = 0.5, x0 = 1 (not a graded case): base T^2 bins z3 {np.round(base[0]['3'], 4).tolist()}, z2 {np.round(base[0]['2'], 4).tolist()}, "
          f"k5 z3/z2 {base[1]['3']:.4f}/{base[1]['2']:.4f}; largest relative change: " + "; ".join(f"{k} {v:.3f}" for k, v in rows.items()) + f"  {el()}")
    k3ai = max(v for f in FOOTS for l, v in k3rows[f].items() if l.startswith("a_i"))
    k3wc = max(k3rows[f]["w_c = 0 at start"] for f in FOOTS)
    if d1:
        ck["K3"] = dict(pass_=bool(k3ai < 0.10), max_rel_a_i=k3ai, line=0.10, w_c0_printed_not_a_line=k3wc, rows=k3rows, departure="D1")
        P(f"K3 start under D1: a_i sub-tests largest relative change {k3ai:.3f} (line 0.10); w_c = 0 sub-test {k3wc:.3f} (printed, not a READY line) -> {'PASS' if ck['K3']['pass_'] else 'FAIL'}")
    else:
        ck["K3"] = dict(pass_=bool(k3 < 0.10), max_rel=k3, line=0.10, rows=k3rows)
        P(f"K3 start: largest relative change of T^2 at the bins {k3:.3f} (line 0.10) -> {'PASS' if ck['K3']['pass_'] else 'FAIL'}")

    # ---------------- K5: twins on A
    k5r = {}
    for foot in FOOTS:
        t1 = runA(X, model(oA, 0.5, x0=1.0, zF1=zF[foot], b2=pa20.b2_f), RA)
        t2 = runA(X, model(oA, 0.001, x0=1.0, zF1=zF[foot], b2=pa20.b2_f), RA)
        k5r[foot] = dict(f05_x0_1=t1[2], f0001_x0_1=t2[2], f0001_worst_bin=min(v for z in t2[0] for v in t2[0][z]),
                         f0001_T2k5=[t2[1]["3"], t2[1]["2"]], f05_T2k5=[t1[1]["3"], t1[1]["2"]])
        P(f"K5 [{foot}] planted f = 0.5, x0 = 1 reads {t1[2]} (must FAIL); planted f = 0.001, x0 = 1 reads {t2[2]} (must {'UNDECIDED under D1' if d1 else 'PASS'}; "
          f"bins {min(v for z in t2[0] for v in t2[0][z]):.5f}-{max(v for z in t2[0] for v in t2[0][z]):.5f}, T^2(k5) z3/z2 {t2[1]['3']:.5f}/{t2[1]['2']:.5f} vs 0.99519)  {el()}")
    if d1:
        for foot in FOOTS:
            t4 = runA(X, model(oA, 2e-4, x0=1.0, zF1=zF[foot], b2=pa20.b2_f), RA)
            k5r[foot].update(f2e4_x0_1=t4[2], f2e4_worst_bin=min(v for z in t4[0] for v in t4[0][z]), f2e4_largest_bin=max(v for z in t4[0] for v in t4[0][z]),
                             f2e4_T2k5=[t4[1]["3"], t4[1]["2"]])
            P(f"K5 under D1 [{foot}] planted f = 2e-4, x0 = 1 reads {t4[2]} (must PASS; bins {k5r[foot]['f2e4_worst_bin']:.5f}-{k5r[foot]['f2e4_largest_bin']:.5f}, "
              f"T^2(k5) z3/z2 {t4[1]['3']:.5f}/{t4[1]['2']:.5f} vs 0.99519); f = 0.001 reads {k5r[foot]['f0001_x0_1']} (must UNDECIDED); f = 0.5 reads {k5r[foot]['f05_x0_1']} (must FAIL)")
        ck["K5"] = dict(pass_=bool(all(k5r[f]["f05_x0_1"] == "FAIL" and k5r[f]["f0001_x0_1"] == "UNDECIDED" and k5r[f]["f2e4_x0_1"] == "PASS" for f in FOOTS)),
                        rows=k5r, departure="D1")
    else:
        ck["K5"] = dict(pass_=bool(all(k5r[f]["f05_x0_1"] == "FAIL" and k5r[f]["f0001_x0_1"] == "PASS" for f in FOOTS)), rows=k5r)
    for foot in FOOTS:                                                     # information: the f = 0.001 twin at the central x0 = 0.5 (not the control)
        t3 = runA(X, model(oA, 0.001, x0=0.5, zF1=zF[foot], b2=pa20.b2_f), RA)
        info[f"K5_f0001_x0_0.5_{foot}"] = dict(word=t3[2], worst_bin=min(v for z in t3[0] for v in t3[0][z]), T2k5=[t3[1]["3"], t3[1]["2"]])
        P(f"     (information, not the control) planted f = 0.001 at x0 = 0.5 [{foot}]: {t3[2]} (bins min {info[f'K5_f0001_x0_0.5_{foot}']['worst_bin']:.5f}, "
          f"T^2(k5) z3/z2 {t3[1]['3']:.5f}/{t3[1]['2']:.5f})")
    P(f"K5 twins on A -> {'PASS' if ck['K5']['pass_'] else 'FAIL'}")

    # ---------------- K4: grader B wired as the record wires it (one footing at a time, freed after)
    k4 = {}
    for foot in FOOTS:
        B = load_B(foot)
        md5ok = B["FD"]["md5"] == DATA_MD5; n = int(B["FD"]["NB"])
        one = np.ones((len(B["KG"]), len(B["ZG"])))
        e1 = B["forest_eval"](B["FD"], B["BGB"], one)["dchi2"]
        er = B["forest_eval_r"](B["FD"], B["BGB"], one)
        rf1 = B["refit"](np.ones(B["NB"]))
        m = mz1(B); stored = json.load(open(absf(f"frz1_{foot}_MUTATE.json")))["MUTATE"]["MZ1"]["dchi2"]
        # forest_eval_r is forest_eval with r returned: same Delta chi^2 on the 3 keV case; FRZ5's whitened chi^2 equals it
        OmC = B["pr"]["oc"] / B["HB"] ** 2
        al = 0.049 * 3.0 ** -1.11 * (OmC / 0.25) ** 0.11 * (B["HB"] / 0.7) ** 1.22 / B["HB"]
        Tm = np.repeat(((1 + (al * B["KG"]) ** (2 * 1.12)) ** (-5 / 1.12))[:, None], len(B["ZG"]), 1)
        emr = B["forest_eval_r"](B["FD"], B["BGB"], Tm); cw = B["chi2_w"](emr["r"])
        grid_ok = bool(np.allclose(B["KG"], np.logspace(-4, math.log10(200.0), 100), rtol=0, atol=0) and np.allclose(B["ZG"], np.linspace(0.02, 20.0, 120), rtol=0, atol=0))
        prj = json.load(open(absf(f"f1a_{foot}_cold.json")))["pars"]
        k4[foot] = dict(md5_ok=md5ok, n_points=n, T1_dchi2=e1, T1_dchi2_r=er["dchi2"], T1_refit=rf1["dchi2"], MZ1_dchi2=m, MZ1_stored=stored,
                        MZ1_rel=abs(m / stored - 1), r_variant_equal=abs(emr["dchi2"] - m) <= 1e-9 * m, whitened_rel=abs(cw / m - 1),
                        pipeline_reference_is_F1A_B2=bool(all(abs(B["pr"][q] - prj[q]) == 0 for q in ("h", "ob", "oc"))), M_is_MB=B["M_is_MB"], grid_ok=grid_ok)
        v = k4[foot]
        v["pass_"] = bool(md5ok and n == 755 and e1 == 0.0 and er["dchi2"] == 0.0 and rf1["dchi2"] <= 1e-8 and v["MZ1_rel"] <= 0.01 and v["r_variant_equal"]
                          and v["whitened_rel"] <= 1e-8 and v["pipeline_reference_is_F1A_B2"] and v["M_is_MB"] and grid_ok)
        P(f"K4 [{foot}] data md5 {'ok' if md5ok else 'WRONG'}, {n} points; T = 1: Delta chi^2 {e1:.1e}, refit {rf1['dchi2']:.1e} (<= 1e-8); "
          f"FRZ1's 3 keV cut-off {m:.3f} vs stored {stored:.3f} (rel {v['MZ1_rel']:.1e}, line 1 %); r-returning copy of forest_eval equal "
          f"{v['r_variant_equal']}, FRZ5 whitened chi^2 rel {v['whitened_rel']:.1e}; reference = F1A B2 cold {v['pipeline_reference_is_F1A_B2']} -> {'PASS' if v['pass_'] else 'FAIL'}  {el()}")
        del B; gc.collect()
    ck["K4"] = dict(pass_=bool(all(k4[f]["pass_"] for f in FOOTS)), rows=k4)

    # ---------------- timing of one grader-B transfer grid at the planted f = 0.5, x0 = 1 (transfer only, never graded here)
    tt = {}
    for foot in ("canonical",):
        pr = json.load(open(absf(f"f1a_{foot}_cold.json")))["pars"]; h = pr["h"]
        oB_ = dict(r=OMR, b=pr["ob"], d=pr["oc"], L=h * h - pr["ob"] - pr["oc"] - OMR)
        Bfake = dict(KG=np.logspace(-4, math.log10(200.0), 100), ZG=np.linspace(0.02, 20.0, 120))
        t_ = time.time(); rr = ref_rows(Bfake, model(oB_, 0.0, cs=lambda a: 0.0, af=None)); tt["ref_grid_s"] = time.time() - t_
        t_ = time.time(); T_grid(Bfake, model(oB_, 0.5, x0=1.0, zF1=zF[foot], b2=pa20.b2_f), rr); tt["mix_grid_planted_s"] = time.time() - t_
    info["timing"] = tt
    P(f"     timing (planted f = 0.5, x0 = 1, transfer only, not passed to any grader): reference grid {tt['ref_grid_s']:.0f} s, mix grid {tt['mix_grid_planted_s']:.0f} s  {el()}")

    ready = all(v["pass_"] for v in ck.values())
    P(f"\nSTAGE 1: {'READY' if ready else 'NOT READY'} (" + ", ".join(f"{k} {'PASS' if v['pass_'] else 'FAIL'}" for k, v in ck.items()) + ")")
    if mutate: P("MUTATE: with the fermions' pressure off the planted f = 0.5 twin must read PASS and the stage NOT READY: "
                 + ("BITES" if (not ready and all(k5r[f]["f05_x0_1"] == "PASS" for f in FOOTS)) else "DOES NOT BITE"))
    P(f"wall {time.time() - T0:.0f} s, peak RSS {rss_gb():.2f} GB. {KAPPA}")
    sfx = "_D1" if d1 else ""
    if mutate:
        open(os.path.join(HERE, f"pa21_stage1{sfx}_MUTATE.out"), "w").write("\n".join(OUT) + "\n")
    else:
        J = dict(banner=BANNER, lane="PA21", stage=1, departure="D1" if d1 else None, ready=ready, checks=ck, info=info, omega_r=OMR,
                 wall_s=time.time() - T0, peak_rss_GB=rss_gb(), kappa=KAPPA)
        json.dump(J, open(os.path.join(HERE, f"pa21_stage1{sfx}.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, f"pa21_stage1{sfx}.out"), "w").write("\n".join(OUT) + "\n")

# ================================================================== stage 2
LIMITS = ["Not blind: the expected word is stated in CRITERIA.md section 7.",
          "The fermions are a fluid with a pressure term (slaved above J_h = 1e4); free streaming is not followed particle by particle.",
          "Linear only; the law's nonlinear layout (which adds forest power) is not combined; no product of ratios is a model here.",
          "Grader A's band and 5.3 keV line are literature inputs read through LCDM; grader B's reference is the cold fit, not the data (Asimov).",
          "Only PA20's class: share need / 5.41, the sea's speeds, the throttled decay; a hot share below that is row I1.",
          "G11a, G13a not graded; G10c and G2 are not moved by a dark component."]

def ints(v, scale):
    return dict(dn=int(math.floor(v * scale)), up=int(math.ceil(v * scale)))

WCODE = {"FAIL": 0, "UNDECIDED": 1, "PASS": 2}
def stage2(dry, d1=False):
    U = (lambda w: f"{w} under D1") if d1 else (lambda w: w)
    P(BANNER)
    P(f"PA21 stage 2{' DRY (planted f = 0.5, x0 = 1 substituted; NOT the graded run)' if dry else ' (graded run, once)'}{' UNDER DEPARTURE D1' if d1 else ''}. {KAPPA}")
    s1p = os.path.join(HERE, "pa21_stage1_D1.json" if d1 else "pa21_stage1.json"); s2p = os.path.join(HERE, "pa21_stage2.json")
    if d1: P("Frozen word NOT EVALUABLE (stage 1 as frozen NOT READY: K3, K5); every word below is the reading under D1 (DEPARTURES.md).")
    s1ready = os.path.exists(s1p) and bool(json.load(open(s1p)).get("ready"))
    if not s1ready and not dry: sys.exit("stage 1 is not READY: no stage 2.")
    if dry: P(f"(dry run of the stage-2 code on planted inputs; stage 1 reads {'READY' if s1ready else 'NOT READY'}; nothing here is graded)")
    if not dry and os.path.exists(s2p): sys.exit("pa21_stage2.json exists: stage 2 runs once.")
    hs, bad, badp = pins_ok()
    if bad or badp: sys.exit("a pin does not match: no word.")
    X, _ = load_x22(); pa20, J20 = load_pa20(); pf = J20["per_foot"]; b2 = pa20.b2_f
    oA = omA(X); RA = refA(X); RAlen = refA(X, start="lenient")
    R = dict(banner=BANNER, lane="PA21", stage=2, dry=dry, departure="D1" if d1 else None, kappa=KAPPA, per_foot={}, lean_ints={}, limits=LIMITS,
             frozen_word="NOT EVALUABLE (stage 1 as frozen NOT READY: K3, K5)" if d1 else None)
    for foot in FOOTS:
        share = 0.5 if dry else float(pf[foot]["share"]); zF1 = float(pf[foot]["one_plus_zF"]); xmax = float(pf[foot]["x_max"])
        xc = 1.0 if dry else 0.5
        D = dict(share=share, x0_central=xc, one_plus_zF=zF1, x_max=xmax)
        mk = lambda f, x0, birth="INHERIT", start="rad", wc0=1.0: model(oA, f, x0=x0, zF1=zF1, b2=b2, birth=birth, start=start, wc0=wc0)
        # ---- A
        A = {}
        for lab, (x0, birth) in (("central", (xc, "INHERIT")), ("x_max", (xmax, "INHERIT")), ("x0_0.1", (0.1, "INHERIT")), ("SMOOTH", (xc, "SMOOTH"))):
            tb, tk, w = runA(X, mk(share, x0, birth), RA)
            A[lab] = dict(x0=x0, birth=birth, word=w, bins_z3=tb["3"], bins_z2=tb["2"], T2k5={"3": tk["3"], "2": tk["2"]},
                          worst_bin=min(tb["3"] + tb["2"]), largest_bin=max(tb["3"] + tb["2"]))
        tb, tk, w = runA(X, mk(share, xc, "INHERIT", "lenient"), RAlen)
        A["lenient"] = dict(word=w, bins_z3=tb["3"], bins_z2=tb["2"], T2k5={"3": tk["3"], "2": tk["2"]}, worst_bin=min(tb["3"] + tb["2"]))
        wa = A["central"]["word"]; diff = [l for l in ("x_max", "x0_0.1", "SMOOTH") if A[l]["word"] != wa]
        D["A"] = A; D["A_word"] = U(f"FOREST (LINEAR PROXY): {wa}"); D["A_robust"] = U("ROBUST" if not diff else "FRAGILE (" + ", ".join(diff) + ")")
        if d1:                                                          # D1's start row: w_c = 0 at the start, mix and reference alike, every graded A case
            RA0 = refA(X); RA0["wc0"] = 0.0; ST = {}
            for lab in ("central", "x_max", "x0_0.1", "SMOOTH"):
                tb0, tk0, w0 = runA(X, mk(share, A[lab]["x0"], A[lab]["birth"], wc0=0.0), RA0)
                ST[lab] = dict(word=w0, changed=w0 != A[lab]["word"], bins_z3=tb0["3"], bins_z2=tb0["2"], T2k5={"3": tk0["3"], "2": tk0["2"]}, worst_bin=min(tb0["3"] + tb0["2"]))
            chg = [l for l in ST if ST[l]["changed"]]
            D["A_start_row"] = ST; D["A_start"] = U("FRAGILE (START: " + ", ".join(chg) + ")" if chg else "NOT MOVED BY THE START (w_c = 0)")
            if chg: D["A_robust"] = U(("ROBUST" if not diff else "FRAGILE (" + ", ".join(diff) + ")") + "; FRAGILE (START)")
        P(f"\n[{foot}] f = {share:.4f}, x0 = {xc}, 1 + z_F = {zF1:.1f}, x_max = {xmax:.4f}")
        P(f"[{foot}] A {D['A_word']}; {D['A_robust']}: worst bin {A['central']['worst_bin']:.6f}, T^2(k5) z3/z2 {A['central']['T2k5']['3']:.6f}/{A['central']['T2k5']['2']:.6f}")
        P(f"[{foot}]   bins z3 {np.round(A['central']['bins_z3'], 6).tolist()}; z2 {np.round(A['central']['bins_z2'], 6).tolist()}")
        for l in ("x_max", "x0_0.1", "SMOOTH"):
            P(f"[{foot}]   {l}: {U(A[l]['word'])} (worst bin {A[l]['worst_bin']:.6f}, T^2(k5) z3/z2 {A[l]['T2k5']['3']:.6f}/{A[l]['T2k5']['2']:.6f})")
        if d1:
            for l, v in D["A_start_row"].items():
                P(f"[{foot}]   start row (w_c = 0) {l}: {U(v['word'])}{' (CHANGED)' if v['changed'] else ''} (worst bin {v['worst_bin']:.6f}, T^2(k5) z3/z2 {v['T2k5']['3']:.6f}/{v['T2k5']['2']:.6f})")
            P(f"[{foot}] A start row: {D['A_start']}")
        P(f"[{foot}] A-lenient (start a = 1e-3, fermions smooth then): {U(A['lenient']['word'])} (worst bin {A['lenient']['worst_bin']:.6f}, T^2(k5) z3/z2 "
          f"{A['lenient']['T2k5']['3']:.6f}/{A['lenient']['T2k5']['2']:.6f})  {el()}")
        # ---- B
        B = load_B(foot); oBf = omB(B)
        mkB = lambda f, x0, birth="INHERIT": model(oBf, f, x0=x0, zF1=zF1, b2=b2, birth=birth)
        RR = ref_rows(B, model(oBf, 0.0, cs=lambda a: 0.0, af=None))
        T, _ = T_grid(B, mkB(share, xc), RR); gB = gradeB(B, T)
        D["B"] = gB
        if d1: gB["B1_word"] = U(gB["B1_word"]); gB["B2_word_D1"] = U(gB["B2_word"])
        P(f"[{foot}] B1 {gB['B1_word']} (1D ratio {gB['r_min']:.4f}-{gB['r_max']:.4f}); B2 {U(gB['B2_word'])} (refit {gB['B2']:.3f}; max |A-1| {gB['B2_max_absA_minus1']:.3f}, "
          f"|alpha| {gB['B2_max_abs_alpha']:.3f}, |dR| {gB['B2_max_abs_dR']:.3f}; honesty {'OK' if gB['B2_honest'] else gB['B2_violations']})  {el()}")
        if wa == "FAIL" and gB["B2_word"].startswith("FAILS AFTER REFIT"): fl = "THE MIXED COLD AMOUNT FAILS THE FOREST ROW ON BOTH GRADERS"
        elif wa == "PASS" and gB["B2_word"] == "PASSES AFTER REFIT": fl = "THE MIXED COLD AMOUNT PASSES THE FOREST ROW ON BOTH GRADERS (not a candidate word: PA20's other rows stand)"
        else: fl = "NOT DECIDED (the two graders, as read)"
        if d1: fl = f"frozen word NOT EVALUABLE (stage 1 as frozen NOT READY: K3, K5); reading under D1: {fl}"
        D["first_line"] = fl
        P(f"[{foot}] FIRST LINE: {fl}")
        # ---- I1
        grid = [0.001, 0.5] if dry else [0.01, 0.02, 0.05, 0.1, 0.2, 0.4, share]
        I1 = {}
        for f in grid:
            if abs(f - share) < 1e-15: I1[f"{f:.6g}"] = dict(A=wa, B1=gB["B1"], B2=gB["B2"], B2_word=gB["B2_word"]); continue
            tb, tk, w = runA(X, mk(f, xc), RA); Tf, _ = T_grid(B, mkB(f, xc), RR); g_ = gradeB(B, Tf)
            I1[f"{f:.6g}"] = dict(A=w, worst_bin=min(tb["3"] + tb["2"]), T2k5=tk, B1=g_["B1"], B2=g_["B2"], B2_word=g_["B2_word"])
            P(f"[{foot}] I1 f = {f:.4g}: A {U(w)}; B1 {g_['B1']:.3f}; B2 {U(g_['B2_word'])}  {el()}")
        fs = sorted(float(k) for k in I1)
        def largest(pred): ok = [f for f in fs if pred(I1[f"{f:.6g}"])]; return max(ok) if ok else None
        I1s = dict(grid=I1, A_PASS=largest(lambda r: r["A"] == "PASS"), A_notFAIL=largest(lambda r: r["A"] != "FAIL"),
                   B1_PASS=largest(lambda r: r["B1"] <= 4), B2_PASS=largest(lambda r: r["B2_word"] == "PASSES AFTER REFIT"),
                   B2_notFAIL=largest(lambda r: not r["B2_word"].startswith("FAILS")))
        def bisect(pred):
            lo = 0.0; hi = None
            for f in fs:
                if pred(runA(X, mk(f, xc), RA)[2]): lo = max(lo, f)
                elif f > lo and (hi is None or f < hi): hi = f
            if hi is None: return dict(f=lo, note="no grid value fails the test")
            for _ in range(40):
                mid = 0.5 * (lo + hi)
                if pred(runA(X, mk(mid, xc), RA)[2]): lo = mid
                else: hi = mid
                if hi - lo <= 1e-4 * max(hi, 1e-6): break
            return dict(f=lo, f_hi=hi)
        I1s["bisect_A_PASS"] = bisect(lambda w: w == "PASS"); I1s["bisect_A_notFAIL"] = bisect(lambda w: w != "FAIL")
        D["I1"] = I1s
        P(f"[{foot}] I1 largest f on the grid: A PASS {I1s['A_PASS']}, A not FAIL {I1s['A_notFAIL']}, B1 PASS {I1s['B1_PASS']}, B2 PASS {I1s['B2_PASS']}, B2 not FAIL {I1s['B2_notFAIL']}; "
          f"bisection on A: PASS to f = {I1s['bisect_A_PASS']['f']:.5f}, not FAIL to f = {I1s['bisect_A_notFAIL']['f']:.5f}  {el()}")
        # ---- I2
        I2 = {}
        for x0 in (0.0203, 8.4e-4):
            row = {}
            for birth in ("INHERIT", "SMOOTH"):
                tb, tk, w = runA(X, mk(share, x0, birth), RA); row[f"A_{birth}"] = dict(word=w, worst_bin=min(tb["3"] + tb["2"]), T2k5=tk)
            g_ = gradeB(B, T_grid(B, mkB(share, x0), RR)[0]); row["B_INHERIT"] = g_
            I2[f"{x0:g}"] = row
            P(f"[{foot}] I2 x0 = {x0:g} (decay ends at 1 + z = {x0 * zF1:.1f}): A INHERIT {U(row['A_INHERIT']['word'])} (T^2(k5) z3 {row['A_INHERIT']['T2k5']['3']:.5f}), "
              f"SMOOTH {U(row['A_SMOOTH']['word'])}; B1 {g_['B1']:.3f}; B2 {U(g_['B2_word'])}  {el()}")
        D["I2"] = I2
        # ---- I3 (grader B's per-footing constants; central x0)
        af = 1.0 / (xc * zF1); hB = B["pr"]["h"]
        E2B = lambda a: oBf["r"] * a ** -4 + (oBf["b"] + oBf["d"]) * a ** -3 + oBf["L"]
        csB = sea_cs(xc, af, b2)
        Om = lambda a: (oBf["b"] + oBf["d"]) * a ** -3 / E2B(a)
        kJ = lambda a, E2f, csf: math.sqrt(1.5 * Om(a)) * a * 100 * math.sqrt(E2f(a)) / csf(a)
        kJrec = kJ(AREC, E2B, csB); lamJ = 2 * math.pi / kJrec
        def vbar(a): x = xc if a < af else xc * af / a; return C_KMS * mean_beta(x)
        lam_fs = quad(lambda lna: vbar(math.exp(lna)) / (math.exp(lna) * 100 * math.sqrt(E2B(math.exp(lna)))), math.log(af), math.log(AREC), limit=400)[0] if af < AREC else 0.0
        DM = quad(lambda lna: C_KMS / (math.exp(lna) * 100 * math.sqrt(E2B(math.exp(lna)))), math.log(AREC), 0.0, limit=400)[0]
        r1 = open(absf("COLD_SECTOR_SPEC.md"), encoding="utf-8").read().split("\n")[27]
        D["I3"] = dict(lambda_J_Mpc=lamJ, k_J_per_Mpc=kJrec, l_J=kJrec * DM, lambda_fs_Mpc=lam_fs, l_fs=(2 * math.pi / lam_fs * DM) if lam_fs > 0 else None,
                       D_M_Mpc=DM, dust_like_per_baryon=(1 - share) * 5.41, R1_line=r1.strip())
        P(f"[{foot}] I3 at a = 1/1090: Jeans length {lamJ:.4f} cMpc (l {kJrec * DM:.0f}); free-streaming horizon from a_f {lam_fs:.4f} cMpc"
          + (f" (l {2 * math.pi / lam_fs * DM:.0f})" if lam_fs > 0 else "") + f"; D_M {DM:.1f} Mpc; dust-like per baryon (1 - f) 5.41 = {(1 - share) * 5.41:.3f} "
          f"beside R1 as printed: {r1.strip()}")
        # ---- I4 (grader A's constants)
        E2A = lambda a: oA["r"] * a ** -4 + (oA["b"] + oA["d"]) * a ** -3 + oA["L"]
        OmA = lambda a: (oA["b"] + oA["d"]) * a ** -3 / E2A(a)
        csA = sea_cs(xc, af, b2); hh = X["HH"]
        kJA = lambda z: math.sqrt(1.5 * OmA(1 / (1 + z))) * (1 / (1 + z)) * 100 * math.sqrt(E2A(1 / (1 + z))) / csA(1 / (1 + z)) / hh
        zz = np.geomspace(2.0, 1e5, 20001); kk = np.array([kJA(z) for z in zz])
        cross = {}
        for kb in X["KB346"]:
            idx = np.where(kk < kb)[0]
            cross[f"{kb:.4f}"] = (float(brentq(lambda z: kJA(z) - kb, zz[idx[0] - 1], zz[idx[0]])) if idx[0] > 0 else "below k_J already at z = 2") if len(idx) else "never below k_J to z = 1e5"
        D["I4"] = dict(kJ_hMpc={str(z): kJA(z) for z in (2.0, 2.5, 3.0, 10.0)}, bin_crossing_z=cross)
        P(f"[{foot}] I4 fermions' Jeans wavenumber (h/Mpc) at z 2 / 2.5 / 3 / 10: " + " / ".join(f"{kJA(z):.3f}" for z in (2.0, 2.5, 3.0, 10.0))
          + "; bin crosses k_J at z: " + ", ".join(f"{k}: {v if isinstance(v, str) else f'{v:.1f}'}" for k, v in cross.items()))
        # ---- lean ints
        cA = A["central"]
        R["lean_ints"][foot] = dict(**{f"bin{i}_z3": ints(v, 1e6) for i, v in enumerate(cA["bins_z3"])}, **{f"bin{i}_z2": ints(v, 1e6) for i, v in enumerate(cA["bins_z2"])},
                                    k5_z3=ints(cA["T2k5"]["3"], 1e6), k5_z2=ints(cA["T2k5"]["2"], 1e6), B1=ints(gB["B1"], 1e3), B2=ints(gB["B2"], 1e3),
                                    B2_honest=bool(gB["B2_honest"]), A_word_code=WCODE[wa])
        if d1:
            s0 = D["A_start_row"]["central"]
            R["lean_ints"][foot]["start_row"] = dict(**{f"bin{i}_z3": ints(v, 1e6) for i, v in enumerate(s0["bins_z3"])},
                                                     **{f"bin{i}_z2": ints(v, 1e6) for i, v in enumerate(s0["bins_z2"])},
                                                     k5_z3=ints(s0["T2k5"]["3"], 1e6), k5_z2=ints(s0["T2k5"]["2"], 1e6),
                                                     word_codes={l: dict(frozen_start=WCODE[A[l]["word"]], w_c0=WCODE[v["word"]]) for l, v in D["A_start_row"].items()})
        R["per_foot"][foot] = D
        del B; gc.collect()
    R["lean_ints"]["word_codes"] = WCODE
    R["lean_ints"]["lines"] = dict(bin_low=500000, k5_low=900000, pass_low=800000, pass_high=1200000, k5_pass=995190, bin_high=2000000, dchi2=4000,
                                   note="dn = floor(value x scale), up = ceil(value x scale): use dn for 'above a line' claims, up for 'below a line' claims")
    P("\nFIRST LINES: " + " | ".join(f"{f}: {R['per_foot'][f]['first_line']}" for f in FOOTS))
    P("Limits (section 8): " + " ".join(LIMITS))
    P(f"wall {time.time() - T0:.0f} s, peak RSS {rss_gb():.2f} GB. {KAPPA}")
    R["wall_s"] = time.time() - T0; R["peak_rss_GB"] = rss_gb()
    if dry:
        open(os.path.join(HERE, "pa21_dry_D1.out" if d1 else "pa21_dry.out"), "w").write("\n".join(OUT) + "\n")
    else:
        json.dump(R, open(s2p, "w"), indent=1, default=float)
        open(os.path.join(HERE, "pa21_stage2.out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["stage1"]: stage1("--mutate" in a, "--d1" in a)
    elif a[:1] == ["stage2"]: stage2("--dry" in a, "--d1" in a)
    else: sys.exit(__doc__)
