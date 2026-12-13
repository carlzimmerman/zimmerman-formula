#!/usr/bin/env python3
"""QW8_DR4_KERNEL -- re-derive the DR4 wide-binary label in ONE kernel, three kernels compared.

Frozen criteria: FROZEN_CRITERIA.md (committed alone, f673e46a75, before this file existed).
Reads the record read-only; writes only inside this lane (_scratch/ for intermediates).

  python3 -B qw8dk_derive.py derive       -> qw8dk.out + QW8_DR4_KERNEL_results.json (exit 0)
  python3 -B qw8dk_derive.py twin T1..T6  -> each must exit 1 (a twin that passes = wrong criteria)

kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import sys
sys.dont_write_bytecode = True
import copy, hashlib, json, math, os, re, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
sys.path.insert(0, os.path.join(REPO, "prep_2026", "gaia_dr4_prep"))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
import wide_binary_pipeline as wbp  # noqa: E402  (read-only; main() guarded)

SCR = os.path.join(HERE, "_scratch")
CATALOG = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv"
FITS_JSON_DIR = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
KINDS = ("UNMODIFIED", "A0LINE", "AQUAL", "ROUTEA")

# ------------------------------------------------------------------ the label (dr4_outcome_map.py)
NEWTON, GUARD, KK = 1.000, 1.23, 3.0
GATE = {"canonical": 0.048, "alt": 0.058}
FILED = {  # outcome_map_dr4.json / sigma_sys_dr4.json, both committed
    "canonical": dict(gamma=1.1375, sigma_fit=0.0475, ssys=dict(b=0.04124999999999912, a=0.02,
                     e=0.019237398472766138, g2=0.02216990983204), anchor=1.1614),
    "alt":       dict(gamma=1.1575, sigma_fit=0.0487, ssys=dict(b=0.02999999999999936, a=0.02,
                     e=0.013817913720360397, g2=0.021937857868149686), anchor=1.1917)}
FILED_JSON = dict(  # the numbers C1 must reproduce, verbatim from outcome_map_dr4.json
    canonical=dict(sigma_b=0.06291114766080752, edge_lf=0.9726665570175774,
                   edge_sc=1.1887334429824226, edge_sn=0.8112665570175774,
                   z_N=2.1856221848208297, z_A=0.3799008743070394,
                   robust=dict(a="UNDECIDED", e="UNDECIDED", g2="UNDECIDED")),
    alt=dict(sigma_b=0.05719868879616002, edge_lf=1.0201039336115199,
             edge_sc=1.1715960663884801, edge_sn=0.82840393361152,
             z_N=2.753559623740424, z_A=0.5979158040122066,
             robust=dict(a="UNDECIDED", e="SCREENED_EXCLUDED", g2="UNDECIDED")))
QW8KA = {  # QW8_KERNEL_ATTR_results.json committed anchors at ITS footings
    "AQUAL":  dict(can=1.177377080, alt=1.212800198),
    "ROUTEA": dict(can=1.153673808, alt=1.191018004),
    "A0LINE": dict(can=1.097505438, alt=1.119985154)}
X_PRECISE = dict(can=1.900000000, alt=1.572185421634484)   # QW8_KERNEL_ATTR footings (C3 only)


def sig_tot(sf, ss):
    return math.sqrt(sf*sf + ss*ss)


def rows(g, sfit, ssys, anchor):
    """dr4_outcome_map.py rows(), verbatim: (label, sigma_b)."""
    s = sig_tot(sfit, ssys)
    if g <= NEWTON - KK*s:
        return "SUB_NEWTON_NO_VERDICT", s
    lf = (anchor - g) >= KK*s
    sc = (g - NEWTON) >= KK*s
    if lf and sc:
        return "BOTH_EXCLUDED", s
    if lf:
        return "LAW_FIRST_EXCLUDED", s
    if sc:
        return "SCREENED_EXCLUDED", s
    return "UNDECIDED", s


def label(foot, g, sfit, ssys, anchor):
    """dr4_outcome_map.py label(), verbatim order: guard -> sub-Newton -> gate -> rows -> robustness."""
    out = dict(footing=foot, gamma=g, sigma_fit=sfit, sigma_sys=dict(ssys), anchor=anchor)
    s_b = sig_tot(sfit, ssys["b"])
    out.update(sigma_b=s_b, edge_lf=anchor - KK*s_b, edge_sc=NEWTON + KK*s_b,
               edge_sn=NEWTON - KK*s_b, z_N=(g - NEWTON)/s_b, z_A=(anchor - g)/s_b,
               gate_ceiling=GATE[foot], gate_pass=ssys["b"] < GATE[foot], robustness={})
    if g > GUARD:
        out["label"] = "GUARD_ZONE"
        return out
    lab_b, _ = rows(g, sfit, ssys["b"], anchor)
    if lab_b == "SUB_NEWTON_NO_VERDICT":
        out["label"] = lab_b
        return out
    if not out["gate_pass"]:
        out["label"] = "UNDECIDED_GATE"
        out["rows_b_label_information"] = lab_b
        return out
    out["rows_b_label"] = lab_b
    if lab_b not in ("LAW_FIRST_EXCLUDED", "SCREENED_EXCLUDED", "BOTH_EXCLUDED"):
        out["label"] = lab_b
        for d in ("a", "e", "g2"):
            if ssys.get(d) is not None:
                out["robustness"][d] = rows(g, sfit, ssys[d], anchor)[0]
        return out
    ok = True
    for d in ("a", "e", "g2"):
        v = ssys.get(d)
        if v is None:
            out["robustness"][d] = "MISSING"; ok = False; continue
        ld = rows(g, sfit, v, anchor)[0]
        out["robustness"][d] = ld
        ok = ok and (ld == lab_b)
    out["label"] = lab_b if ok else "UNDECIDED_ROBUSTNESS"
    return out


# ------------------------------------------------------------------ the three kernels
def y_inv(kind, x):
    """Closure inversion y(x) per kernel (FROZEN_CRITERIA.md section 3)."""
    x = float(x)
    if kind == "A0LINE":
        return 0.5*(math.sqrt(1.0 + 4.0*x*x) - 1.0)
    if kind == "AQUAL":
        return x*x/(1.0 + x)
    if kind == "ROUTEA":                       # x(1 - exp(-sqrt y)) = y , monotone in y
        lo, hi = 0.0, x + 10.0
        for _ in range(200):
            mid = 0.5*(lo + hi)
            if mid/(1.0 - math.exp(-math.sqrt(mid))) < x:
                lo = mid
            else:
                hi = mid
        return 0.5*(lo + hi)
    raise ValueError(kind)


def nu_of_y(kind, y):
    if kind == "A0LINE":
        return math.sqrt(1.0 + 1.0/y)
    if kind == "AQUAL":
        return 0.5*(1.0 + math.sqrt(1.0 + 4.0/y))
    if kind == "ROUTEA":
        return 1.0/(1.0 - math.exp(-math.sqrt(y)))
    raise ValueError(kind)


def mu_of_x(kind, x):
    return y_inv(kind, x)/x


def L0_analytic(kind, x):
    """dln(mu)/dln(x) = x y'(x)/y(x) - 1, y' analytic or by implicit differentiation."""
    y = y_inv(kind, x)
    if kind == "A0LINE":
        yp = 2.0*x/math.sqrt(1.0 + 4.0*x*x)
    elif kind == "AQUAL":
        yp = x*(2.0 + x)/(1.0 + x)**2
    else:  # ROUTEA: F(y) = y/(1-e^{-sqrt y}) = x  ->  y' = 1/F'(y)
        g = 1.0 - math.exp(-math.sqrt(y))
        gp = math.exp(-math.sqrt(y))/(2.0*math.sqrt(y))
        Fp = (g - y*gp)/(g*g)
        yp = 1.0/Fp
    return x*yp/y - 1.0


def L0_fd(kind, x, h=1e-2):
    """3-level Richardson central difference of ln(mu) vs ln(x): control C4."""
    def f(xx):
        return math.log(mu_of_x(kind, xx))
    def d(hh):
        return (f(x*math.exp(hh)) - f(x*math.exp(-hh)))/(2.0*hh)
    return (4.0*d(h/2.0) - d(h))/3.0


def gamma_v(kind, x):
    """The record's derived-weight deep asymptote: sqrt((B_par + 2 B_perp)/3)."""
    n = nu_of_y(kind, y_inv(kind, x))
    L0 = L0_analytic(kind, x)
    return math.sqrt((n + 2.0*(n/math.sqrt(1.0 + L0)))/3.0), n, L0


def x_footing(a0):
    return wbp.GEXT_PHYS/a0


# ------------------------------------------------------------------ helpers
def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for blk in iter(lambda: fh.read(1 << 20), b""):
            h.update(blk)
    return h.hexdigest()


def rel(path):
    return os.path.relpath(path, REPO)


def run_pipeline(kind):
    """Run the record's pipeline (unmodified, or with ONE kernel's y_extN). Returns (log text, fits)."""
    log = os.path.join(SCR, f"pipeline_{kind}.log")
    js = os.path.join(SCR, f"pipeline_{kind}.json")
    if kind == "UNMODIFIED":
        cmd = [sys.executable, "-B", os.path.join(REPO, "prep_2026", "gaia_dr4_prep",
                                                   "wide_binary_pipeline.py"), "--catalog", CATALOG]
        p = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
        text = p.stdout
        open(log, "w").write(text)
        fits = {}
        for m in re.finditer(r"^  catalog \[a0 (canonical|alt footing)\]\s+gamma_inf = (\S+) \+- (\S+)"
                             r"\s+\(chi2/bin=(\S+), bins=(\d+), kappa=(\S+)\)", text, re.M):
            foot = "canonical" if m.group(1) == "canonical" else "alt"
            fits[foot] = dict(gamma=float(m.group(2)), sigma_fit=float(m.group(3)),
                              bins=int(m.group(5)), kappa=float(m.group(6)))
        return text, fits, p.returncode
    cmd = [sys.executable, "-B", os.path.join(HERE, "qw8dk_kernel_run.py"), kind, CATALOG, log, js]
    p = subprocess.run(cmd, cwd=REPO, capture_output=True, text=True)
    d = json.load(open(js))
    return open(log).read(), d["fits"], d["pipeline_exit"], d


def paired_fits(L, P):
    """ADDED CONTROL (DEPARTURES D6): exact kernel pairing.

    C6 found that the record's pipeline is NOT rng-paired across kernels (a kernel value reaches an
    RNG call indirectly, through the model pairs that pass `vt < VTCAP`, which changes a bootstrap
    draw shape).  This driver removes that jitter: ONE master population (the record's own seed and
    NM), ONE data bootstrap, ONE model finite-MC error; only the model's MEDIAN curve changes with
    the kernel.  Every ingredient is the record's own function.
    """
    import csv
    NM, SEED = 3_000_000, 20261216
    A0 = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
    pop = wbp.make_population(NM, np.random.default_rng(SEED), dr4=True)
    P(f"  master MC pairs after selection: {len(pop['s_obs'])} (NM = {NM:,}, seed {SEED}; the "
      f"record's own settings)")
    rows_ = list(csv.DictReader(open(os.path.join(REPO, CATALOG))))
    s = np.array([float(r["sep_kAU"]) for r in rows_])*wbp.KAU
    vp = np.array([float(r["v_perp_kms"]) for r in rows_])*1e3
    Mt = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows_])
    gN = wbp.G*Mt*wbp.MSUN/s**2
    vt = vp/np.sqrt(wbp.G*Mt*wbp.MSUN/s)
    out = {}
    for f in ("canonical", "alt"):
        med_d, sig_d, cnt = wbp.bin_medians(np.log10(gN/A0[f]), vt, boot=200,
                                            rng=np.random.default_rng(SEED + 7))
        logy = np.log10(pop["g_proj"]/A0[f])
        wbp.y_extN = lambda a0: y_inv("A0LINE", wbp.GEXT_PHYS/a0)
        _, sig_m, _ = wbp.bin_medians(logy, wbp.vtilde_of(pop, 1.15, A0[f]), boot=100,
                                      rng=np.random.default_rng(SEED + 11))
        for k in ("A0LINE", "AQUAL", "ROUTEA"):
            wbp.y_extN = lambda a0, _k=k: y_inv(_k, wbp.GEXT_PHYS/a0)
            grid = np.full((len(wbp.GRID), len(wbp.EDGES) - 1), np.nan)
            for i, gg in enumerate(wbp.GRID):
                grid[i], _, _ = wbp.bin_medians(logy, wbp.vtilde_of(pop, gg, A0[f]), boot=0)
            g, sg, chi2, nb, kap = wbp.fit_gamma(med_d, sig_d, (grid, sig_m), wbp.GRID)
            out[f"{k}|{f}"] = dict(gamma=g, sigma_fit=sg, kappa=kap, bins=nb,
                                   chi2_bin=chi2/max(nb - 2, 1))
            P(f"  {k:7s} {f:10s} paired gamma_inf {g:.4f} +- {sg:.4f} "
              f"(chi2/bin={chi2/max(nb-2,1):.2f}, bins={nb}, kappa={kap:.4f})")
    wbp.y_extN = lambda a0: wbp.y_newt_from_obs(wbp.GEXT_PHYS/a0)
    return out


# ------------------------------------------------------------------ main derive
def derive():
    L, J = [], {}
    P = L.append

    def hdr(t):
        P("")
        P("=" * 100)
        P(t)
        P("=" * 100)

    P("QW8_DR4_KERNEL -- the DR4 wide-binary label in ONE kernel, three kernels compared")
    P("kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    P(f"repo-relative lane dir: {rel(HERE)}")
    P(f"catalog: {CATALOG}  sha256 {sha256(os.path.join(REPO, CATALOG))}")
    P(f"pipeline: prep_2026/gaia_dr4_prep/wide_binary_pipeline.py  sha256 "
      f"{sha256(os.path.join(REPO, 'prep_2026', 'gaia_dr4_prep', 'wide_binary_pipeline.py'))}")
    P(f"outcome map: dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py  sha256 "
      f"{sha256(os.path.join(REPO, 'dr4_push_2026_11_05', 'DP3_release_day', 'dr4_outcome_map.py'))}")
    P(f"filed label JSON: {FITS_JSON_DIR}/outcome_map_dr4.json  sha256 "
      f"{sha256(os.path.join(REPO, FITS_JSON_DIR, 'outcome_map_dr4.json'))}")

    # ---------------------------------------------------------------- A. kernels + anchors
    hdr("A. THE THREE KERNELS AT THE EXTERNAL FIELD -- y_extN, nu_e, L0, gamma_v (A1 anchors)")
    nsl = wbp.y_newt_from_obs
    shells = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
    xes = {f: x_footing(shells[f]) for f in shells}
    P(f"GEXT_PHYS = 1.9*A0_CAN = {wbp.GEXT_PHYS:.6e} m/s^2 ; A0_CAN = {wbp.A0_CAN:.6e} ; "
      f"A0_ALT = {wbp.A0_ALT:.6e}")
    P(f"x_e = g_ext/a0 :  canonical {xes['canonical']:.12f}   alt {xes['alt']:.12f}")
    P("")
    P(f"{'kernel':8s} {'footing':10s} {'y_e':>14s} {'nu_e':>14s} {'mu_e':>14s} {'L0':>14s} {'gamma_v(A1)':>14s}")
    anchors = {}
    for k in ("A0LINE", "AQUAL", "ROUTEA"):
        for f in ("canonical", "alt"):
            x = xes[f]
            gv, n, L0 = gamma_v(k, x)
            anchors[(k, f)] = dict(y=y_inv(k, x), nu=n, mu=y_inv(k, x)/x, L0=L0, gamma_v=gv)
            P(f"{k:8s} {f:10s} {y_inv(k,x):14.9f} {n:14.9f} {y_inv(k,x)/x:14.9f} {L0:14.9f} {gv:14.9f}")
    J["anchors_pipeline_footings"] = {f"{k}|{f}": v for (k, f), v in anchors.items()}

    # C3 -- reproduce QW8_KERNEL_ATTR's six committed anchors at ITS footings
    hdr("B. CONTROL C3 -- the three anchors reproduce QW8_KERNEL_ATTR at its own footings (bar 1e-6)")
    c3 = []
    for k in ("AQUAL", "ROUTEA", "A0LINE"):
        for f, xk in (("canonical", "can"), ("alt", "alt")):
            got = gamma_v(k, X_PRECISE[xk])[0]
            want = QW8KA[k][xk]
            d = abs(got - want)
            ok = d <= 1e-6
            c3.append(dict(kernel=k, footing=f, got=got, want=want, diff=d, pass_=ok))
            P(f"  {k:7s} {f:10s} got {got:.9f}  want {want:.9f}  |d| {d:.3e}  "
              f"{'PASS' if ok else 'FAIL'}")
    P(f"  C3 verdict: {'PASS' if all(c['pass_'] for c in c3) else 'FAIL'}")
    J["C3"] = c3

    # C4 -- kernel algebra
    hdr("C. CONTROL C4 -- kernel algebra: mu*nu = 1, L0 = dln(mu)/dln(x) (analytic vs Richardson FD), "
        "and the inversion residual")
    c4 = []
    for k in ("A0LINE", "AQUAL", "ROUTEA"):
        for f in ("canonical", "alt"):
            x = xes[f]
            y = y_inv(k, x)
            r1 = abs(y/x * nu_of_y(k, y) - 1.0)
            r2 = abs(L0_analytic(k, x) - L0_fd(k, x))
            r3 = abs(x*(1.0 - math.exp(-math.sqrt(y))) - y) if k == "ROUTEA" else 0.0
            r4 = abs(mu_of_x(k, x) - y/x)
            worst = max(r1, r2, r3, r4)
            ok = worst <= 1e-10
            c4.append(dict(kernel=k, footing=f, mu_nu=r1, L0_fd=r2, inversion=r3, mu=r4,
                           worst=worst, pass_=ok))
            P(f"  {k:7s} {f:10s} |mu*nu-1| {r1:.3e}  |L0_an-L0_fd| {r2:.3e}  "
              f"|inv resid| {r3:.3e}  worst {worst:.3e}  {'PASS' if ok else 'FAIL'}")
    P(f"  C4 verdict: {'PASS' if all(c['pass_'] for c in c4) else 'FAIL'}")
    J["C4"] = c4

    # C5 -- y_newt_from_obs IS the a0-line, and Amendment 8(c)'s alpha=1 entry
    hdr("D. CONTROL C5 -- y_newt_from_obs IS the a0-line (bar 1e-15) and Amendment 8(c) alpha=1 "
        "(nu_e = 1.29733 at x = 1.89929, bar 1e-5)")
    xs = np.linspace(1e-3, 1e3, 20001)
    dvec = np.array([nsl(v) for v in xs]) - np.array([y_inv("A0LINE", v) for v in xs])
    dy = float(np.max(np.abs(dvec)))
    rel_d = dy/float(np.max(np.abs(np.array([y_inv("A0LINE", v) for v in xs]))))
    n8c = nu_of_y("A0LINE", y_inv("A0LINE", 1.89929))
    d8c = abs(n8c - 1.29733)
    c5 = dict(max_abs_y_diff=dy, max_rel_y_diff=rel_d, pass_identity=rel_d <= 1e-15,
              pass_identity_absolute=dy <= 1e-15,
              nu_e_189929=n8c, d_amdt8c=d8c, pass_amdt8c=d8c <= 1e-5)
    P(f"  max |y_newt_from_obs - y_A0LINE| over x in [1e-3, 1e3] = {dy:.3e} absolute, "
      f"{rel_d:.3e} relative (one ulp of a value of order 1e3 is 1e-13)")
    P(f"  {'PASS' if c5['pass_identity'] else 'FAIL'} at the frozen bar 1e-15 read as RELATIVE "
      f"(the absolute reading {dy:.3e} > 1e-15 is a units slip in the criteria: DEPARTURES D5)")
    P(f"  nu_e(A0LINE) at x = 1.89929 = {n8c:.9f} vs Amendment 8(c) alpha=1  1.29733  "
      f"|d| {d8c:.3e}  {'PASS' if c5['pass_amdt8c'] else 'FAIL'} (bar 1e-5)")
    J["C5"] = c5

    # ---------------------------------------------------------------- B. the four pipeline runs
    hdr("E. THE PIPELINE RUNS -- the record's own code, the record's own seed, ONE function changed "
        "(y_extN)")
    P("  UNMODIFIED = the record's pipeline as committed (control C2); A0LINE = y_extN replaced by")
    P("  y_newt_from_obs's own kernel (identical to UNMODIFIED by C5); AQUAL / ROUTEA = the other two.")
    runs = {}
    for k in KINDS:
        text, fits, code = run_pipeline(k)[0:3]
        runs[k] = dict(fits=fits, exit=code)
        P(f"  {k:11s} exit {code}  {json.dumps(fits)}")
    # A0LINE / AQUAL / ROUTEA need y_extN too
    for k in ("A0LINE", "AQUAL", "ROUTEA"):
        d = json.load(open(os.path.join(SCR, f"pipeline_{k}.json")))
        runs[k]["y_extN"] = dict(canonical=d["y_extN_canonical"], alt=d["y_extN_alt"])
        P(f"  {k:11s} y_extN printed by the pipeline: {d['y_extN_canonical']} / {d['y_extN_alt']}")

    # C2 -- the record's numbers
    hdr("F. CONTROL C2 -- the record's own fits reproduced by the UNMODIFIED pipeline (bar 1e-4)")
    c2 = []
    for candidate in ("UNMODIFIED", "A0LINE"):
        for f in ("canonical", "alt"):
            for key, want in (("gamma", FILED[f]["gamma"]), ("sigma_fit", FILED[f]["sigma_fit"])):
                got = runs[candidate]["fits"][f][key]
                d = abs(got - want)
                ok = d <= 1e-4
                c2.append(dict(run=candidate, footing=f, key=key, got=got, want=want, diff=d, pass_=ok))
                P(f"  {candidate:10s} {f:10s} {key:9s} {got:.4f} vs filed {want:.4f}  "
                  f"|d| {d:.2e}  {'PASS' if ok else 'FAIL'}")
    P(f"  C2 verdict: {'PASS' if all(c['pass_'] for c in c2) else 'FAIL'}")
    J["C2"] = c2

    # C6 -- RNG-stream pairing
    hdr("G. CONTROL C6 -- RNG-stream pairing: every printed number BEFORE the catalog block is "
        "identical across the kernel runs")
    pre = {}
    for k in ("UNMODIFIED", "A0LINE", "AQUAL", "ROUTEA"):
        txt = open(os.path.join(SCR, f"pipeline_{k}.log")).read()
        head = txt.split("[catalog]")[0]
        head = "\n".join(ln for ln in head.splitlines() if "y_extN=" not in ln)
        pre[k] = head
    ref = pre["UNMODIFIED"]
    c6 = {k: (pre[k] == ref) for k in pre}
    for k, v in c6.items():
        P(f"  {k:11s} pre-catalog block identical to UNMODIFIED: {v}")
    P(f"  C6 verdict: {'PASS' if all(c6.values()) else 'FAIL (runs are unpaired; reported as such)'}")
    J["C6"] = c6

    # the added paired driver
    hdr("G2. THE PAIRED REFIT -- ADDED after C6 FAILED (DEPARTURES D6): one master population, one "
        "data bootstrap, one model finite-MC error; only the model's median curve changes")
    paired = paired_fits(L, P)
    J["paired_fits"] = paired

    # ---------------------------------------------------------------- C. labels
    hdr("H. CONTROL C1 -- the filed label reproduced from the filed inputs (bar 1e-9, exact words)")
    c1 = []
    filed_cells = {}
    for f in ("canonical", "alt"):
        lab = label(f, FILED[f]["gamma"], FILED[f]["sigma_fit"], FILED[f]["ssys"], FILED[f]["anchor"])
        filed_cells[f] = lab
        want = FILED_JSON[f]
        checks = [("sigma_b", lab["sigma_b"], want["sigma_b"]), ("edge_lf", lab["edge_lf"], want["edge_lf"]),
                  ("edge_sc", lab["edge_sc"], want["edge_sc"]), ("edge_sn", lab["edge_sn"], want["edge_sn"]),
                  ("z_N", lab["z_N"], want["z_N"]), ("z_A", lab["z_A"], want["z_A"])]
        for nm, got, wv in checks:
            d = abs(got - wv)
            ok = d <= 1e-9
            c1.append(dict(footing=f, name=nm, got=got, want=wv, diff=d, pass_=ok))
            P(f"  {f:10s} {nm:8s} {got:.15f} vs {wv:.15f}  |d| {d:.2e}  {'PASS' if ok else 'FAIL'}")
        okw = (lab["label"] == "UNDECIDED" and lab["robustness"] == want["robust"])
        c1.append(dict(footing=f, name="words", got=lab["label"] + str(lab["robustness"]),
                       want="UNDECIDED" + str(want["robust"]), diff=0.0 if okw else 1.0, pass_=okw))
        P(f"  {f:10s} words    label {lab['label']} robustness {lab['robustness']}  "
          f"{'PASS' if okw else 'FAIL'}")
    P(f"  C1 verdict: {'PASS' if all(c['pass_'] for c in c1) else 'FAIL'}")
    J["C1"] = c1
    J["filed_cells"] = filed_cells

    # the label tables
    hdr("I. THE LABEL PER KERNEL AND FOOTING -- PRIMARY: A1 anchor = that kernel's own gamma_v; "
        "fit = that kernel's own y_extN")
    cells = {}
    P(f"{'kernel':7s} {'foot':9s} {'g':>8s} {'sfit':>7s} {'s_b':>8s} {'A(A1)':>9s} {'z_N':>8s} "
      f"{'z_A':>8s} {'edge_lf':>9s} {'edge_sc':>9s} {'label':>21s}")
    for k in ("A0LINE", "AQUAL", "ROUTEA"):
        for f in ("canonical", "alt"):
            g = runs[k]["fits"][f]["gamma"]
            sf = runs[k]["fits"][f]["sigma_fit"]
            A = anchors[(k, f)]["gamma_v"]
            lab = label(f, g, sf, FILED[f]["ssys"], A)
            cells[(k, f)] = lab
            P(f"{k:7s} {f:9s} {g:8.4f} {sf:7.4f} {lab['sigma_b']:8.5f} {A:9.6f} {lab['z_N']:+8.3f} "
              f"{lab['z_A']:+8.3f} {lab['edge_lf']:9.6f} {lab['edge_sc']:9.6f} {lab['label']:>21s}")
    J["cells_primary"] = {f"{k}|{f}": v for (k, f), v in cells.items()}

    hdr("I2. THE SAME TABLE FROM THE PAIRED REFIT (the exact kernel-induced shift: no rng jitter)")
    cells_paired = {}
    P(f"{'kernel':7s} {'foot':9s} {'g':>8s} {'sfit':>7s} {'s_b':>8s} {'A(A1)':>9s} {'z_N':>8s} "
      f"{'z_A':>8s} {'label':>21s}")
    for k in ("A0LINE", "AQUAL", "ROUTEA"):
        for f in ("canonical", "alt"):
            g = paired[f"{k}|{f}"]["gamma"]
            sf = paired[f"{k}|{f}"]["sigma_fit"]
            A = anchors[(k, f)]["gamma_v"]
            lab = label(f, g, sf, FILED[f]["ssys"], A)
            cells_paired[(k, f)] = lab
            P(f"{k:7s} {f:9s} {g:8.4f} {sf:7.4f} {lab['sigma_b']:8.5f} {A:9.6f} {lab['z_N']:+8.3f} "
              f"{lab['z_A']:+8.3f} {lab['label']:>21s}")
    J["cells_paired"] = {f"{k}|{f}": v for (k, f), v in cells_paired.items()}
    P("")
    P("  the paired kernel-induced shift against the A0LINE cell (the record's own inversion):")
    for f in ("canonical", "alt"):
        g0 = paired[f"A0LINE|{f}"]["gamma"]
        s0 = paired[f"A0LINE|{f}"]["sigma_fit"]
        for k in ("AQUAL", "ROUTEA"):
            dg = paired[f"{k}|{f}"]["gamma"] - g0
            ds = paired[f"{k}|{f}"]["sigma_fit"] - s0
            sb = math.sqrt(s0*s0 + FILED[f]["ssys"]["b"]**2)
            P(f"    {f:10s} {k:7s} dgamma {dg:+.4f} (= {dg/sb:+.3f} sigma_b)  dsigma_fit {ds:+.4f}")

    hdr("J. THE FILED MIXED-KERNEL CELL AND THE A2 ANCHOR (the record's own Arm A floor), beside A1")
    mixed = {}
    for f in ("canonical", "alt"):
        # the filed cell: a0-line fit (the pipeline's) + the Arm A floor anchor
        lab = label(f, FILED[f]["gamma"], FILED[f]["sigma_fit"], FILED[f]["ssys"], FILED[f]["anchor"])
        mixed[f] = lab
        P(f"  [filed] {f:10s} g {lab['gamma']:.4f} sfit {lab['sigma_fit']:.4f} A {lab['anchor']:.4f} "
          f"-> z_N {lab['z_N']:+.3f}  z_A {lab['z_A']:+.3f}  {lab['label']}")
    for k in ("A0LINE", "AQUAL", "ROUTEA"):
        for f in ("canonical", "alt"):
            g = runs[k]["fits"][f]["gamma"]
            sf = runs[k]["fits"][f]["sigma_fit"]
            A2 = FILED[f]["anchor"]
            lab = label(f, g, sf, FILED[f]["ssys"], A2)
            P(f"  [A2 anchor] {k:7s} {f:10s} g {g:.4f} sfit {sf:.4f} A {A2:.4f} "
              f"-> z_N {lab['z_N']:+.3f}  z_A {lab['z_A']:+.3f}  {lab['label']}")
    J["cells_A2"] = {f"{k}|{f}": label(f, runs[k]["fits"][f]["gamma"], runs[k]["fits"][f]["sigma_fit"],
                                      FILED[f]["ssys"], FILED[f]["anchor"])
                     for k in ("A0LINE", "AQUAL", "ROUTEA") for f in ("canonical", "alt")}
    J["cells_filed"] = mixed

    hdr("K. THE CHANNEL DECOMPOSITION -- anchor only / fit only / single-kernel (canonical)")
    chan = {}
    for k in ("A0LINE", "AQUAL", "ROUTEA"):
        for f in ("canonical", "alt"):
            g0, sf0, A0f = FILED[f]["gamma"], FILED[f]["sigma_fit"], FILED[f]["anchor"]
            gk, sfk = runs[k]["fits"][f]["gamma"], runs[k]["fits"][f]["sigma_fit"]
            Ak = anchors[(k, f)]["gamma_v"]
            a_only = label(f, g0, sf0, FILED[f]["ssys"], Ak)
            f_only = label(f, gk, sfk, FILED[f]["ssys"], A0f)
            both = label(f, gk, sfk, FILED[f]["ssys"], Ak)
            chan[(k, f)] = dict(anchor_only=a_only, fit_only=f_only, single_kernel=both)
            P(f"  {k:7s} {f:10s} anchor-only z_A {a_only['z_A']:+.3f} / fit-only z_A {f_only['z_A']:+.3f}"
              f" / single-kernel z_A {both['z_A']:+.3f} | labels "
              f"{a_only['label']} / {f_only['label']} / {both['label']}")
    J["channels"] = {f"{k}|{f}": v for (k, f), v in chan.items()}

    # ---------------------------------------------------------------- D. survival
    hdr("L. P8 -- DO THE TWO QUOTED STATEMENTS SURVIVE? (reading AND 2-dp number, per cell)")
    surv = {}
    for k in ("A0LINE", "AQUAL", "ROUTEA"):
        for f in ("canonical", "alt"):
            lab = cells[(k, f)]
            zN_f, zA_f = FILED_JSON[f]["z_N"], FILED_JSON[f]["z_A"]
            rN = round(lab["z_N"], 2) == round(zN_f, 2)
            rA = round(lab["z_A"], 2) == round(zA_f, 2)
            # the reading: above Newton, and the anchor's side as filed, no 3-sigma line reached
            side_filed = (FILED_JSON[f]["z_A"] >= 0)
            side_now = (lab["z_A"] >= 0)
            reading = (lab["z_N"] > 0) and (side_now == side_filed) and \
                      (abs(lab["z_N"]) < KK) and (abs(lab["z_A"]) < KK) and lab["label"] == "UNDECIDED"
            surv[(k, f)] = dict(z_N=lab["z_N"], z_A=lab["z_A"], z_N_2dp=rN, z_A_2dp=rA,
                                reading=reading,
                                survives_2_19=bool(reading and rN),
                                survives_0_38=bool(reading and rA))
            P(f"  {k:7s} {f:10s} z_N {lab['z_N']:+7.3f} ({'2dp-ok' if rN else '2dp-NO'})   "
              f"z_A {lab['z_A']:+7.3f} ({'2dp-ok' if rA else '2dp-NO'})   reading "
              f"{'ok' if reading else 'BROKEN'}  -> 2.19 {'SURVIVES' if surv[(k,f)]['survives_2_19'] else 'FAILS'}"
              f" / 0.38 {'SURVIVES' if surv[(k,f)]['survives_0_38'] else 'FAILS'}")
    J["survival"] = {f"{k}|{f}": v for (k, f), v in surv.items()}

    P("")
    P("  the same test on the PAIRED cells:")
    surv_p = {}
    for k in ("A0LINE", "AQUAL", "ROUTEA"):
        for f in ("canonical", "alt"):
            lab = cells_paired[(k, f)]
            zN_f, zA_f = FILED_JSON[f]["z_N"], FILED_JSON[f]["z_A"]
            rN = round(lab["z_N"], 2) == round(zN_f, 2)
            rA = round(lab["z_A"], 2) == round(zA_f, 2)
            side_filed = (FILED_JSON[f]["z_A"] >= 0)
            reading = (lab["z_N"] > 0) and ((lab["z_A"] >= 0) == side_filed) and \
                      (abs(lab["z_N"]) < KK) and (abs(lab["z_A"]) < KK) and lab["label"] == "UNDECIDED"
            surv_p[(k, f)] = dict(z_N=lab["z_N"], z_A=lab["z_A"], reading=reading,
                                  survives_2_19=bool(reading and rN),
                                  survives_0_38=bool(reading and rA))
            P(f"  {k:7s} {f:10s} z_N {lab['z_N']:+7.3f}   z_A {lab['z_A']:+7.3f}   reading "
              f"{'ok' if reading else 'BROKEN'}  -> 2.19 "
              f"{'SURVIVES' if surv_p[(k,f)]['survives_2_19'] else 'FAILS'} / 0.38 "
              f"{'SURVIVES' if surv_p[(k,f)]['survives_0_38'] else 'FAILS'}")
    J["survival_paired"] = {f"{k}|{f}": v for (k, f), v in surv_p.items()}

    hdr("M. THE FLIP BUDGET -- exact: the anchor and the gamma_hat at which this label would move")
    flip = {}
    for f in ("canonical", "alt"):
        for k in ("A0LINE", "AQUAL", "ROUTEA"):
            lab = cells[(k, f)]
            A_flip = lab["gamma"] + KK*lab["sigma_b"]
            g_flip = NEWTON + KK*lab["sigma_b"]
            flip[f"{k}|{f}"] = dict(a_flip=A_flip, g_flip=g_flip,
                                    anchor_margin=A_flip - lab["anchor"],
                                    g_margin=g_flip - lab["gamma"])
            P(f"  {k:7s} {f:10s} LAW_FIRST_EXCLUDED would need A >= {A_flip:.6f} "
              f"(now {lab['anchor']:.6f}, margin {A_flip - lab['anchor']:+.6f}); "
              f"SCREENED_EXCLUDED would need g >= {g_flip:.6f} (now {lab['gamma']:.4f}, "
              f"margin {g_flip - lab['gamma']:+.6f})")
    J["flip_budget"] = flip

    # ---------------------------------------------------------------- E. P7 sigma_sys channel
    hdr("N. P7 (INFORMATION) -- sigma_sys(b) re-derived under each kernel by the D2/O12 recipe, the "
        "seed-mean NSS-off entry held at the filed Delta_bar")
    p7 = p7_compute(L, P)
    J["P7"] = p7

    # ---------------------------------------------------------------- F. the word
    hdr("O. THE WORD")
    primary = [cells[(k, f)]["label"] for k in ("A0LINE", "AQUAL", "ROUTEA") for f in ("canonical", "alt")]
    prim_p = [cells_paired[(k, f)]["label"] for k in ("A0LINE", "AQUAL", "ROUTEA")
              for f in ("canonical", "alt")]
    word = "LABEL-MOVES" if any(w != "UNDECIDED" for w in primary) else "LABEL-STABLE"
    word_p = "LABEL-MOVES" if any(w != "UNDECIDED" for w in prim_p) else "LABEL-STABLE"
    P(f"  filed word: UNDECIDED (both footings)")
    P(f"  PRIMARY cells (frozen P5: the record's pipeline with only y_extN swapped; A1 anchor): "
      f"{primary}")
    P(f"  -> WORD (frozen primary): {word}")
    P(f"  PAIRED cells (the added exact-pairing driver): {prim_p}")
    P(f"  -> WORD (paired table): {word_p}")
    if word != word_p:
        P("  *** THE TWO TABLES DISAGREE: the frozen primary governs the word; the paired table is "
          "reported beside it (DEPARTURES D6). ***")
    J["word"] = word
    J["word_paired"] = word_p
    J["primary_labels"] = primary
    J["paired_labels"] = prim_p

    hdr("P. WHAT SURVIVES, IN ONE PLACE")
    P(f"  the label word UNDECIDED on both footings in all three kernels (frozen primary): "
      f"{'YES' if word == 'LABEL-STABLE' else 'NO'}")
    P(f"  ... and on the paired table: {'YES' if word_p == 'LABEL-STABLE' else 'NO'}")
    for nm in ("survives_2_19", "survives_0_38"):
        ok = [k for k in surv if surv[k][nm]]
        okp = [k for k in surv_p if surv_p[k][nm]]
        P(f"  {nm.replace('survives_', '').replace('_', '.')} sigma statement survives in "
          f"{len(ok)}/6 primary cells and {len(okp)}/6 paired cells")
        P(f"      primary survivors: {sorted(ok)}")
        P(f"      paired  survivors: {sorted(okp)}")
    J["survives_counts"] = {nm: sum(1 for k in surv if surv[k][nm]) for nm in
                            ("survives_2_19", "survives_0_38")}
    J["survives_counts_paired"] = {nm: sum(1 for k in surv_p if surv_p[k][nm]) for nm in
                                   ("survives_2_19", "survives_0_38")}

    out = "\n".join(L) + "\n\n" + \
        "qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; " \
        "adopts nothing; changes no gate word.\n"
    open(os.path.join(HERE, "qw8dk.out"), "w").write(out)
    json.dump(J, open(os.path.join(HERE, "QW8_DR4_KERNEL_results.json"), "w"), indent=1, default=str)
    print(out)
    return 0


def p7_compute(L, P):
    """sigma_sys(b) under each kernel by dp3_sigma_sys.py's recipe (NM = 1,000,000 as that lane)."""
    import csv
    NM, SEED = 1_000_000, 20261216
    pop = wbp.make_population(NM, np.random.default_rng(SEED), dr4=True)
    P(f"  master MC pairs after selection: {len(pop['s_obs'])} (NM = {NM:,}, seed {SEED}; the DP3 "
      f"lane's own settings)")
    rows_ = list(csv.DictReader(open(os.path.join(REPO, CATALOG))))
    s = np.array([float(r["sep_kAU"]) for r in rows_])*wbp.KAU
    vp = np.array([float(r["v_perp_kms"]) for r in rows_])*1e3
    Mt = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows_])
    gN = wbp.G*Mt*wbp.MSUN/s**2
    vt = vp/np.sqrt(wbp.G*Mt*wbp.MSUN/s)
    sets = {"V0 base": np.ones(len(rows_), bool),
            "V1 R_chance<0.001": np.array([float(r["R_chance"]) < 0.001 for r in rows_]),
            "V2 sep 3-20 kAU": np.array([3.0 <= float(r["sep_kAU"]) < 20.0 for r in rows_])}
    db = {"canonical": 0.001800000000000006, "alt": 0.005349999999999997}   # the filed DP7 seed means
    A0 = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
    out = {}
    for k in ("A0LINE", "AQUAL", "ROUTEA"):
        rng = np.random.default_rng(SEED)
        wbp.y_extN = lambda a0, _k=k: y_inv(_k, wbp.GEXT_PHYS/a0)
        MOD = {f: wbp.model_medians(pop, A0[f], wbp.GRID, rng) for f in ("canonical", "alt")}
        for f in ("canonical", "alt"):
            fits = {}
            for nm, mask in sets.items():
                med, sigd, cnt = wbp.bin_medians(np.log10(gN[mask]/A0[f]), vt[mask], boot=200, rng=rng)
                g, sg, chi2, nb, kap = wbp.fit_gamma(med, sigd, MOD[f], wbp.GRID)
                fits[nm] = dict(gamma=g, sigma_fit=sg, N=int(mask.sum()), kappa=kap)
            v3 = fits["V0 base"]["gamma"] + db[f]
            entries = [fits["V0 base"]["gamma"], fits["V1 R_chance<0.001"]["gamma"],
                       fits["V2 sep 3-20 kAU"]["gamma"], v3]
            spread = max(entries) - min(entries)
            b = max(0.020, 0.5*spread)
            ssys = dict(FILED[f]["ssys"])
            ssys["b"] = b
            lab = label(f, fits["V0 base"]["gamma"], fits["V0 base"]["sigma_fit"], ssys,
                        FILED[f]["anchor"])
            out[f"{k}|{f}"] = dict(fits=fits, v3_seedmean_entry=v3, spread=spread, sigma_sys_b=b,
                                   label_with_A2=lab["label"], z_N=lab["z_N"], z_A=lab["z_A"])
            P(f"  {k:7s} {f:10s} base g {fits['V0 base']['gamma']:.4f} sfit "
              f"{fits['V0 base']['sigma_fit']:.4f} | V1 {fits['V1 R_chance<0.001']['gamma']:.4f} | "
              f"V2 {fits['V2 sep 3-20 kAU']['gamma']:.4f} | V3 entry {v3:.4f} | spread {spread:.4f} "
              f"-> (b) {b:.5f} -> z_N {lab['z_N']:+.2f} z_A {lab['z_A']:+.2f} {lab['label']}")
    # restore the module's own y_extN
    wbp.y_extN = lambda a0: wbp.y_newt_from_obs(wbp.GEXT_PHYS/a0)
    return out


# ------------------------------------------------------------------ twins
def twin(name):
    """Every twin asserts a statement the lane refutes; each must EXIT 1."""
    pre = f"[twin {name}] "
    if name == "T1":
        vals = [gamma_v(k, x_footing(wbp.A0_CAN))[0] for k in ("A0LINE", "AQUAL", "ROUTEA")]
        bad = abs(max(vals) - min(vals)) < 1e-12
        print(pre + f"'the three kernels give the same anchor distance z_A' -> anchors {vals}; "
              f"spread {max(vals)-min(vals):.6f} (z_A spread "
              f"{(max(vals)-min(vals))/FILED_JSON['canonical']['sigma_b']:.3f} sigma_b)  "
              f"{'PASS (criteria WRONG)' if bad else 'BITES'}")
        return 0 if bad else 1
    if name == "T2":
        d = abs(wbp.y_newt_from_obs(1.9) - y_inv("AQUAL", 1.9))
        bad = d < 1e-6
        print(pre + f"'y_newt_from_obs is law S y = x^2/(1+x)' -> {wbp.y_newt_from_obs(1.9):.9f} vs "
              f"{y_inv('AQUAL', 1.9):.9f}, |d| {d:.6f}  {'PASS (criteria WRONG)' if bad else 'BITES'}")
        return 0 if bad else 1
    if name == "T3":
        d = abs(FILED["canonical"]["anchor"] - gamma_v("ROUTEA", 1.9)[0])
        bad = d < 1e-6
        print(pre + f"'the Arm A floor 1.1614 equals the K-ROUTEA gamma_v' -> 1.1614 vs "
              f"{gamma_v('ROUTEA', 1.9)[0]:.9f}, |d| {d:.6f}  {'PASS (criteria WRONG)' if bad else 'BITES'}")
        return 0 if bad else 1
    if name == "T4":
        a = y_inv("AQUAL", x_footing(wbp.A0_CAN))
        b = y_inv("A0LINE", x_footing(wbp.A0_CAN))
        d = abs(a - b)
        bad = d < 1e-6
        print(pre + f"'yE is the same for K-AQUAL and the a0-line' -> {a:.9f} vs {b:.9f}, |d| {d:.6f}  "
              f"{'PASS (criteria WRONG)' if bad else 'BITES'}")
        return 0 if bad else 1
    if name == "T5":
        js = {k: json.load(open(os.path.join(SCR, f"pipeline_{k}.json")))["fits"] for k in
              ("A0LINE", "AQUAL", "ROUTEA")}
        vals = [js[k]["canonical"]["gamma"] for k in js]
        spread = max(vals) - min(vals)
        bad = spread < 1e-6
        print(pre + f"'g is kernel-independent' -> gamma_hat {vals}; spread {spread:.4f} "
              f"({'PASS (criteria WRONG)' if bad else 'BITES'})")
        return 0 if bad else 1
    if name == "T6":
        A = gamma_v("A0LINE", x_footing(wbp.A0_CAN))[0]
        bad = A > FILED["canonical"]["gamma"]
        print(pre + f"'the a0-line anchor is above gamma_hat' -> {A:.6f} vs 1.1375  "
              f"{'PASS (criteria WRONG)' if bad else 'BITES'}")
        return 0 if bad else 1
    print(pre + f"unknown twin {name!r}")
    return 2


if __name__ == "__main__":
    os.makedirs(SCR, exist_ok=True)
    if len(sys.argv) >= 3 and sys.argv[1] == "twin":
        sys.exit(twin(sys.argv[2]))
    if len(sys.argv) >= 2 and sys.argv[1] == "derive":
        sys.exit(derive())
    print(__doc__)
    sys.exit(2)
