#!/usr/bin/env python3
"""A0ZB5: does a0 track rho_DE(z) or stay flat?  Power forecast from planted mocks on every high-z kinematic sample in
the record, then (only if a sample is POWERED) one read.  Criteria: A0ZB5_CRITERIA.md (frozen, committed alone first).
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Information only; adopts nothing.
Run: OMP_NUM_THREADS=1 nice -n 15 python3 -B a0zb5.py      (MUTATE=1: fitter uses the sign-flipped template; must exit 1)
"""
import os, sys, json, math, hashlib, io, contextlib, importlib.util, csv
sys.dont_write_bytecode = True
MUT = os.environ.pop("MUTATE", "").strip() == "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
TAG = "a0zb5" + ("_MUTATE" if MUT else "")
FOOT = ("canonical", "alt")
CPL = {"DES5": (-0.752, -0.86), "Pan": (-0.838, -0.62), "Uni": (-0.667, -1.09)}
NM, NCAL, LINE = 2000, 20000, 2.8416   # D1: NCAL 400 -> 20000
OUT, CHECKS = [], []


def P(*a):
    s = " ".join(str(x) for x in a); OUT.append(s); print(s, flush=True)


def check(name, detail, ok):
    CHECKS.append(dict(name=name, detail=detail, ok=bool(ok))); P(("PASS " if ok else "FAIL ") + name + ": " + detail)


def T(z, cpl="DES5"):
    w0, wa = CPL[cpl]; z = np.asarray(z, float)
    return 0.5 * np.log10((1 + z) ** (3 * (1 + w0 + wa)) * np.exp(-3 * wa * z / (1 + z)))


def wls(z, y, w):
    W = np.sum(w); zm = np.sum(w * z) / W
    return np.sum(w * (z - zm) * (y - np.sum(w * y) / W), axis=-1) / np.sum(w * (z - zm) ** 2)


# ------------------------------------------------------------------ K0: A0ZB3 reproduced (exec up to `ctl_ok = all(`)
A3 = os.path.join(REPO, "closure_2026_12_07", "A0ZB3_a0z_on_halo_free_baryons", "a0zb3.py")
src = open(A3).read()
sha = hashlib.sha256(src.encode()).hexdigest()
cut = src.index("ctl_ok = all(")
ns = {"__file__": A3, "__name__": "a0zb3_partial"}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], A3, "exec"), ns)
z1 = np.asarray(ns["z"], float); la1 = np.log10(ns["a00"])
b, lo, hi = ns["boot_slope"](z1, la1, 3)
d1 = np.isfinite(la1); z1d = z1[d1]
refD = float(np.polyfit(z1d, T(z1d), 1)[0])
check("K0 A0ZB3 primary reproduced", f"a0zb3.py sha256 {sha[:16]}; b_ii {b:+.6f} [{lo:+.6f}, {hi:+.6f}] (rec -0.238558 "
      f"[-0.656532, +0.205685]); polyfit T on {d1.sum()} z {refD:+.6f} (rec -0.047189)",
      abs(b + 0.238558) < 1e-6 and abs(lo + 0.656532) < 1e-6 and abs(hi - 0.205685) < 1e-6 and abs(refD + 0.047189) < 1e-6
      and d1.sum() == 85)
ts = ns["ts"]
a3j = json.load(open(os.path.join(os.path.dirname(A3), "a0zb3.json")))
sys1 = max(abs(v["b"] - a3j["primary"]["b"]) for v in a3j["robustness"].values())

# ------------------------------------------------------------------ samples
SAMPLES = {}
# S1: Theil-Sen slope of log10 a0 on z, 85 galaxies; footing-independent shape
SAMPLES["S1"] = {f: dict(est=lambda y, z=z1d: ts(z, y), base=lambda c: T(z1d, c), sig_obj=np.ones(len(z1d)),
                         s_stat=(0.205685 + 0.656532) / 3.92, s_sys=sys1, n=int(len(z1d)), z=z1d) for f in FOOT}
# S2: MDZ1 bins, WLS slope of ln a0
inp = {r["key"]: r["value"] for r in csv.DictReader(open(os.path.join(REPO, "closure_2026_11_14",
                                                                       "MDZ1_muse_dark_a0_of_z", "mdz1_inputs.csv")))}
z2 = np.array([float(inp[f"mud_bin{i}_z"]) for i in range(1, 5)])
a2 = np.array([float(inp[f"mud_bin{i}_a0"]) for i in range(1, 5)]); e2 = np.array([float(inp[f"mud_bin{i}_err"]) for i in range(1, 5)])
le2 = e2 / a2; w2 = 1 / le2 ** 2
for f in FOOT:
    mj = json.load(open(os.path.join(REPO, "closure_2026_11_14", "MDZ1_muse_dark_a0_of_z", f"mdz1_{f}.json")))["cases"]["L"]
    ap = mj["as_published"]
    SAMPLES.setdefault("S2", {})[f] = dict(est=lambda y: wls(z2, y, w2), base=lambda c: math.log(10) * T(z2, c),
                                            sig_obj=le2, s_stat=ap["sigma_slope"],
                                            s_sys=(ap["P_S"] - mj["P_S_min"]) * ap["sigma_slope"], n=4, z=z2)
# S3: RC100 D_diff, the law's own speed lever per galaxy
spec = importlib.util.spec_from_file_location("rcr1", os.path.join(REPO, "closure_2026_12_07", "RCR1_rc100_raw_refit", "rcr1.py"))
m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m)
D = m.Data(); o = m.read("outcome.csv")
V = np.array(o["Vcirc_Re_kms"], float); Ve = np.array(o["Vcirc_err_kms"], float); slo = Ve / (V * math.log(10))
rj = json.load(open(os.path.join(REPO, "closure_2026_12_07", "RCR1_rc100_raw_refit", "rcr1.json")))
E_orig = m.E
for f in FOOT:
    m.E = E_orig
    lvF = D.logV("law", f, 0); sp = D.sig_pred("law", f, 0); w3 = 1 / (slo ** 2 + sp ** 2)
    dlv = {}
    for cname in CPL:
        m.E = (lambda cn: lambda z: np.sqrt(10 ** (2 * T(z, cn))))(cname)
        dlv[cname] = D.logV("law", f, 1) - lvF
    m.E = E_orig
    rd = rj[f]["reads"]["law_p0"]
    SAMPLES.setdefault("S3", {})[f] = dict(est=(lambda w: lambda y: m.stats(y, w, D.hi)[1])(w3),
                                            base=(lambda d: lambda c: d[c])(dlv), sig_obj=1 / np.sqrt(w3),
                                            s_stat=rd["boot_diff"], s_sys=rd["sys_diff"], n=int(D.n), z=D.z)
# S4: MSA1 golden, WLS slope of ln a0
for f in FOOT:
    mj = json.load(open(os.path.join(REPO, "closure_2026_11_19", "MSA1_msa3d_jwst_discs_a0z", f"msa1_{f}.json")))
    g = [x for x in mj["per_galaxy"] if x["sample"] == "golden"]
    z4 = np.array([x["z"] for x in g]); s4 = np.array([x["sig"] for x in g]); w4 = 1 / s4 ** 2
    L = mj["cases"]["L"]
    SAMPLES.setdefault("S4", {})[f] = dict(est=(lambda z, w: lambda y: wls(z, y, w))(z4, w4),
                                            base=(lambda z: lambda c: math.log(10) * T(z, c))(z4), sig_obj=s4,
                                            s_stat=L["sig_s"], s_sys=max(abs(v["s"] - L["s"]) for v in mj["single"].values()),
                                            n=len(g), z=z4)


# ------------------------------------------------------------------ power forecast
def forecast(sm, seed, cpl="DES5", sys_on=True, s_stat=None):
    rng = np.random.default_rng(seed)
    tmpl = sm["base"](cpl); S = float(sm["est"](tmpl)); s_stat = sm["s_stat"] if s_stat is None else s_stat
    Sfit = -S if MUT else S
    null = np.array([sm["est"](sm["sig_obj"] * rng.standard_normal(len(tmpl))) for _ in range(NCAL)])
    k = s_stat / np.std(null)
    s_sys = sm["s_sys"] if sys_on else 0.0
    st = math.hypot(s_stat, s_sys)
    res = {}
    for A in (0.0, 1.0):
        t = np.array([sm["est"](A * tmpl + k * sm["sig_obj"] * rng.standard_normal(len(tmpl))) for _ in range(NM)])
        t = t + s_sys * rng.standard_normal(NM)
        Ah = t / Sfit
        res[A] = dict(mean_A=float(np.mean(Ah)), se_A=float(np.std(Ah) / math.sqrt(NM)),
                      p_rej_flat=float(np.mean(np.abs(t) >= 2 * st)), p_rej_track=float(np.mean(np.abs(t - S) >= 2 * st)))
    cal = float(np.std([sm["est"](k * sm["sig_obj"] * rng.standard_normal(len(tmpl))) for _ in range(NCAL)]) / s_stat)
    noiseless = (float(sm["est"](0 * tmpl)) / Sfit, float(sm["est"](tmpl)) / Sfit)
    pw = res[1.0]["p_rej_flat"] >= 0.80 and res[0.0]["p_rej_track"] >= 0.80
    return dict(S=S, s_stat=s_stat, s_sys=s_sys, s_tot=st, ratio=abs(S) / st, k=float(k), cal=cal, noiseless=noiseless,
                A0=res[0.0], A1=res[1.0], word="POWERED" if pw else "UNPOWERED")


P(f"A0ZB5 {'MUTATE TWIN ' if MUT else ''}run. Criteria A0ZB5_CRITERIA.md. kappa = 1/2, 5.41 FITTED. Template CPL DES5 primary.")
P("Template T(z) = log10 sqrt(rho_DE/rho_DE0): " + ", ".join(f"z {zz}: {float(T(zz)):+.4f}" for zz in (0.5, 1, 1.5, 2, 2.5, 3)))
R = {}; k1 = True; k2 = True
for sname, bf in SAMPLES.items():
    for f in FOOT:
        sm = bf[f]; seed = 1000 + 10 * int(sname[1]) + (f == "alt")
        r = forecast(sm, seed)
        info = {"stat_only": forecast(sm, seed + 500, sys_on=False)}
        for c in ("Pan", "Uni"):
            info[c] = forecast(sm, seed + 600 + len(c), cpl=c)
        if sname == "S2":
            info["bars95"] = forecast(sm, seed + 700, s_stat=sm["s_stat"] / 1.96)
            info["bars95_stat_only"] = forecast(sm, seed + 800, sys_on=False, s_stat=sm["s_stat"] / 1.96)
        R[f"{sname}_{f}"] = dict(main=r, info={k: dict(ratio=v["ratio"], word=v["word"], S=v["S"], s_tot=v["s_tot"],
                                                        p1=v["A1"]["p_rej_flat"], p0=v["A0"]["p_rej_track"]) for k, v in info.items()},
                                  n=sm["n"], zmin=float(np.min(sm["z"])), zmax=float(np.max(sm["z"])))
        ok1 = abs(r["noiseless"][0]) < 1e-9 and abs(r["noiseless"][1] - 1) < 1e-9 and \
            abs(r["A0"]["mean_A"]) < 4 * r["A0"]["se_A"] + 1e-12 and abs(r["A1"]["mean_A"] - 1) < 4 * r["A1"]["se_A"] + 1e-12
        k1 &= ok1; k2 &= abs(r["cal"] - 1) < 0.03
        P(f"\n{sname} {f:9s} n {sm['n']:3d} z {np.min(sm['z']):.2f}-{np.max(sm['z']):.2f}: S {r['S']:+.5f}  sigma_stat {r['s_stat']:.5f} "
          f"sigma_sys {r['s_sys']:.5f} sigma_tot {r['s_tot']:.5f}  |S|/sigma_tot {r['ratio']:.3f}")
        P(f"   P(reject flat | A=1) {r['A1']['p_rej_flat']:.3f}  P(reject tracking | A=0) {r['A0']['p_rej_track']:.3f}  -> {r['word']}"
          f"   [mean A-hat {r['A0']['mean_A']:+.3f} / {r['A1']['mean_A']:+.3f}; cal {r['cal']:.3f}; noiseless {r['noiseless'][0]:+.1e} / {r['noiseless'][1]:.6f}]")
        for kk, v in R[f"{sname}_{f}"]["info"].items():
            P(f"   info {kk:17s}: |S|/sigma_tot {v['ratio']:.3f}  p {v['p1']:.3f} / {v['p0']:.3f}  ({v['word']})")
check("K1 planted flat and tracking skies recovered (noiseless exact; noisy mean within 4 SE)", "all samples, both footings", k1)
check("K2 calibration: null sd(t) within 3 % of sigma_stat", "all samples, both footings", k2)

ctl = all(c["ok"] for c in CHECKS)
words = {}
for f in FOOT:
    pw = [s for s in SAMPLES if R[f"{s}_{f}"]["main"]["word"] == "POWERED"]
    if not ctl:
        words[f] = "NOT EVALUABLE"
    elif not pw:
        words[f] = "UNPOWERED"
    else:
        words[f] = "POWERED SAMPLES: " + ",".join(pw) + " (read required; see criteria section 3)"
P("\nS5 ALPAKA: UNPOWERED BY RECORD (no a0(z) statistic).  S6 single-redshift objects: UNPOWERED BY CONSTRUCTION.")
for f in FOOT:
    P(f"OVERALL {f}: {words[f]}")

# ------------------------------------------------------------------ registration
REG = {}
if all(w == "UNPOWERED" for w in words.values()):
    P("\nREGISTRATION (no slope read): ideal sample, z uniform on [0.3, z_max], c free")
    for cname in CPL:
        for zmax in (1.5, 2.5, 3.5):
            zg = np.linspace(0.3, zmax, 20001); Tg = T(zg, cname); sdT = float(np.std(Tg))
            u = (zg - 0.3) / (zmax - 0.3); cov = float(np.mean((u - u.mean()) * (Tg - Tg.mean())))
            dmax = float(np.var(Tg) / (LINE * abs(cov)))
            row = dict(sdT=sdT, T_range=float(Tg.max() - Tg.min()), drift_max_dex=dmax,
                       N_req={str(sg): int(math.ceil((LINE * sg / sdT) ** 2)) for sg in (0.20, 0.614)})
            REG[f"{cname}_{zmax}"] = row
            P(f"  {cname:4s} z_max {zmax}: sd_z(T) {sdT:.4f} dex, T range {row['T_range']:.4f}; N_req {row['N_req']['0.2']:,} "
              f"(sigma_gal 0.20) / {row['N_req']['0.614']:,} (0.614); tolerable linear drift low-to-high z {dmax:.4f} dex")
    # two-point design: anchor at z 0.45 (T max) and high-z end
    for zh in (2.0, 2.5, 3.0):
        dT = float(T(0.45) - T(zh))
        P(f"  two-bin design (DES5): z 0.45 vs {zh}: Delta T {dT:.4f} dex -> per-bin mean error needed {dT / LINE / math.sqrt(2):.4f} dex;"
          f" N per bin {int(math.ceil((0.20 * LINE * math.sqrt(2) / dT) ** 2)):,} (0.20) / {int(math.ceil((0.614 * LINE * math.sqrt(2) / dT) ** 2)):,} (0.614)")

json.dump(dict(mutate=MUT, checks=CHECKS, a0zb3_sha256=sha, words=words, samples=R, registration=REG), open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ctl else 1)
