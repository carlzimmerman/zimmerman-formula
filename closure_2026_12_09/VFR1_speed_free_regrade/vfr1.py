"""
VFR1 -- regrade SR_LAW's 13 recovered expressions with the measured rotation speed removed.

Criteria: FROZEN_CRITERIA.md (committed alone first); departure D1 in DEPARTURES.md (before any S1 number).
Substitutions: S0 MEASURED (reproduction), S1 LAW (primary), S2 NEWTON (secondary).  Only lv and lj change.
Graders: SR_LAW's own sr_law_eval.grade() (A1, A2, A3, A3b, A5, A6, A7), A6 also with erratum E2 fixed, and the
audit's faithful PD1 G10a grade (175 galaxies, modes "global S" and "local multiplier").

Run from the repo root or anywhere:  python3 -B vfr1.py   [--mutate]
Writes vfr1_<main|MUTATE>.json and .out beside this file.  No network.
"""
import os, sys, re, json, math, copy, glob, contextlib, io
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SRL = os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE5", "SR_LAW")
PD1 = os.path.join(REPO, "closure_2026_11_09", "PD1_phantom_is_dust", "pd1.py")
AUD = os.path.join(HERE, "audit_2026_12_09", "srlaw", "actual_pd1_A3b.log")
sys.path.insert(0, SRL)
import srdata as S          # noqa: E402
import sr_law_eval as E     # noqa: E402
K = S.K
MUT = "--mutate" in sys.argv
SFX = "MUTATE" if MUT else "main"
OUT = []


def P(*a):
    s = " ".join(str(x) for x in a)
    OUT.append(s)
    print(s, flush=True)


def rel(p):
    return os.path.relpath(p, REPO)


A0 = {"canonical": S.A0C, "alt": S.A0A}
KPC = K.KPC
C_KIN = math.log10((10e3) ** 2 / KPC / 1e-10)   # g = V^2/R with V in 10 km/s, R in kpc, g in 1e-10 m/s^2
P(f"VFR1 {SFX}; information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; "
  f"footings never pooled; no network")
P(f"inputs: {rel(SRL)} (srdata, sr_law_eval, front_*.csv, mask_*.npy), {rel(PD1)}, {rel(AUD)}")

# ------------------------------------------------------------------ the SR table and the raw SPARC rows
HUD0, SP0 = S.load_table()
SPRAW = {r["name"]: r for r in K.load_sparc(require_lowq=False)}

# ------------------------------------------------------------------ the audit's faithful PD1 capture (verbatim logic)
src = open(PD1).read()
prefix = src[:src.index("# ---------------- gates")]
a, b = prefix.index("GALS = Q8.load_sparc();"), prefix.index("lU, lN =")
prefix = prefix[:a] + "GALS = Q8.load_sparc()\n" + prefix[b:]
PD = {"__file__": PD1, "__name__": "pd1_p2_vfr1"}
cwd = os.getcwd(); os.chdir(REPO)
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(prefix, PD1, "exec"), PD)
text = src[src.index("def sparc("):src.index("def cl_points(")]
exec(compile(text, PD1, "exec"), PD)
old = ("ge = np.where(inside, glaw(g, a0), gout) + (np.array([G * m_left(r_, left, rms) / r_ ** 2 for r_ in Rm])"
       "[:, None] if left > 0 else 0.0)")
new = ("core = np.where(inside, glaw(g, a0), gout); lf = (np.array([G * m_left(r_, left, rms) / r_ ** 2 for r_ in Rm])"
       "[:, None] if left > 0 else 0.0); ge = core + lf; CAPTURE(q, g + lf * 10 ** Tf, core * 10 ** Tf - g)")
assert text.count(old) == 1
CAPS = {"canonical": {}, "alt": {}}
CUR = {"f": None}
PD["CAPTURE"] = lambda q, n, x: CAPS[CUR["f"]].__setitem__(q["name"], (q, n, x))
exec(compile(text.replace(old, new).replace("def sparc(", "def capture_sparc("), PD1, "exec"), PD)
META = json.load(open(PD1[:-3] + ".json"))
REF = {}
for f in ("canonical", "alt"):
    CUR["f"] = f
    tab = META[f]["share_tables"]["z0.0"]
    got = PD["capture_sparc"](f, PD["A0"][f], tab)["all"]["rms"]
    ref = PD["sparc"](f, PD["A0"][f], tab)["all"]["rms"]
    REF[f] = ref
    assert abs(ref - got) < 1e-15
os.chdir(cwd)
P(f"PD1 baseline rms canonical {REF['canonical']:.5f}, alt {REF['alt']:.5f}; galaxies {len(CAPS['canonical'])}")


def base_extended():
    """the audit's per-galaxy feature table for PD1's 175 galaxies (153 SR rows + 22 built the same way)"""
    ext = {r["name"]: dict(r) for r in SP0}
    for r in K.load_sparc(require_lowq=False):
        if r["name"] in ext:
            continue
        Ms, Mg = .5 * r["L36"] * 1e9, 1.33 * r["MHI"] * 1e9; M = Ms + Mg
        v = float(np.interp(r["Reff"], r["R"], r["Vo"] / 1e3)); gmean = np.mean(r["gNv"])
        ext[r["name"]] = dict(lgb=np.log10(gmean / 1e-10), lsig=np.log10(M / (2 * np.pi * r["Reff"] ** 2) / 1e7),
                              lj=np.log10(v * r["Reff"]), fg=Mg / M, lmb=np.log10(M / 1e8),
                              lr=np.log10(np.mean(r["R"])), lreff=np.log10(r["Reff"]),
                              lv=np.log10(max(v, 1e-3) / 10), nu=S.K.nu(gmean / S.A0C),
                              nualt=S.K.nu(gmean / S.A0A))
    return ext


EXT0 = base_extended()


def pd1_grade(foot, Fs, mode, ext):
    """the audit's grade(): refit PD1's per-galaxy mass-to-light with the correction applied"""
    new, old, shifts, cross, ws, ups = [], [], [], [], [], []
    for name, (q, n, ph) in CAPS[foot].items():
        lr = np.log10(q["GO"])[:, None] - np.log10(np.maximum(n + ph, 1e-300))
        W = np.where(q["OK"], q["W"][:, None], 0.)
        f = Fs.get(name, 0.0)
        if mode == "global S":
            z = ext.get(name, {}).get("nu" if foot == "canonical" else "nualt", 2.0)
            ff = E.suppress(f, z)
        else:
            bare = q["GB"]; z = (bare + ph) / np.maximum(bare, 1e-300)
            ff = np.where(z > 1, E.suppress(f, np.where(z > 1, z, 2.0)), 1.0)
        up = np.log10(np.maximum(n + ph, 1e-300)) - np.log10(np.maximum(n + ff * ph, 1e-300))
        r0 = np.where(q["OK"], lr, 0); sh = np.where(q["OK"], up, 0)
        EN = W.sum(0); E0 = (W * r0 * r0).sum(0); s2 = (W * sh ** 2).sum(0); cr = (2 * W * r0 * sh).sum(0)
        with np.errstate(divide="ignore", invalid="ignore"):
            k0 = np.argmin(E0 / np.maximum(EN, 1e-300)); kn = np.argmin((E0 + s2 + cr) / np.maximum(EN, 1e-300))
        old.append(E0[k0]); new.append(E0[kn] + s2[kn] + cr[kn]); shifts.append(s2[k0]); cross.append(cr[k0])
        ws.append((EN[k0], EN[kn])); ups.append(PD["Q8"].UPS[kn])
    w0, w1 = np.sum(ws, axis=0)
    rms = float(np.sqrt(sum(new) / w1)); ups_med = float(np.median(ups))
    return dict(rms=rms, ups_med=ups_med, pass_rms=bool(rms <= 0.066),
                pass_=bool(rms <= 0.066 and 0.5 <= ups_med <= 0.8))


# ------------------------------------------------------------------ the substitutions
def v_hud(x, sub, a0):
    g = 10 ** x["lgb"] * 1e-10; R = 10 ** x["lr"] * KPC
    if sub == "S2":
        return math.sqrt(g * R) / 1e3
    return math.sqrt(g * float(K.nu(g / a0)) * R) / 1e3


def v_sparc(raw, sub, a0):
    R = np.asarray(raw["R"]) * KPC; gN = np.asarray(raw["gNv"])
    gl = gN if sub == "S2" else K.gl(gN / a0) * a0
    V = np.sqrt(gl * R) / 1e3
    return float(np.interp(raw["Reff"], raw["R"], V)), V


def substitute(sub, foot, mut=False):
    """deep copies of (HUD, SP, EXT) with lv, lj replaced; S0 returns the stored values"""
    HUD, SP, EXT = copy.deepcopy(HUD0), copy.deepcopy(SP0), copy.deepcopy(EXT0)
    if sub == "S0":
        return HUD, SP, EXT
    a0 = A0[foot] * (10.0 if mut else 1.0)
    for x in HUD:
        V = v_hud(x, sub, a0)
        x["lv"] = math.log10(V / 10.0); x["lj"] = math.log10(V * 10 ** x["lreff"])
    for x in SP:
        V, _ = v_sparc(SPRAW[x["name"]], sub, a0)
        x["lv"] = math.log10(max(V, 1e-3) / 10.0); x["lj"] = math.log10(V * 10 ** x["lreff"])
    for nm, x in EXT.items():
        V, _ = v_sparc(SPRAW[nm], sub, a0)
        x["lv"] = math.log10(max(V, 1e-3) / 10.0); x["lj"] = math.log10(V * 10 ** x["lreff"])
    return HUD, SP, EXT


# ------------------------------------------------------------------ A6 with erratum E2 fixed
def widths_fixed(eq_f, X, nfeat):
    """as E.widths, but returns (width, varies) per feature; a hard step reads width 0 and varies=True"""
    res = []
    q = np.percentile(X, [25, 50, 75], axis=0); rng = np.percentile(X, [1, 99], axis=0)
    for j in range(nfeat):
        best, varies = None, False
        for k in range(3):
            XX = np.tile(q[k].copy(), (400, 1)); grid = np.linspace(rng[0, j], rng[1, j], 400); XX[:, j] = grid
            with np.errstate(all="ignore"):
                yy = np.asarray(eq_f(*[XX[:, i] for i in range(nfeat)]), float)
            yy = np.broadcast_to(yy, grid.shape)
            yy = np.where(np.isfinite(yy), yy, np.nan)
            if not np.isfinite(yy).any():
                continue
            lo, hi = np.nanmin(yy), np.nanmax(yy); r = hi - lo
            if r > 1e-9 * max(1.0, abs(hi)):
                varies = True
                idx = np.where((yy >= lo + 0.1 * r) & (yy <= lo + 0.9 * r))[0]
                w = float(grid[idx[-1]] - grid[idx[0]]) if len(idx) > 1 else 0.0
            else:
                w = 0.0
            best = w if best is None else max(best, w)
        res.append((float(best or 0.0), varies))
    return res


def a6_fixed(eq, feats, rows):
    X = np.array([[x[f] for f in feats] for x in rows], float)
    fn = E.compile_eq(eq, len(feats))
    W = widths_fixed(fn, X, len(feats))
    fgs = [j for j, f in enumerate(feats) if f == "fg"]
    ws = []
    for j, (w, v) in enumerate(W):
        if not v:
            continue
        if j in fgs:
            fm = float(np.median(np.linspace(*np.percentile(X[:, j], [1, 99]), 400)))
            w = w / (fm * np.log(10.0))
        ws.append(w)
    return bool(ws and min(ws) >= 0.20), (min(ws) if ws else 0.0)


# ------------------------------------------------------------------ expressions
FRONT = []
for fn in sorted(glob.glob(os.path.join(SRL, "front_r*.csv"))):
    run = os.path.basename(fn)[len("front_"):-4]
    fit = json.load(open(os.path.join(SRL, f"fit_{run}.json")))
    tr = np.load(os.path.join(SRL, f"mask_{run}.npy"))
    for _, r in pd.read_csv(fn).iterrows():
        FRONT.append(dict(run=run, foot=fit["foot"], feats=list(fit["feats"]), tr=tr, row=r, eq=r["equation"]))
FA = pd.read_csv(os.path.join(SRL, "front_all.csv"))
FA = FA[FA.error.isna()]
VALID = {(r.run, r.equation) for r in FA.itertuples()}
FRONT = [e for e in FRONT if (e["run"], e["eq"]) in VALID]
THIRTEEN = []
for ln in open(AUD):
    m = re.match(r"A3b_joint canonical global S .*'(r\d)', '([^']*)'", ln)
    if m:
        THIRTEEN.append((m.group(1), m.group(2)))
P(f"valid expressions {len(FRONT)}; the audit's joint set (global S) {len(THIRTEEN)}")


def F_of(e, rows):
    X = np.array([[x[f] for f in e["feats"]] for x in rows], float)
    fn = E.compile_eq(e["eq"], len(e["feats"]))
    with np.errstate(all="ignore"):
        F = np.broadcast_to(np.asarray(fn(*X.T), float), (len(rows),))
    return np.clip(F, -6, 3)


def grade_all(e, sub, mut=False):
    HUD, SP, EXT = substitute(sub, e["foot"], mut)
    rows = HUD + SP
    g = E.grade(e["row"], rows, HUD, SP, e["feats"], e["tr"], e["foot"])
    if "error" in g:
        return dict(error=g["error"])
    a6ok, a6w = a6_fixed(e["eq"], e["feats"], rows)
    names = [n for n in CAPS[e["foot"]] if n in EXT]
    Xp = np.array([[EXT[n][f] for f in e["feats"]] for n in names], float)
    fn = E.compile_eq(e["eq"], len(e["feats"]))
    with np.errstate(all="ignore"):
        aa = np.clip(np.broadcast_to(np.asarray(fn(*Xp.T), float), (len(names),)), -6, 3)
    Fs = {n: v for n, v in zip(names, aa) if np.isfinite(v)}
    pdg = {m: pd1_grade(e["foot"], Fs, m, EXT) for m in ("global S", "local multiplier")}
    crit = dict(A1=g["A1"], A2=g["A2"], A3=g["A3"], A3b=g["A3b"], A5=g["A5"], A6fix=a6ok, A7=g["A7"])
    words, words_orig = {}, {}
    for m in pdg:
        c = dict(crit, A4=pdg[m]["pass_"])
        words[m] = ("SURVIVES" if all(c.values()) else "FALLS", [k for k, v in c.items() if not v])
        co = dict(c); co.pop("A6fix"); co["A6"] = g["A6"]
        words_orig[m] = ("SURVIVES" if all(co.values()) else "FALLS", [k for k, v in co.items() if not v])
    return dict(g=g, a6fix=a6ok, a6fix_w=a6w, pd1=pdg, words=words, words_orig=words_orig, F_hud=F_of(e, HUD), F_sp=F_of(e, SP),
                D_hud=np.array([x["D" if e["foot"] == "canonical" else "Dalt"] for x in HUD]),
                D_sp=np.array([x["D" if e["foot"] == "canonical" else "Dalt"] for x in SP]))


RES = dict(sfx=SFX, controls={}, thirteen={}, kid={})
FAIL = []

# ------------------------------------------------------------------ K3 substitution sanity (first: MUTATE stops here)
P("\n== K3 substitution sanity")
k3 = {}
for f in ("canonical", "alt"):
    a0t = A0[f] * (10.0 if MUT else 1.0)
    hud_dev = 0.0
    hraw = {r["name"]: r for r in K.load_huds()}
    for x in HUD0:
        V = v_hud(x, "S1", a0t)
        Dl = K.hud_row_pred(hraw[x["name"]], A0[f])[0]
        Vref = 10 ** (x["lv"] + 1) * 10 ** (-Dl / 2)
        hud_dev = max(hud_dev, abs(V / Vref - 1))
    sp_dev = 0.0
    for x in SP0:
        raw = SPRAW[x["name"]]
        _, V = v_sparc(raw, "S1", a0t)
        gB = K.gl(np.asarray(raw["gNv"]) / A0[f]) * A0[f]
        sp_dev = max(sp_dev, float(np.max(np.abs((V * 1e3) ** 2 / (np.asarray(raw["R"]) * KPC) / gB - 1))))
    ok = hud_dev <= 1e-3 and sp_dev <= 1e-10
    k3[f] = dict(hud_max_rel=hud_dev, sparc_max_rel=sp_dev, ok=ok)
    P(f"  [{f}] HUD |V_law / V_obs 10^(-D_loader/2) - 1| max {hud_dev:.2e} (<= 1e-3); "
      f"SPARC |V_law^2/R / gB - 1| max {sp_dev:.2e} (<= 1e-10) -> {'PASS' if ok else 'FAIL'}")
    if not ok:
        FAIL.append(f"K3 {f}")
RES["controls"]["K3"] = k3
if MUT:
    P("\nMUTATE: V_law built with a0 x 10.  " + ("K3 FAILED as required -> NO VERDICT; MUTATE BITES" if FAIL else
                                               "K3 PASSED -> MUTATE DOES NOT BITE (control broken)"))
    RES["mutate_bites"] = bool(FAIL)
    json.dump(RES, open(os.path.join(HERE, f"vfr1_{SFX}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"vfr1_{SFX}.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(0)

# ------------------------------------------------------------------ K0 reproduction under S0
P("\n== K0 reproduction (S0)")
S0 = {}
maxdev = 0.0
for e in FRONT:
    r = grade_all(e, "S0")
    S0[(e["run"], e["eq"])] = r
    fa = FA[(FA.run == e["run"]) & (FA.equation == e["eq"])].iloc[0]
    for k in ["test_auc", "sep", "rms_after_sparc", "after_hud"] + ["after_" + s for s in S.SUBS]:
        maxdev = max(maxdev, abs(float(r["g"][k]) - float(fa[k])))
joint = {m: sorted((k[0], k[1]) for k, r in S0.items() if r["words_orig"][m][0] == "SURVIVES"
                   and FRONT[[(e["run"], e["eq"]) for e in FRONT].index(k)]["foot"] == "canonical")
         for m in ("global S", "local multiplier")}
joint_alt = {m: sum(1 for k, r in S0.items() if r["words_orig"][m][0] == "SURVIVES"
                    and FRONT[[(e["run"], e["eq"]) for e in FRONT].index(k)]["foot"] == "alt")
             for m in ("global S", "local multiplier")}
same13 = all(sorted(joint[m]) == sorted(THIRTEEN) for m in joint)
k0ok = maxdev <= 1e-9 and same13 and all(v == 0 for v in joint_alt.values())
P(f"  front_all.csv values reproduced: max |dev| {maxdev:.2e} (<= 1e-9)")
a6lost = [k for k in THIRTEEN if not S0[k]["a6fix"]]
P(f"  of the 13, failing A6 once erratum E2 is fixed (under S0): {len(a6lost)}")
P(f"  S0 joint (A6 as written): global S {len(joint['global S'])}, local {len(joint['local multiplier'])}; "
  f"equal to the audit's 13: {same13}; alt joint {joint_alt}")
P(f"  -> {'PASS' if k0ok else 'FAIL'}")
RES["controls"]["K0"] = dict(maxdev=maxdev, same13=same13, joint_alt=joint_alt, ok=k0ok)
if not k0ok:
    FAIL.append("K0")

# ------------------------------------------------------------------ K1 invariance
P("\n== K1 invariance (expressions using neither x2 nor x7)")
k1max, n1 = 0.0, 0
for e in FRONT:
    if re.search(r"x(2|7)(?!\d)", e["eq"]):
        continue
    n1 += 1
    base = np.concatenate([F_of(e, HUD0), F_of(e, SP0)])
    for sub in ("S1", "S2"):
        H, Sp, _ = substitute(sub, e["foot"])
        d = np.concatenate([F_of(e, H), F_of(e, Sp)]) - base
        k1max = max(k1max, float(np.nanmax(np.abs(d))) if d.size else 0.0)
k1ok = k1max == 0.0
P(f"  {n1} expressions; max |dF| {k1max:.1e} -> {'PASS' if k1ok else 'FAIL'}")
RES["controls"]["K1"] = dict(n=n1, maxdF=k1max, ok=k1ok)
if not k1ok:
    FAIL.append("K1")

# ------------------------------------------------------------------ K2 planted circular
P("\n== K2 planted circular: F = 2 lv - lr - lgb - log10 nu(lgb) + c")
k2 = {}
for f in ("canonical", "alt"):
    a0 = A0[f]
    eq = (f"2*x2 - x1 - x0 - log(0.5 + sqrt(0.25 + {a0 / 1e-10:.17g}*exp(-x0*log(10))))/log(10) + {C_KIN:.17g}")
    run = "r5" if f == "canonical" else "r2"
    tr = np.load(os.path.join(SRL, f"mask_{run}.npy"))
    rowp = pd.Series(dict(equation=eq, complexity=12, sr_loss=np.nan))
    out = {}
    for sub in ("S0", "S1"):
        H, Sp, _ = substitute(sub, f)
        g = E.grade(rowp, H + Sp, H, Sp, ["lgb", "lr", "lv"], tr, f)
        Fh = F_of(dict(eq=eq, feats=["lgb", "lr", "lv"]), H)
        out[sub] = dict(A7=g["A7"], after_hud=g["after_hud"], max_abs_F_hud=float(np.max(np.abs(Fh))))
    ok = out["S0"]["A7"] and (not out["S1"]["A7"]) and out["S1"]["max_abs_F_hud"] <= 1e-9
    k2[f] = dict(out, ok=ok)
    P(f"  [{f}] S0: A7 {out['S0']['A7']} (HUD median after {out['S0']['after_hud']:+.3f}); "
      f"S1: A7 {out['S1']['A7']} (after {out['S1']['after_hud']:+.3f}), max |F| on HUDs {out['S1']['max_abs_F_hud']:.1e}"
      f" -> {'PASS' if ok else 'FAIL'}")
    if not ok:
        FAIL.append(f"K2 {f}")
RES["controls"]["K2"] = k2

P("\ncontrols: " + ("ALL PASS" if not FAIL else "FAILED " + ", ".join(FAIL) + " -> NO VERDICT"))

# ------------------------------------------------------------------ K-ID mechanism (information)
P("\n== K-ID: the kinematic identity D_kin = 2 lv - lr - lgb - log10 nu + c")
hraw = {r["name"]: r for r in K.load_huds()}
dk = np.array([2 * x["lv"] - x["lr"] - x["lgb"] - math.log10(x["nu"]) + C_KIN for x in HUD0])
dl = np.array([K.hud_row_pred(hraw[x["name"]], S.A0C)[0] for x in HUD0])
dh = np.array([x["D"] for x in HUD0])
dks = np.array([2 * x["lv"] - x["lr"] - x["lgb"] - math.log10(x["nu"]) + C_KIN for x in SP0])
ds = np.array([x["D"] for x in SP0])
kid = dict(hud_max_vs_loader=float(np.max(np.abs(dk - dl))), hud_r_vs_hiw1=float(np.corrcoef(dk, dh)[0, 1]),
           hud_med_vs_hiw1=float(np.median(dk - dh)), sparc_r=float(np.corrcoef(dks, ds)[0, 1]),
           sparc_rms=float(np.sqrt(np.mean((dks - ds) ** 2))))
P(f"  HUD: max |D_kin - D_loader| {kid['hud_max_vs_loader']:.1e}; vs HIW1's D r = {kid['hud_r_vs_hiw1']:.3f}, "
  f"median offset {kid['hud_med_vs_hiw1']:+.3f}")
P(f"  SPARC (canonical): r(D_kin, D) = {kid['sparc_r']:.3f}, rms(D_kin - D) {kid['sparc_rms']:.3f}")
RES["kid"] = kid

# ------------------------------------------------------------------ the 13 under S0, S1, S2
P("\n== the 13 (canonical): words per substitution and mode; r(F, D) on HUDs / SPARC")
P("   run  S0 (gS / loc)        S1 LAW (gS / loc)               S2 NEWTON (gS / loc)            "
  "r_HUD S0->S1   r_SP S0->S1   HUD med after S0 / S1 / S2")
emap = {(e["run"], e["eq"]): e for e in FRONT}
cnt = {s: {m: 0 for m in ("global S", "local multiplier")} for s in ("S0", "S1", "S2")}
for key in THIRTEEN:
    e = emap[key]
    R = {"S0": S0[key], "S1": grade_all(e, "S1"), "S2": grade_all(e, "S2")}
    rec = {}
    for s, r in R.items():
        if "error" in r:
            rec[s] = dict(error=r["error"]); continue
        rh = float(np.corrcoef(r["F_hud"], r["D_hud"])[0, 1]) if np.std(r["F_hud"]) > 0 else float("nan")
        rs = float(np.corrcoef(r["F_sp"], r["D_sp"])[0, 1]) if np.std(r["F_sp"]) > 0 else float("nan")
        rec[s] = dict(words={m: dict(word=w[0], fails=w[1]) for m, w in r["words"].items()},
                      pd1={m: v for m, v in r["pd1"].items()}, r_hud=rh, r_sp=rs,
                      after_hud=float(r["g"]["after_hud"]), test_auc=float(r["g"]["test_auc"]),
                      sep=float(r["g"]["sep"]), after_faint=float(r["g"]["after_faint"]))
        for m, w in r["words"].items():
            cnt[s][m] += w[0] == "SURVIVES"
    RES["thirteen"][f"{key[0]} {key[1]}"] = rec

    def wd(s):
        if "error" in rec[s]:
            return "ERROR"
        return " / ".join(("S" if rec[s]["words"][m]["word"] == "SURVIVES" else
                           "F:" + ",".join(rec[s]["words"][m]["fails"])) for m in ("global S", "local multiplier"))
    P(f"   {key[0]}   {wd('S0'):<18} {wd('S1'):<31} {wd('S2'):<31} "
      f"{rec['S0']['r_hud']:+.2f}->{rec['S1'].get('r_hud', float('nan')):+.2f}   "
      f"{rec['S0']['r_sp']:+.2f}->{rec['S1'].get('r_sp', float('nan')):+.2f}   "
      f"{rec['S0']['after_hud']:+.3f} / {rec['S1'].get('after_hud', float('nan')):+.3f} / "
      f"{rec['S2'].get('after_hud', float('nan')):+.3f}")
    P(f"        {key[1]}")
P(f"\n  survivors: S0 {cnt['S0']}; S1 {cnt['S1']}; S2 {cnt['S2']}")
RES["counts"] = cnt

if FAIL:
    word = "NO VERDICT"
else:
    gS, lo = cnt["S1"]["global S"], cnt["S1"]["local multiplier"]
    both = sum(1 for k, v in RES["thirteen"].items() if "words" in v["S1"]
               and all(v["S1"]["words"][m]["word"] == "SURVIVES" for m in ("global S", "local multiplier")))
    one = sum(1 for k, v in RES["thirteen"].items() if "words" in v["S1"]
              and sum(v["S1"]["words"][m]["word"] == "SURVIVES" for m in ("global S", "local multiplier")) == 1)
    word = ("SPEED-FREE SURVIVOR" if both else "ONE MODE ONLY" if one else "NO SURVIVOR WITHOUT MEASURED SPEED")
RES["word"] = dict(canonical=word, alt="NOTHING TO REGRADE")
P(f"\nWORD [canonical]: {word}\nWORD [alt]: NOTHING TO REGRADE (0 of SR_LAW's alt expressions pass every criterion "
  f"even with the measured speed)")
P("G10c stays FAILS / FAILS; no gate word changes.")
json.dump(RES, open(os.path.join(HERE, f"vfr1_{SFX}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"vfr1_{SFX}.out"), "w").write("\n".join(OUT) + "\n")
