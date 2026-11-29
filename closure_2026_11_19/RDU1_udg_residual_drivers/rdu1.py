#!/usr/bin/env python3
"""RDU1: what predicts the HI-rich UDG residual?  Criteria FROZEN in FROZEN_CRITERIA.md (sha256 in CRITERIA_SHA256.txt)
before this script computed any correlation.

    python3 -I rdu1.py            -> rdu1.out, rdu1.json, rdu1_table.csv
    python3 -I rdu1.py --mutate   -> rdu1_MUTATE.out (Delta shuffled, 20 seeds; must kill every correlation)

UDP1's code is EXECUTED up to its 'main' block (as CDT1 does), not edited; nothing it would write is written.
Inputs read only: UDP1 rows, HIW1 hiw1_table.csv, the record's ALFALFA a100 / Durbala+2020 / Leisman+2017 / SPARC files.
Adopts nothing.  kappa = 1/2 FITTED; not theory closed.  Footings never pooled.  Cold dark energy is a gravitating
field component, never a particle."""
import os, sys, json, math, csv, time
import numpy as np
from scipy import stats

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE)
UDP = os.path.join(CL, "UDP1_udg_population_host_field", "udp1.py")
MUT = "--mutate" in sys.argv
TAG = "rdu1_MUTATE" if MUT else "rdu1"
sys.argv = [UDP]                     # UDP1 reads its own argv: always run its central (non-mutate) path
src = open(UDP).read()
cut = src.index("# ------------------------------------------------------------------ main")
NS = {"__file__": UDP, "__name__": "udp1_exec"}
exec(compile(src[:cut], UDP, "exec"), NS)
ROWS, gl, A0, G, MSUN, KPC, DATA = (NS[k] for k in ("ROWS", "gl", "A0", "G", "MSUN", "KPC", "DATA"))
FOOTS = ("canonical", "alt")
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(s)
def tsv(fn):
    L = [l.rstrip("\n").split("\t") for l in open(fn) if not l.startswith("#") and l.strip()]
    h = [x.strip() for x in L[0]]
    return [dict(zip(h, [x.strip() for x in r])) for r in L if r[0].strip().isdigit()]
def fl(x):
    try:
        v = float(x); return v if math.isfinite(v) else float("nan")
    except Exception:
        return float("nan")

# ------------------------------------------------------------------ external tables (record copies)
LEI = {int(r["AGC"]): r for r in tsv(os.path.join(DATA, "alfalfa_huds_leisman2017.tsv"))}
A100 = {int(r["AGC"]): r for r in tsv(os.path.join(DATA, "alfalfa_a100_haynes2018.tsv"))}
D1 = {int(r["AGC"]): r for r in tsv(os.path.join(DATA, "alfalfa_sdss_durbala2020_t1.tsv"))}
D2 = {int(r["AGC"]): r for r in tsv(os.path.join(DATA, "alfalfa_sdss_durbala2020_t2.tsv"))}
def sexa(s, ra):
    s = s.strip()
    parts = s.lstrip("+-").replace(":", " ").split()
    if len(parts) != 3: return float("nan")
    sg = -1.0 if s.startswith("-") else 1.0
    h, m, x = (float(v) for v in parts)
    v = h + m / 60 + x / 3600
    return 15 * v if ra else sg * v
POSA = tsv(os.path.join(DATA, "alfalfa_a100_positions.tsv"))
PA = np.array([(sexa(r["RAJ2000"], True), sexa(r["DEJ2000"], False), fl(r["Vhel"])) for r in POSA])
PAGC = np.array([int(r["AGC"]) for r in POSA])
SPM = {}
for ln in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
    p = ln.split()
    if len(p) < 19: continue
    try: SPM[p[0]] = dict(D=float(p[2]), fD=int(p[4]), inc=float(p[5]), L=float(p[7]), Reff=float(p[9]), MHI=float(p[13]))
    except ValueError: continue
HIW = {t["name"]: float(t["D_B_can_central"]) - float(t["D_B_can_udp1"])
       for t in csv.DictReader(open(os.path.join(CL, "HIW1_udg_hi_width_red_team", "hiw1_table.csv")))}
UT = {t["name"]: t for t in csv.DictReader(open(os.path.join(CL, "UDP1_udg_population_host_field", "udp1_table.csv")))}

def n_neighbours(ra, dec, cz, D, self_agc):
    if not (math.isfinite(ra) and math.isfinite(D)): return float("nan")
    r1, d1, r2, d2 = map(np.radians, (ra, dec, PA[:, 0], PA[:, 1]))
    c = np.sin(d1) * np.sin(d2) + np.cos(d1) * np.cos(d2) * np.cos(r1 - r2)
    th = np.arccos(np.clip(c, -1, 1))
    m = (th * D < 1.0) & (np.abs(PA[:, 2] - cz) < 500) & (PAGC != self_agc)
    return float(m.sum())

# ------------------------------------------------------------------ residuals (UDP1 / CDT1 geometry)
def delta_row(r, foot):
    a0 = A0[foot]; r["_foot"] = foot
    if r["kind"] == "sparc":
        a = r["rot"]; R = a[:, 0] * KPC; Vo = a[:, 1] * 1e3
        gN = np.maximum(((a[:, 3] * 1e3) * np.abs(a[:, 3] * 1e3) + 0.5 * (a[:, 4] * 1e3) ** 2 + 0.7 * (a[:, 5] * 1e3) ** 2) / R, 1e-16)
        gB = gl(gN / a0) * a0
        Mb = r["Mstar"] + 1.33 * SPM[r["name"]]["MHI"] * 1e9
        return float(np.mean(np.log10(Vo ** 2 / R / gB))), float(np.mean(R)), Mb, r["Mstar"]
    Mb = r["Mstar"] + r["Mgas"]; R = r["Rout"] * KPC
    gN = G * Mb * MSUN / R ** 2; gB = float(gl(np.array([gN / a0]))[0]) * a0
    return math.log10((r["Vobs"] * 1e3) ** 2 / R / gB), R, Mb, r["Mstar"]

BEAM = math.radians(3.5 / 60)
TAB = []
for r in ROWS:
    if r["kind"] not in ("hud", "sparc"): continue
    t = dict(name=r["name"], H=1 if r["kind"] == "hud" else 0)
    for f in FOOTS:
        d, R, Mb, Ms = delta_row(r, f)
        sh = HIW.get(r["name"], 0.0) if r["kind"] == "hud" else 0.0
        t["D_" + f] = d + sh; t["D60_" + f] = d
        t["x_" + f] = R / math.sqrt(G * Mb * MSUN / A0[f])
    t["Mb"], t["Ms"], t["R_kpc"] = Mb, Ms, R / KPC
    if t["H"]:
        agc = int(r["name"].split()[1]); L = LEI[agc]; a = A100.get(agc, {}); d1 = D1.get(agc, {}); d2 = D2.get(agc, {})
        re = fl(L["rh"]); D = fl(L["Dist"]); cz = fl(L["cz"])
        t.update(agc=agc, re=re, D=D, cz=cz, gr=fl(L["g-r"]), gi=fl(d2.get("g-i")), ba=fl(d1.get("b/a")),
                 snr=fl(a.get("SNR")), W50=fl(a.get("W50")), W20=fl(a.get("W20")), eW50=fl(a.get("e_W50")),
                 dmeth=0.0 if cz < 6000 else 1.0, set_R=1.0 if L["Set"] == "R" else 0.0,
                 nnb=n_neighbours(fl(L["RAJ2000"]), fl(L["DEJ2000"]), cz, D, agc), fD=float("nan"), inc=float("nan"))
    else:
        s = SPM[r["name"]]; nm = r["name"]
        agc = int("".join(c for c in nm[3:] if c.isdigit())) if nm.startswith("UGC") and not nm.startswith("UGCA") else -1
        a = A100.get(agc, {}); d1 = D1.get(agc, {}); d2 = D2.get(agc, {})
        ra, de = fl(d1.get("RAJ2000")), fl(d1.get("DEJ2000"))
        t.update(agc=agc, re=s["Reff"] if s["Reff"] > 0 else float("nan"), D=s["D"], cz=fl(a.get("Vhel")), gr=float("nan"),
                 gi=fl(d2.get("g-i")), ba=fl(d1.get("b/a")), snr=fl(a.get("SNR")), W50=fl(a.get("W50")), W20=fl(a.get("W20")),
                 eW50=fl(a.get("e_W50")), dmeth=1.0 if s["fD"] == 1 else 0.0, set_R=float("nan"),
                 nnb=n_neighbours(ra, de, fl(a.get("Vhel")), s["D"], agc), fD=float(s["fD"]), inc=s["inc"], rot=r["rot"])
    TAB.append(t)
HR = [t for t in TAB if t["H"]]
lo, hi = min(math.log10(t["Mb"]) for t in HR) - 0.3, max(math.log10(t["Mb"]) for t in HR) + 0.3
TAB = [t for t in TAB if t["H"] or lo <= math.log10(t["Mb"]) <= hi]
SR = [t for t in TAB if not t["H"]]
# size line fitted on S only (P3)
xs = np.array([math.log10(t["Mb"]) for t in SR]); ys = np.array([math.log10(t["re"]) if t["re"] > 0 else np.nan for t in SR])
ok = np.isfinite(ys); SIZE_LINE = np.polyfit(xs[ok], ys[ok], 1)
for t in TAB:
    lM = math.log10(t["Mb"]); lre = math.log10(t["re"]) if t["re"] > 0 else float("nan")
    t.update(P1=lM, P2=lM - math.log10(2 * math.pi * (t["re"] * 1e3) ** 2) if t["re"] > 0 else float("nan"),
             P3=lre - float(np.polyval(SIZE_LINE, lM)), P4=1 - t["Ms"] / t["Mb"],
             P5=math.log10(t["Ms"] / (2 * math.pi * (t["re"] * 1e3) ** 2)) if t["re"] > 0 else float("nan"),
             P6=t["gr"] if t["H"] else float("nan"), P6b=t["gi"],
             M1=math.log10(t["snr"]) if t["snr"] > 0 else float("nan"),
             M2=t["W50"] / t["W20"] if t["W20"] > 0 else float("nan"), M3=t["eW50"] / t["W50"] if t["W50"] > 0 else float("nan"),
             M4=t["ba"], M5=math.log10(t["D"]), M6=t["dmeth"],
             M7=(BEAM * t["D"] * 1e3) / (2 * t["re"]) if t["re"] > 0 else float("nan"), M8=t["set_R"], M9=t["nnb"],
             M10=math.log10(t["W50"]) if t["W50"] > 0 else float("nan"))
    for f in FOOTS: t["P7_" + f] = math.log10(t["x_" + f])
OBS = [("P2", "log Sigma_b"), ("P3", "size resid at fixed M_b"), ("P4", "gas fraction"), ("P5", "log Sigma_*"),
       ("P6", "g-r (Leisman)"), ("P6b", "g-i (Durbala)"), ("P7", "log R/r_M"), ("M1", "log SNR"), ("M2", "W50/W20"),
       ("M3", "e_W50/W50"), ("M4", "SDSS b/a"), ("M5", "log D (partial)"), ("M6", "dist. method (H: cz>=6000)"),
       ("M7", "beam/size"), ("M8", "Leisman Set R"), ("M9", "N_nb a100")]
PHYS = {"P2", "P3", "P4", "P5", "P6", "P6b", "P7"}
def col(rows, k, f):
    kk = k + "_" + f if k == "P7" else k
    return np.array([t[kk] for t in rows], float)

# ------------------------------------------------------------------ statistics
def rres(a, c):
    ra = stats.rankdata(a); rc = stats.rankdata(c); b = np.polyfit(rc, ra, 1); return ra - np.polyval(b, rc)
def partial_rho(d, x, c):
    ok = np.isfinite(d) & np.isfinite(x) & np.isfinite(c); d, x, c = d[ok], x[ok], c[ok]
    if len(d) < 20 or np.ptp(x) == 0: return None
    e1 = rres(d, c); e2 = rres(x, c)
    return d, x, c, float(np.corrcoef(e1, e2)[0, 1])
def corr_stats(d, x, c, nboot, nperm, seed):
    q = partial_rho(d, x, c)
    if q is None: return None
    d, x, c, rp = q; n = len(d); rng = np.random.default_rng(seed)
    rho = float(stats.spearmanr(d, x).correlation)
    bs = []
    for _ in range(nboot):
        ix = rng.integers(0, n, n)
        if np.ptp(x[ix]) == 0: continue
        e1 = rres(d[ix], c[ix]); e2 = rres(x[ix], c[ix]); bs.append(np.corrcoef(e1, e2)[0, 1])
    e1 = rres(d, c); e2 = rres(x, c); e2s = (e2 - e2.mean()) / e2.std(); e1s = (e1 - e1.mean()) / e1.std()
    perm = np.array([abs(np.mean(rng.permutation(e1s) * e2s)) for _ in range(nperm)])
    p = float((np.sum(perm >= abs(rp) - 1e-12) + 1) / (nperm + 1))
    return dict(n=n, rho=rho, rho_p=rp, ci=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))] if bs else [np.nan, np.nan], p=p)
def bh(ps, q=0.05):
    ps = np.asarray(ps); m = len(ps); o = np.argsort(ps); thr = q * np.arange(1, m + 1) / m
    k = np.where(ps[o] <= thr)[0]; sig = np.zeros(m, bool)
    if len(k): sig[o[:k.max() + 1]] = True
    return sig
def ols(y, X):
    X1 = np.column_stack([np.ones(len(y)), X]); b, *_ = np.linalg.lstsq(X1, y, rcond=None); return b
def boot_ols(y, X, grp, nb, seed):
    rng = np.random.default_rng(seed); out = []
    idx = [np.where(grp == g)[0] for g in np.unique(grp)]
    for _ in range(nb):
        ix = np.concatenate([rng.choice(i, len(i)) for i in idx]); out.append(ols(y[ix], X[ix]))
    out = np.array(out); return np.percentile(out, 2.5, axis=0), np.percentile(out, 97.5, axis=0)

def analysis_a(rows, Dkey, f, nboot, nperm, seed):
    d = np.array([t[Dkey] for t in rows]); c = col(rows, "P1", f); res = {}
    for k, lab in OBS:
        x = col(rows, k, f); s = corr_stats(d, x, c, nboot, nperm, seed)
        if s is not None: res[k] = s
    ks = list(res); sig = bh([res[k]["p"] for k in ks])
    for k, sg in zip(ks, sig):
        res[k]["bh"] = bool(sg); res[k]["driver"] = bool(sg and abs(res[k]["rho_p"]) >= 0.25)
    return res

def effect(rows, srows, f, k, Dkey):
    d = np.array([t[Dkey] for t in rows]); x = col(rows, k, f); c = col(rows, "P1", f)
    ok = np.isfinite(d) & np.isfinite(x); b = ols(d[ok], np.column_stack([x[ok], c[ok]]))
    xs_ = col(srows, k, f); xs_ = xs_[np.isfinite(xs_)]
    if len(xs_) >= 8: xref = float(np.median(xs_)); how = "S median"
    else: xref = float(np.percentile(x[ok], 90 if b[1] > 0 else 10)); how = "H p90/p10"
    pred = b[0] + b[1] * xref + b[2] * float(np.median(c[ok]))
    return dict(slope=float(b[1]), xref=xref, how=how, shift=float(pred - np.median(d[ok])))

def analysis_b(rows, Dkey, f, nb, seed):
    y = np.array([t[Dkey] for t in rows]); I = np.array([t["H"] for t in rows], float)
    out = {}
    blocks = {"M0": [], "M1": ["P1", "P3", "P4", "P7"], "M2": ["P1", "P2", "P4", "P7"]}
    for m, bl in blocks.items():
        X = np.column_stack([I] + [col(rows, k, f) for k in bl]); ok = np.all(np.isfinite(X), 1) & np.isfinite(y)
        b = ols(y[ok], X[ok]); lo_, hi_ = boot_ols(y[ok], X[ok], I[ok], nb, seed)
        out[m] = dict(n=int(ok.sum()), nH=int(I[ok].sum()), coef=dict(zip(["c0", "c_H"] + bl, map(float, b))),
                      lo=dict(zip(["c0", "c_H"] + bl, map(float, lo_))), hi=dict(zip(["c0", "c_H"] + bl, map(float, hi_))))
    # S-only fit, predict at H
    S = [t for t in rows if not t["H"]]; H = [t for t in rows if t["H"]]; bl = blocks["M1"]
    XS = np.column_stack([col(S, k, f) for k in bl]); yS = np.array([t[Dkey] for t in S]); okS = np.all(np.isfinite(XS), 1)
    XH = np.column_stack([col(H, k, f) for k in bl]); okH = np.all(np.isfinite(XH), 1)
    bS = ols(yS[okS], XS[okS]); predH = ols_pred(bS, XH[okH]); sp_ = float(np.median(predH) - np.median(yS[okS]))
    rng = np.random.default_rng(seed + 1); bsv = []
    iS = np.where(okS)[0]
    for _ in range(nb):
        ix = rng.choice(iS, len(iS)); bb = ols(yS[ix], XS[ix]); bsv.append(np.median(ols_pred(bb, XH[okH])) - np.median(yS[ix]))
    out["S_only"] = dict(coef=dict(zip(["c0"] + bl, map(float, bS))), shift=sp_, ci=[float(np.percentile(bsv, 2.5)), float(np.percentile(bsv, 97.5))],
                         nS=int(okS.sum()))
    # matched subset on (P1, P3, P4)
    ks = ["P1", "P3", "P4"]
    ZS = np.column_stack([col(S, k, f) for k in ks]); ZH = np.column_stack([col(H, k, f) for k in ks])
    allz = np.vstack([ZS, ZH]); sd = np.nanstd(allz, 0)
    okS2 = np.all(np.isfinite(ZS), 1); okH2 = np.all(np.isfinite(ZH), 1)
    yH = np.array([t[Dkey] for t in H]); diffs = []; dist = []
    for i in np.where(okH2)[0]:
        dd = np.sqrt((((ZS[okS2] - ZH[i]) / sd) ** 2).sum(1)); j = int(np.argmin(dd)); dist.append(float(dd[j]))
        diffs.append(yH[i] - yS[okS2][j])
    diffs = np.array(diffs); rng = np.random.default_rng(seed + 2)
    bm = [np.median(rng.choice(diffs, len(diffs))) for _ in range(nb)]
    out["matched"] = dict(n=len(diffs), median=float(np.median(diffs)), ci=[float(np.percentile(bm, 2.5)), float(np.percentile(bm, 97.5))],
                          median_dist=float(np.median(dist)), n_unique_S=int(len(set(np.argmin(np.sqrt((((ZS[okS2] - ZH[i]) / sd) ** 2).sum(1))) for i in np.where(okH2)[0]))))
    # support guard
    p3, p4 = col(H, "P3", f), col(H, "P4", f)
    b3 = np.nanpercentile(p3, [10, 90]); b4 = np.nanpercentile(p4, [10, 90])
    s3, s4 = col(S, "P3", f), col(S, "P4", f)
    out["support_n"] = int(np.sum((s3 >= b3[0]) & (s3 <= b3[1]) & (s4 >= b4[0]) & (s4 <= b4[1])))
    return out
def ols_pred(b, X): return b[0] + X @ b[1:]

# ------------------------------------------------------------------ run
NB, NPERM = (2000, 5000) if not MUT else (200, 1000)
P(f"RDU1: drivers of the HI-rich UDG residual. TEST lane, criteria FROZEN (FROZEN_CRITERIA.md). Adopts nothing. "
  f"kappa = 1/2 FITTED; not theory closed.{'  MUTATION: Delta shuffled' if MUT else ''}")
P(f"Rows: H {len(HR)} HUDs; S {len(SR)} SPARC control rows with log M_b in [{lo:.2f}, {hi:.2f}]. "
  f"Size line (S): log r_e = {SIZE_LINE[0]:.3f} log M_b {SIZE_LINE[1]:+.3f}")

RESULT = {"rows": dict(H=len(HR), S=len(SR)), "size_line": list(map(float, SIZE_LINE))}
# known answers
KA = {}
if not MUT:
    for f in FOOTS:
        mx = max(abs(t["D60_" + f] - float(UT[t["name"]]["D_B_can" if f == "canonical" else "D_B_alt"])) for t in HR)
        KA[f"KA2 [{f}] per-row Delta_H (fixed i 60) equals UDP1 D_B"] = (mx, 1e-3)
    # CDT1 matched diagnostic (uses all R5 SPARC rows, not only the M_b window)
    allS = []
    for r in ROWS:
        if r["kind"] == "sparc":
            allS.append(r)
    ref = {"canonical": (-0.637, 0.005), "alt": (-0.676, -0.032)}
    for f in FOOTS:
        sp = []
        for r in allS:
            d, R, Mb, Ms = delta_row(r, f); sp.append((math.log10(Mb), R / math.sqrt(G * Mb * MSUN / A0[f]), d))
        pairs = []
        for t in HR:
            mt = [s[2] for s in sp if abs(s[0] - math.log10(t["Mb"])) <= 0.3 and abs(math.log10(s[1] / t["x_" + f])) <= 0.15]
            if mt: pairs.append((t["D_" + f], float(np.median(mt))))
        h = float(np.median([p[0] for p in pairs])); s_ = float(np.median([p[1] for p in pairs]))
        KA[f"KA1 [{f}] CDT1 HUD median {ref[f][0]:+.3f} (got {h:+.3f}, n {len(pairs)})"] = (abs(h - ref[f][0]), 0.005)
        KA[f"KA1 [{f}] CDT1 matched SPARC median {ref[f][1]:+.3f} (got {s_:+.3f})"] = (abs(s_ - ref[f][1]), 0.005)
        RESULT.setdefault("KA1", {})[f] = dict(hud=h, sparc=s_, diff=h - s_, n=len(pairs))

def run_all(tab, seed, Dshuffle=None):
    R = {}
    for f in FOOTS:
        Dk = "D_" + f
        H = [t for t in tab if t["H"]]; S = [t for t in tab if not t["H"]]
        R[f] = dict(H_median=float(np.median([t[Dk] for t in H])), S_median=float(np.median([t[Dk] for t in S])),
                    a=analysis_a(H, Dk, f, NB, NPERM, seed), b=analysis_b(tab, Dk, f, NB, seed))
        R[f]["eff"] = {k: effect(H, S, f, k, Dk) for k in R[f]["a"]}
        # within S on its own (physical only; descriptive)
        R[f]["aS"] = analysis_a(S, Dk, f, NB, NPERM, seed)
    return R

if MUT:
    rng = np.random.default_rng(2026)
    summ = {f: dict(rho=[], drivers=[], cH=[]) for f in FOOTS}
    for s in range(20):
        tab = [dict(t) for t in TAB]
        for f in FOOTS:
            Hix = [i for i, t in enumerate(tab) if t["H"]]
            v = rng.permutation([tab[i]["D_" + f] for i in Hix])
            for i, x in zip(Hix, v): tab[i]["D_" + f] = float(x)
        Ra = {f: analysis_a([t for t in tab if t["H"]], "D_" + f, f, 0, 1000, s) for f in FOOTS}
        tab2 = [dict(t) for t in TAB]
        for f in FOOTS:
            v = rng.permutation([t["D_" + f] for t in tab2])
            for t, x in zip(tab2, v): t["D_" + f] = float(x)
        for f in FOOTS:
            y = np.array([t["D_" + f] for t in tab2]); I = np.array([t["H"] for t in tab2], float)
            summ[f]["cH"].append(float(ols(y, I[:, None])[1]))
            summ[f]["rho"].append({k: abs(v["rho_p"]) for k, v in Ra[f].items()})
            summ[f]["drivers"].append(sum(v["driver"] for v in Ra[f].values()))
    ok_all = True
    for f in FOOTS:
        ks = summ[f]["rho"][0].keys()
        medr = {k: float(np.median([d[k] for d in summ[f]["rho"]])) for k in ks}
        frac = float(np.mean([d > 0 for d in summ[f]["drivers"]])); mc = float(np.median(np.abs(summ[f]["cH"])))
        P(f"[{f}] median |rho_partial| per observable: " + ", ".join(f"{k} {v:.3f}" for k, v in medr.items()))
        c1 = max(medr.values()) < 0.10; c2 = frac <= 0.10; c3 = mc < 0.10; ok_all &= c1 and c2 and c3
        P(f"[{f}] max over observables of median |rho_partial| {max(medr.values()):.3f} ({'PASS' if c1 else 'FAIL'} < 0.10); "
          f"shuffles with a BH driver {frac:.2f} ({'PASS' if c2 else 'FAIL'} <= 0.10); median |c_H| {mc:.3f} ({'PASS' if c3 else 'FAIL'} < 0.10)")
    P(f"MUTATE overall: {'PASS' if ok_all else 'FAIL'}   runtime {time.time() - T0:.0f} s")
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit(0)

R = run_all(TAB, 11)
LAB = dict(OBS)
for f in FOOTS:
    r = R[f]
    P(f"\n===== [{f}] H median {r['H_median']:+.3f} (n {len(HR)}), S median {r['S_median']:+.3f} (n {len(SR)}) =====")
    P("(a) within H: Spearman, partial Spearman at fixed log M_b [95% boot], perm p, BH, OLS shift to x_ref")
    for k, s in r["a"].items():
        e = r["eff"][k]
        P(f"  {k:3s} {LAB[k]:28s} n {s['n']:3d} rho {s['rho']:+.3f} partial {s['rho_p']:+.3f} [{s['ci'][0]:+.2f},{s['ci'][1]:+.2f}] "
          f"p {s['p']:.4f} {'BH' if s['bh'] else '  '} {'DRIVER' if s['driver'] else '      '} shift {e['shift']:+.3f} ({e['how']})")
    # coupled, reported
    d = np.array([t["D_" + f] for t in HR])
    for k in ("M10", "P1"):
        x = col(HR, k, f); ok = np.isfinite(x)
        P(f"  coupled {k} ({'log W50' if k == 'M10' else 'log M_b'}): Spearman {stats.spearmanr(d[ok], x[ok]).correlation:+.3f} (n {ok.sum()}), not graded")
    # joint within-H OLS (standardised, complete rows)
    keys = [k for k in r["a"] if k not in ("P6b", "M2", "M3") or True]
    X = np.column_stack([col(HR, k, f) for k in keys] + [col(HR, "P1", f)]); ok = np.all(np.isfinite(X), 1)
    Xs = (X[ok] - X[ok].mean(0)) / np.where(X[ok].std(0) > 0, X[ok].std(0), 1); b = ols(d[ok], Xs)
    lo_, hi_ = boot_ols(d[ok], Xs, np.zeros(ok.sum()), 1000, 3)
    resid = d[ok] - ols_pred(b, Xs); R2 = 1 - resid.var() / d[ok].var()
    P(f"  joint OLS (standardised, n {ok.sum()}, R^2 {R2:.2f}): " + "; ".join(
        f"{k} {b[i + 1]:+.3f}[{lo_[i + 1]:+.2f},{hi_[i + 1]:+.2f}]" for i, k in enumerate(keys + ['P1'])))
    r["joint"] = dict(n=int(ok.sum()), R2=float(R2), coef={k: float(b[i + 1]) for i, k in enumerate(keys + ["P1"])})
    P("(a') within S (descriptive): " + "; ".join(f"{k} {s['rho_p']:+.2f} (p {s['p']:.3f}, n {s['n']})" for k, s in r["aS"].items() if k in PHYS or k in ("M5", "M6", "M1", "M4")))
    bb = r["b"]
    P("(b) across H + S:")
    for m in ("M0", "M1", "M2"):
        q = bb[m]
        P(f"  {m} (n {q['n']}, H {q['nH']}): " + "; ".join(f"{k} {q['coef'][k]:+.3f} [{q['lo'][k]:+.3f},{q['hi'][k]:+.3f}]" for k in q["coef"]))
    q = bb["S_only"]
    P(f"  S-only physical fit predicts H minus S median: {q['shift']:+.3f} [{q['ci'][0]:+.3f},{q['ci'][1]:+.3f}] (n S {q['nS']})")
    q = bb["matched"]
    P(f"  matched (P1, P3, P4) nearest S: median H - S {q['median']:+.3f} [{q['ci'][0]:+.3f},{q['ci'][1]:+.3f}] n {q['n']}, "
      f"{q['n_unique_S']} distinct S rows, median distance {q['median_dist']:.2f} sd")
    P(f"  support guard: S rows inside the H 10-90% box of (P3, P4): {bb['support_n']} (need >= 8)")

# ------------------------------------------------------------------ (c) method swap on SPARC + distance method in S
P("\n(c) method swap: S rows with an a100 W50 (UGC = AGC), Delta_width - Delta_resolved = mean 2 log10(V_w / V_obs) at the last 3 points")
MS = []
for t in SR:
    if not (t["W50"] > 0): continue
    Vo = t["rot"][:, 1]
    q0 = 0.2; ba = t["ba"]
    ib = math.degrees(math.acos(math.sqrt(max(0.0, (ba ** 2 - q0 ** 2) / (1 - q0 ** 2))))) if math.isfinite(ba) else float("nan")
    row = dict(name=t["name"], W50=t["W50"], inc=t["inc"], i_ba=ib, Vlast=float(np.mean(Vo)))
    for lab, i in (("own_i", t["inc"]), ("i60", 60.0), ("ba_i", ib)):
        if not math.isfinite(i) or i < 5: row[lab] = float("nan"); continue
        Vw = t["W50"] / (2 * math.sin(math.radians(i))); row[lab] = float(np.mean(2 * np.log10(Vw / Vo)))
    # full HUD pipeline: point mass at 3 r_e, V from W50 at i 60
    for f in FOOTS:
        Rp = 3 * t["re"] * KPC; gN = G * t["Mb"] * MSUN / Rp ** 2; gB = float(gl(np.array([gN / A0[f]]))[0]) * A0[f]
        Vw = t["W50"] / (2 * 0.866) * 1e3; row["pipe_" + f] = math.log10(Vw ** 2 / Rp / gB) - t["D_" + f]
    MS.append(row)
for m in MS:
    P(f"  {m['name']:10s} W50 {m['W50']:5.0f} i {m['inc']:4.0f} i_ba {m['i_ba']:5.1f} V_last {m['Vlast']:6.1f}: own_i {m['own_i']:+.3f} i60 {m['i60']:+.3f} "
      f"ba_i {m['ba_i']:+.3f} pipeline(can) {m['pipe_canonical']:+.3f}")
rng = np.random.default_rng(9); RESULT["swap"] = {}
for lab in ("own_i", "i60", "ba_i", "pipe_canonical", "pipe_alt"):
    v = np.array([m[lab] for m in MS]); v = v[np.isfinite(v)]
    bs = [np.median(rng.choice(v, len(v))) for _ in range(NB)]
    RESULT["swap"][lab] = dict(n=len(v), median=float(np.median(v)), ci=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))])
    P(f"  {lab:15s} n {len(v):2d} median {np.median(v):+.3f} [{np.percentile(bs, 2.5):+.3f},{np.percentile(bs, 97.5):+.3f}]")
for f in FOOTS:
    a_ = [t["D_" + f] for t in SR if t["fD"] == 1]; b_ = [t["D_" + f] for t in SR if t["fD"] != 1]
    u = stats.mannwhitneyu(a_, b_)
    P(f"  [{f}] S distance method: Hubble flow median {np.median(a_):+.3f} (n {len(a_)}) vs redshift-independent {np.median(b_):+.3f} (n {len(b_)}), MW p {u.pvalue:.3f}")
    RESULT.setdefault("fD", {})[f] = dict(hubble=float(np.median(a_)), indep=float(np.median(b_)), p=float(u.pvalue))

# ------------------------------------------------------------------ decision
P("\n===== decision (frozen lines; both footings) =====")
W = {}
for f in FOOTS:
    r = R[f]; bb = r["b"]
    phys = False
    for m, sh in (("M1", "P3"), ("M2", "P2")):
        q = bb[m]
        if abs(q["coef"]["c_H"]) <= 0.20 and q["lo"]["c_H"] <= 0 <= q["hi"]["c_H"] and bb["S_only"]["shift"] <= -0.32: phys = True
    q = bb["M1"]; memb = q["coef"]["c_H"] <= -0.30 and q["hi"]["c_H"] < 0
    meas_drv = [k for k, s in r["a"].items() if k.startswith("M") and s["driver"] and r["eff"][k]["shift"] >= 0.32]
    sw = RESULT["swap"]["own_i"]; swap_ok = sw["n"] >= 8 and sw["median"] <= -0.30 and sw["ci"][1] < 0
    if bb["support_n"] < 8: w = "NO VERDICT (COLLINEAR)"
    elif phys: w = "PHYSICAL"
    elif memb and (meas_drv or swap_ok): w = "OBSERVATIONAL"
    elif memb: w = "NO VERDICT (MEMBERSHIP-ONLY)"
    else: w = "NO VERDICT"
    W[f] = dict(word=w, physical=phys, membership=memb, measurement_drivers=meas_drv, swap=swap_ok,
                drivers=[k for k, s in r["a"].items() if s["driver"]])
    P(f"  [{f}] {w}: membership c_H(M1) {q['coef']['c_H']:+.3f} [{q['lo']['c_H']:+.3f},{q['hi']['c_H']:+.3f}]; drivers {W[f]['drivers']}; "
      f"measurement drivers explaining the gap {meas_drv}; swap {swap_ok}")
FINAL = W["canonical"]["word"] if W["canonical"]["word"] == W["alt"]["word"] else f"NO VERDICT (FOOTING): {W['canonical']['word']} / {W['alt']['word']}"
P(f"  WORD: {FINAL}")
P("\nKnown answers:")
for k, (v, t) in KA.items(): P(f"  [{'PASS' if v <= t else 'FAIL'}] {k}: {v:.2e} (line {t})")
P(f"\nRuntime {time.time() - T0:.0f} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")

def clean(o):
    if isinstance(o, dict): return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)): return None if not math.isfinite(float(o)) else float(o)
    if isinstance(o, (np.integer,)): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o
RESULT.update(R=R, words=W, final=FINAL, KA={k: v[0] for k, v in KA.items()}, swap_rows=MS)
json.dump(clean(RESULT), open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
cols = ["name", "H", "agc", "D_canonical", "D_alt", "D60_canonical", "P1", "P2", "P3", "P4", "P5", "P6", "P6b", "P7_canonical",
        "M1", "M2", "M3", "M4", "M5", "M6", "M7", "M8", "M9", "M10", "re", "D", "fD", "inc", "R_kpc"]
with open(os.path.join(HERE, "rdu1_table.csv"), "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(cols)
    for t in TAB: w.writerow([(f"{t[c]:.5g}" if isinstance(t[c], float) else t[c]) for c in cols])
