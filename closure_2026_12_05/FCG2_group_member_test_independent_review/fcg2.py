#!/usr/bin/env python3
"""FCG2 (FROZEN_CRITERIA.md da76d3228f): independent, hostile review of FCG1's SPARC group-member test.
POST HOC, information only. Adopts nothing. kappa = 1/2 and 5.41 FITTED. Footings never pooled.

Own code throughout. The only imported code is PD1's own pd1.py (lines above its run block, exec'd from PD1's folder),
used as the shared known answer for claim A and as the source of the share table, the law, QX8's loader and the
exact-field terms (the record's G10a grader). FCG1's scripts are not imported or read by this file.

    caffeinate -i nice -n 17 python3 -B fcg2.py            -> fcg2.out, fcg2.json
"""
import os, sys, io, json, math, time, contextlib
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import warnings; warnings.filterwarnings("ignore")
import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
L = []
def P(s=""): print(s, flush=True); L.append(str(s))
P("FCG2 run. POST HOC, information only: changes no row or gate word, adopts nothing; the frame convention stays PROPOSED.")

# ------------------------------------------------------------------ PD1's own grader, from PD1's own folder
PD1 = os.path.join(ROOT, "closure_2026_11_09", "PD1_phantom_is_dust", "pd1.py")
src = open(PD1).read(); cut = src.index("# ---------------- run")
ns = {"__file__": PD1, "__name__": "pd1_prefix"}; a_ = sys.argv; sys.argv = [PD1]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:cut], PD1, "exec"), ns)
sys.argv = a_
GALS, PRE, glaw, halo_of, m_left, share_table, footing_bg, sparc = (ns[k] for k in ("GALS", "PRE", "glaw", "halo_of", "m_left", "share_table", "footing_bg", "sparc"))
Q8 = ns["Q8"]; G, MS, KPC, G_KPC = ns["G"], ns["MS"], ns["KPC"], ns["G_KPC"]; A0 = ns["A0"]; FOOTS = ("canonical", "alt")
UPS = Q8.UPS; I05 = int(np.argmin(abs(UPS - 0.50))); I04 = int(np.argmin(abs(UPS - 0.40))); I06 = int(np.argmin(abs(UPS - 0.60)))
NAMES = [q["name"] for q in GALS]; IDX = {n: i for i, n in enumerate(NAMES)}
P(f"PD1 prefix exec'd from {os.path.relpath(PD1, ROOT)}: {len(GALS)} SPARC galaxies, UPS grid {UPS[0]:.2f}-{UPS[-1]:.2f} ({len(UPS)})  [{time.time()-T0:.0f}s]")
TAB = {f: share_table(footing_bg(f), A0[f], 0.0) for f in FOOTS}
VSTAR = {"canonical": 668.5, "alt": 807.9}    # FCG1 FROZEN_CRITERIA.md:47 (the definition under review)
KMS = 1e3

# ------------------------------------------------------------------ KA-A: PD1's own sparc()
RES = dict(criteria="da76d3228f", note="POST HOC, information only; adopts nothing")
FC = {"canonical": dict(rms=0.05627, line=0.06605, mrms=0.03803, mline=0.04751), "alt": dict(rms=0.05583, line=0.06583, mrms=0.03265, mline=0.04260)}
BASE = {}; KA = {}
for f in FOOTS:
    b = sparc(f, A0[f], TAB[f], trunc=False); s = sparc(f, A0[f], TAB[f], trunc=True)
    st = (s["all"]["rms"] <= b["all"]["rms"] + 0.010 and abs(s["all"]["mean"]) <= 0.05 and s["massive"]["rms"] <= b["massive"]["rms"] + 0.010 and abs(s["massive"]["mean"]) <= 0.05)
    ok = (abs(s["all"]["rms"] - FC[f]["rms"]) <= 2e-5 and abs(b["all"]["rms"] + 0.010 - FC[f]["line"]) <= 2e-5 and abs(s["massive"]["rms"] - FC[f]["mrms"]) <= 2e-5
          and abs(b["massive"]["rms"] + 0.010 - FC[f]["mline"]) <= 2e-5 and st)
    BASE[f] = dict(L0=b, G10a=s); KA[f"KA-A {f}"] = bool(ok)
    P(f"KA-A [{f}] PD1 sparc(): G10a rms {s['all']['rms']:.5f} (FCG1 {FC[f]['rms']}), line {b['all']['rms']+0.010:.5f} ({FC[f]['line']}), mean {s['all']['mean']:+.4f}; "
      f"massive {s['massive']['rms']:.5f} ({FC[f]['mrms']}), line {b['massive']['rms']+0.010:.5f} ({FC[f]['mline']}); status {'PASS' if st else 'FAIL'} -> {'PASS' if ok else 'FAIL'}")

# ------------------------------------------------------------------ my own per-galaxy grader
MASSIVE = np.array([q["meta"]["Vflat"] >= 250.0 for q in GALS])
CACHE = {}
def parts(i, f, trunc=True):
    key = (i, f, trunc)
    if key in CACHE: return CACHE[key]
    q = GALS[i]; R = q["R"]; Rm = q["Rm"]; a0 = A0[f]
    VB2 = np.sign(q["Vgas"]) * q["Vgas"] ** 2 + 0.5 * q["Vdisk"] ** 2 + 0.7 * q["Vbul"] ** 2
    Mbs = max(float(np.max(np.clip(VB2 * R / G_KPC, 0, None))), 1e3)
    rt, rms, left = halo_of(TAB[f], Mbs, trunc); g = q["GB"]
    if math.isfinite(rt):
        gt = G * Mbs * MS / rt ** 2; pht = float(glaw(gt, a0)) - gt
        gl = np.where((Rm < rt)[:, None], glaw(g, a0), g + pht * (rt / Rm[:, None]) ** 2)
    else: gl = glaw(g, a0)
    lft = (np.array([G * m_left(r_, left, rms) / r_ ** 2 for r_ in Rm])[:, None]) if left > 0 else np.zeros((len(Rm), 1))
    out = dict(lg_law=np.log10(np.maximum(gl + lft, 1e-300)), lg_N=np.log10(np.maximum(g + lft, 1e-300)), T=PRE[f][i])
    CACHE[key] = out; return out
def lgp(i, f, moved=None, tmode=1, trunc=True, useT=True):
    p = parts(i, f, trunc); T = p["T"] if useT else 0.0
    out = p["lg_law"] + T
    if moved is not None and moved.any():
        mv = p["lg_N"] + (T if tmode == 2 else 0.0)
        out = np.where(moved[:, None], mv, out)
    return out
def fitrow(i, lp, GO=None, kfix=None):
    q = GALS[i]; GO = q["GO"] if GO is None else GO; OK, W = q["OK"], q["W"]
    r = np.where(OK, np.log10(GO)[:, None] - lp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
    wr2 = (Wm * r * r).sum(0); wr = (Wm * r).sum(0); ws = Wm.sum(0)
    k = int(np.argmin(wr2 / np.maximum(ws, 1e-300))) if kfix is None else kfix
    return wr2[k], wr[k], ws[k], k, r
def pooled(rows, idx):
    a = sum(rows[i][0] for i in idx); b = sum(rows[i][1] for i in idx); c = sum(rows[i][2] for i in idx); return math.sqrt(a / c), b / c
ROWS0 = {}
for f in FOOTS:
    ROWS0[f] = {"G10a": [fitrow(i, lgp(i, f))[:3] for i in range(len(GALS))], "L0": [fitrow(i, lgp(i, f, trunc=False))[:3] for i in range(len(GALS))]}
    d = []
    for k_, ref in (("G10a", BASE[f]["G10a"]), ("L0", BASE[f]["L0"])):
        ra, ma = pooled(ROWS0[f][k_], range(len(GALS))); rm, mm = pooled(ROWS0[f][k_], np.where(MASSIVE)[0])
        d += [abs(ra - ref["all"]["rms"]), abs(ma - ref["all"]["mean"]), abs(rm - ref["massive"]["rms"]), abs(mm - ref["massive"]["mean"])]
    KA[f"KA-0 {f}"] = bool(max(d) <= 1e-10); P(f"KA-0 [{f}] my grader vs PD1 sparc(): max |diff| {max(d):.2e} (line 1e-10) -> {'PASS' if KA[f'KA-0 {f}'] else 'FAIL'}")
LINE = {f: dict(all=BASE[f]["L0"]["all"]["rms"] + 0.010, massive=BASE[f]["L0"]["massive"]["rms"] + 0.010) for f in FOOTS}

# ------------------------------------------------------------------ R_3 (RGK1 grid, my interpolation / fit)
NPZ = np.load(os.path.join(ROOT, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz"), allow_pickle=True)
LMG = NPZ["LMG"]; iv = list(NPZ["variants"]).index("c"); iz = int(np.argmin(abs(NPZ["ZG"])))
R3T = {f: np.log10(NPZ["R3_kpc"][list(NPZ["foots"]).index(f), iv, :, iz]) for f in FOOTS}
R3F = {f: np.polyfit(LMG, R3T[f], 1) for f in FOOTS}
def R3(f, lm): return float(10 ** (np.interp(lm, LMG, R3T[f]) if LMG[0] <= lm <= LMG[-1] else np.polyval(R3F[f], lm)))
def Vlaw(f, Mb): return (G * Mb * MS * A0[f]) ** 0.25 / KMS
def Mlaw(f, V): return (V * KMS) ** 4 / (G * A0[f]) / MS
for f in FOOTS:
    mw = R3(f, 10.825); h = R3(f, math.log10(Mlaw(f, 200.0))); ref = {"canonical": (99.49, 123.9), "alt": (99.45, 116.2)}[f]
    KA[f"KA-R {f}"] = bool(abs(mw / ref[0] - 1) <= 0.005 and abs(h / ref[1] - 1) <= 0.01)
    P(f"KA-R [{f}] MW R_3 {mw:.2f} kpc ({ref[0]}), host at 200 km/s {h:.1f} kpc ({ref[1]}) -> {'PASS' if KA[f'KA-R {f}'] else 'FAIL'}")

# ------------------------------------------------------------------ KA-H and dwarfs (RB2 class statistic; X1 Newton rows)
import csv
RB2 = json.load(open(os.path.join(ROOT, "closure_2026_11_09/RB2_form_b_hosted_rows/rb2.json")))
X1 = {(r["footing"], r["name"]): r for r in csv.DictReader(open(os.path.join(ROOT, "rebuild_2026_10_22/X1_hosted_recount/x1_per_system.csv")))}
def bmed(vals, sds, nb=4000, seed=11):
    rng = np.random.default_rng(seed); v = np.asarray(vals, float); s = np.asarray(sds, float); n = len(v); m = np.empty(nb)
    for b in range(nb):
        ix = rng.integers(0, n, n); m[b] = np.median(v[ix] + rng.normal(0, 1, n) * s[ix])
    q = np.percentile(m, [2.5, 50, 97.5]); return dict(median=float(q[1]), lo=float(q[0]), hi=float(q[2]))
def lab(st): return "B CONSISTENT" if st["lo"] <= 0 <= st["hi"] else ("B FAILS HIGH" if st["lo"] > 0 else "B FAILS LOW")
VHD = {"MW": 200.0, "M31": 230.0}
def dwarf_moves(f, p, reading, w, mwR3):
    x = X1[(f, p["name"])]; d = float(x["d_host_kpc"]); Mb = 10 ** float(x["logMstar"]); r12 = p["r12_pc"] / 1e3
    hR3 = mwR3 if p["host"] == "MW" else R3(f, math.log10(Mlaw(f, 230.0)))
    if d >= hR3: return False
    own3 = R3(f, math.log10(Mb)); rJA = p["rJ_over_r12"]["prim"] * r12
    Vh = VHD[p["host"]]; rJB = d * (G_KPC * Mb / (2 * Vh * Vh * d)) ** (1 / 3); RA = 2 * G_KPC * Mb / w ** 2
    if reading == "L-A": return own3 >= rJA and r12 > RA
    if reading == "L-B": return own3 >= rJB and r12 > RA
    if reading == "L-PA": return r12 > max(RA, min(own3, rJA))
    if reading == "L-PB": return r12 > max(RA, min(own3, rJB))
    if reading == "L-ACT": return r12 > RA
    if reading == "L-RGD": return r12 > own3
def dwarf_class(f, cls, reading, w, mwR3):
    per = [p for p in RB2["footings"][f]["per_system"] if p["cls"] == cls]; v = []; s = []; nm = 0
    for p in per:
        if p["host"] in VHD and dwarf_moves(f, p, reading, w, mwR3):
            x = X1[(f, p["name"])]; v.append(float(x["Delta[Newton]"])); s.append(float(x["sdMC[Newton]"])); nm += 1
        else: v.append(p["Delta"]["prim"]); s.append(p["sd"]["prim"])
    st = bmed(v, s); st.update(n=len(per), nmov=nm, label=lab(st)); return st
kh1 = dwarf_class("canonical", "MW ultra-faint", "L-A", 50.0, R3("canonical", 10.825)); kh2 = dwarf_class("canonical", "MW ultra-faint", "L-B", 50.0, R3("canonical", 10.825))
KA["KA-H"] = bool(abs(kh1["median"] - 1.138) <= 0.002 and kh1["nmov"] == 14 and abs(kh2["median"] - 1.709) <= 0.002 and kh2["nmov"] == 18)
P(f"KA-H canonical MW ultra-faint test A w 50: {kh1['nmov']}/{kh1['n']} move, {kh1['median']:+.3f} (HSG2 14/31 +1.138); test B: {kh2['nmov']}/{kh2['n']}, {kh2['median']:+.3f} (HSG2 18/31 +1.709) -> {'PASS' if KA['KA-H'] else 'FAIL'}")
RES["KA"] = KA
if not all(KA.values()):
    P("A KNOWN ANSWER FAILED: STOP (criteria section 2)."); open(os.path.join(HERE, "fcg2.out"), "w").write("\n".join(L) + "\n")
    json.dump(RES, open(os.path.join(HERE, "fcg2.json"), "w"), indent=1, default=float); sys.exit(1)

# ------------------------------------------------------------------ catalogue: match table, KT2017 tables 2 / 3
CD = os.path.join(ROOT, "campaign_fresh_gravity/CFG393_group_catalogue_rar")
def read_tsv(path):
    rows = []; hdr = None; skip = 0
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("#") or not line.strip(): continue
        t = line.rstrip("\n").split("\t")
        if hdr is None: hdr = t; skip = 2; continue
        if skip: skip -= 1; continue
        rows.append({h: x.strip() for h, x in zip(hdr, t)})
    return rows
def fl(x):
    try: return float(x)
    except (TypeError, ValueError): return None
T3 = {r["PGC"]: r for r in read_tsv(os.path.join(CD, "data/kt2017_table3.tsv"))}
T2 = {r["PGC1"]: r for r in read_tsv(os.path.join(CD, "data/kt2017_table2.tsv"))}
POS = {r["Name"].replace(" ", ""): r for r in read_tsv(os.path.join(CD, "data/sparc_table1_pos.tsv"))}
MT = list(csv.DictReader(open(os.path.join(CD, "cfg393_match_table.csv"))))
MEM = sorted([r for r in MT if r["flag"] == "OK" and r["catalogue"] == "KT2017" and r["pgc"] != r["group_pgc1"]], key=lambda r: r["sparc_name"])
NON = sorted([r for r in MT if r["flag"] == "OK" and r["pgc"] == r["group_pgc1"]], key=lambda r: r["sparc_name"])
P(f"\nmatch table: members {len(MEM)}, non-members {len(NON)}")
def sep(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(math.radians, (ra1, de1, ra2, de2))
    return 2 * math.asin(math.sqrt(math.sin((d2 - d1) / 2) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((r2 - r1) / 2) ** 2))

def meta(n): return GALS[IDX[n]]["meta"]
def Mb_gal(n): m = meta(n); return (0.5 * m["L36"] + 1.33 * m["MHI"]) * 1e9
def Vf_gal(n): m = meta(n); return m["Vflat"] if m["Vflat"] > 0 else float(np.max(GALS[IDX[n]]["Vobs"]))

def geometry(r):
    """Per member: host positions, distances and speeds by FCG1's axes (own code)."""
    n = r["sparc_name"]; m3 = T3.get(r["pgc"]); c3 = T3.get(r["group_pgc1"]); g2 = T2.get(r["group_pgc1"])
    if m3 is None or g2 is None: return None
    Dg = fl(g2.get("Dist")) or meta(n)["D"]
    out = dict(name=n, pgc=r["pgc"], pgc1=r["group_pgc1"], Dg=Dg, d={}, M={}, W={})
    hp = {"HP1": (fl(c3["RAJ2000"]), fl(c3["DEJ2000"])) if c3 else None, "HP2": (fl(g2["_RA.icrs"]), fl(g2["_DE.icrs"]))}
    for k, pos in hp.items():
        if pos is None or None in pos: continue
        dp = sep(fl(m3["RAJ2000"]), fl(m3["DEJ2000"]), *pos) * Dg * 1e3
        Dm, eDm = fl(m3.get("Dist")), fl(m3.get("e_Dist"))
        if k == "HP1": Dh, eDh = (fl(c3.get("Dist")), fl(c3.get("e_Dist"))) if c3 else (None, None)
        else: Dh, eDh = Dg, fl(g2.get("e_Dist"))
        if None in (Dm, eDm, Dh, eDh): d2 = dp
        else:
            sg = math.hypot(Dm * eDm / 100, Dh * eDh / 100); d2 = math.hypot(dp, max(0.0, abs(Dm - Dh) - 2 * sg) * 1e3)
        out["d"][k] = {"D1": dp, "D2": d2, "D3": 4 / math.pi * dp}
    lk3 = fl(c3["logK"]) if c3 else None; lmk = fl(g2.get("logMK")); lk2 = fl(g2.get("logK"))
    out["M"] = {"Ma": 0.6 * 10 ** lk3 if lk3 else None, "Mb": 10 ** lmk / 6.41 if lmk else None, "Mc": 0.6 * 10 ** lk2 if lk2 else None}
    sv = fl(g2.get("sigmaV")); h3 = fl(m3.get("HRV")); h2 = fl(g2.get("HRV"))
    out["W"] = {"W1": math.sqrt(3) * sv if sv else None, "W2": 50.0, "W3": 300.0, "W4": "law",
                "W5": math.sqrt(3) * abs(h3 - h2) if (h3 is not None and h2 is not None and h3 != h2) else None}
    out["dV"] = (h3 - h2) if (h3 is not None and h2 is not None) else None; out["sigV"] = sv
    out["Dm"] = fl(m3.get("Dist")); out["eDm"] = fl(m3.get("e_Dist")); out["Dh"] = fl(c3.get("Dist")) if c3 else None; out["eDh"] = fl(c3.get("e_Dist")) if c3 else None
    return out
GEO = {r["sparc_name"]: geometry(r) for r in MEM}
MISS = [n for n, g in GEO.items() if g is None or n not in IDX]
P(f"geometry for {sum(1 for g in GEO.values() if g)}; missing from KT2017 tables or SPARC: {MISS}")
HPS, DS, MSs, WS, TS = ("HP1", "HP2"), ("D1", "D2", "D3"), ("Ma", "Mb", "Mc"), ("W1", "W2", "W3", "W4", "W5"), (1, 2)
CELLS = [(a, b, c, d, e) for a in HPS for b in DS for c in MSs for d in WS for e in TS]
PRIMARY = ("HP1", "D1", "Mb", "W1", 1)
READINGS = ("L-A", "L-B", "L-PA", "L-PB", "L-ACT", "L-RGD")

def state(f, n, cell, geo=None):
    """Member n's state in a cell: dict with inside, boundary (kpc; points with R > boundary move) or None."""
    g = (geo or GEO)[n]; hp, dk, mk, wk, _ = cell
    if g is None or hp not in g["d"]: return None
    d = g["d"][hp][dk]; Mh = g["M"][mk]
    if Mh is None: return None
    Vh = Vlaw(f, Mh); R3h = R3(f, math.log10(Mh)); w = g["W"][wk]; w = Vh if w == "law" else w
    inside = (d < R3h) and (Vh < VSTAR[f])
    Mb = Mb_gal(n); Vf = Vf_gal(n); own3 = R3(f, math.log10(Mb))
    rJA = d * Vf / (math.sqrt(2) * Vh); rJB = d * (G_KPC * Mb / (2 * Vh * Vh * d)) ** (1 / 3)
    RA = 2 * G_KPC * Mb / w ** 2 if w else math.inf
    return dict(d=d, Mh=Mh, Vh=Vh, R3h=R3h, w=w, inside=inside, own3=own3, rJA=rJA, rJB=rJB, RA=RA, Mb=Mb)
def boundary(st, reading):
    if st is None or not st["inside"]: return math.inf
    if reading == "L-A": return math.inf if st["own3"] < st["rJA"] else st["RA"]
    if reading == "L-B": return math.inf if st["own3"] < st["rJB"] else st["RA"]
    if reading == "L-PA": return max(st["RA"], min(st["own3"], st["rJA"]))
    if reading == "L-PB": return max(st["RA"], min(st["own3"], st["rJB"]))
    if reading == "L-ACT": return st["RA"]
    if reading == "L-RGD": return st["own3"]
def moved_mask(n, bnd): return GALS[IDX[n]]["R"] > bnd

# ------------------------------------------------------------------ data-test machinery
LOWG = 10 ** -10.5
def svals(i, f, GO=None, kfix=None, useT=True, trunc=True):
    q = GALS[i]; lp = lgp(i, f, trunc=trunc, useT=useT); w2, w1, ws, k, r = fitrow(i, lp, GO, kfix)
    low = q["OK"][:, k] & (q["GB"][:, I05] < LOWG)
    if not low.any(): return None, k
    return float((q["W"][low] * r[low, k]).sum() / q["W"][low].sum()), k
def xval(i):
    q = GALS[i]; ok = q["OK"][:, I05]; return float(np.median(np.log10(q["GB"][ok, I05])))
def covars(n):
    m = meta(n); Mb = Mb_gal(n); return dict(x=xval(IDX[n]), sb=math.log10(max(m["SBdisk"], 1e-3)), fg=1.33 * m["MHI"] * 1e9 / Mb, lD=math.log10(m["D"]), inc=m["Inc"], Q=m["Q"])
def nnD(sm, Xm, sn, Xn, k=10, Qm=None, Qn=None):
    """D = mean over members of (s_m - mean s of the k nearest non-members in X (Euclidean))."""
    Xm = np.atleast_2d(Xm.T).T if Xm.ndim == 1 else Xm; Xn = np.atleast_2d(Xn.T).T if Xn.ndim == 1 else Xn
    dif = []
    for j in range(len(sm)):
        dd = np.sqrt(((Xn - Xm[j]) ** 2).sum(1))
        if Qm is not None:
            same = np.where(Qn == Qm[j])[0]
            if len(same) == 0: continue
            o = same[np.argsort(dd[same], kind="stable")[:k]]
        else: o = np.argsort(dd, kind="stable")[:k]
        dif.append(sm[j] - sn[o].mean())
    return float(np.mean(dif)), np.array(dif)
def boot(sm, Xm, sn, Xn, nb=2000, seed=20261205, k=10, Qm=None, Qn=None):
    rng = np.random.default_rng(seed); out = np.empty(nb)
    for b in range(nb):
        im = rng.integers(0, len(sm), len(sm)); jn = rng.integers(0, len(sn), len(sn))
        out[b] = nnD(sm[im], Xm[im], sn[jn], Xn[jn], k, None if Qm is None else Qm[im], None if Qn is None else Qn[jn])[0]
    return float(out.std(ddof=1)), float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))

MEMN = [r["sparc_name"] for r in MEM if r["sparc_name"] in IDX]; NONN = [r["sparc_name"] for r in NON if r["sparc_name"] in IDX]
COV = {n: covars(n) for n in MEMN + NONN}
def sample(f, names, GOmap=None, kfix=None, useT=True, trunc=True):
    s = []; kk = []; nm = []
    for n in names:
        v, k = svals(IDX[n], f, None if GOmap is None else GOmap.get(n), kfix, useT, trunc)
        if v is not None: s.append(v); nm.append(n); kk.append(k)
    return np.array(s), nm, kk
def X_of(names, keys):
    return np.array([[COV[n][k] for k in keys] for n in names], float)

DT = {}
for f in FOOTS:
    sm, nm_m, km = sample(f, MEMN); sn, nm_n, kn = sample(f, NONN)
    DT[f] = dict(sm=sm, nm_m=nm_m, km=km, sn=sn, nm_n=nm_n, kn=kn)
    xm = X_of(nm_m, ["x"]); xn = X_of(nm_n, ["x"])
    D, _ = nnD(sm, xm, sn, xn); sd, lo, hi = boot(sm, xm, sn, xn)
    DT[f].update(D=D, sd=sd, lo=lo, hi=hi)
    P(f"\n[{f}] PRIMARY data test (my exact grader, acceleration match k 10, galaxy bootstrap 2000): members {len(sm)}, non-members {len(sn)}; "
      f"D = {D:+.4f} +- {sd:.4f} [{lo:+.4f}, {hi:+.4f}] -> {'NO DIFFERENCE FOUND' if lo <= 0 <= hi else 'MEMBERS DIFFER'}")
RES["primary"] = {f: {k: DT[f][k] for k in ("D", "sd", "lo", "hi")} | dict(n_m=len(DT[f]["sm"]), n_n=len(DT[f]["sn"])) for f in FOOTS}
P(f"  members without low-acceleration points: {[n for n in MEMN if n not in DT['canonical']['nm_m']]}")

# ------------------------------------------------------------------ variants
VAR = {f: {} for f in FOOTS}
def run_var(f, tag, sm, nm_m, sn, nm_n, keys, k=10, qmatch=False, std=False):
    Xm = X_of(nm_m, keys); Xn = X_of(nm_n, keys)
    if std:
        allX = np.vstack([Xm, Xn]); mu = allX.mean(0); sg = allX.std(0); Xm = (Xm - mu) / sg; Xn = (Xn - mu) / sg
    Qm = np.array([COV[n]["Q"] for n in nm_m]) if qmatch else None; Qn = np.array([COV[n]["Q"] for n in nm_n]) if qmatch else None
    D, _ = nnD(sm, Xm, sn, Xn, k, Qm, Qn); sd, lo, hi = boot(sm, Xm, sn, Xn, k=k, Qm=Qm, Qn=Qn)
    VAR[f][tag] = dict(D=D, sd=sd, lo=lo, hi=hi, n_m=len(sm), n_n=len(sn), excl0=bool(not (lo <= 0 <= hi)))
    P(f"  [{f}] {tag:34s} D {D:+.4f} +- {sd:.4f} [{lo:+.4f}, {hi:+.4f}] (n {len(sm)} / {len(sn)}){'  EXCLUDES 0' if VAR[f][tag]['excl0'] else ''}")
P("\n=== variants (claim B attacks) ===")
for f in FOOTS:
    d = DT[f]; sm, nm_m, sn, nm_n = d["sm"], d["nm_m"], d["sn"], d["nm_n"]
    for keys, tag in ((["sb"], "match log SBdisk"), (["fg"], "match gas fraction"), (["lD"], "match log distance"), (["inc"], "match inclination")):
        run_var(f, tag, sm, nm_m, sn, nm_n, keys)
    run_var(f, "match Q exact, then x", sm, nm_m, sn, nm_n, ["x"], qmatch=True)
    run_var(f, "joint std (x, SB, fgas, Q)", sm, nm_m, sn, nm_n, ["x", "sb", "fg", "Q"], std=True)
    run_var(f, "acceleration k 5", sm, nm_m, sn, nm_n, ["x"], k=5)
    run_var(f, "acceleration k 20", sm, nm_m, sn, nm_n, ["x"], k=20)
    a, b_, c = sample(f, MEMN, useT=False, trunc=False); a2, b2, c2 = sample(f, NONN, useT=False, trunc=False)
    run_var(f, "V-grader: the law alone", a, b_, a2, b2, ["x"])
    for kf, tg in ((I05, "V-pop Upsilon 0.50 fixed"), (I04, "V-pop Upsilon 0.40 fixed"), (I06, "V-pop Upsilon 0.60 fixed")):
        a, b_, _ = sample(f, MEMN, kfix=kf); a2, b2, _ = sample(f, NONN, kfix=kf); run_var(f, tg, a, b_, a2, b2, ["x"])
        if kf == I05: DT[f]["pop"] = dict(sm=a, nm_m=b_, sn=a2, nm_n=b2, D=VAR[f][tg]["D"], sd=VAR[f][tg]["sd"])
    iso = [n for n in nm_n if next((r for r in MT if r["sparc_name"] == n), {}).get("Nm") == "1"]
    keep = [j for j, n in enumerate(nm_n) if n in iso]; run_var(f, "V-iso non-members in groups of one", sm, nm_m, sn[keep], [nm_n[j] for j in keep], ["x"])
    km_ = [j for j, n in enumerate(nm_m) if COV[n]["Q"] <= 2]; kn_ = [j for j, n in enumerate(nm_n) if COV[n]["Q"] <= 2]
    run_var(f, "V-Q members and non-members Q <= 2", sm[km_], [nm_m[j] for j in km_], sn[kn_], [nm_n[j] for j in kn_], ["x"])
    # V-reg: OLS of s on (1, member, x, SB, fgas, Q), galaxy bootstrap of the member coefficient
    names = nm_m + nm_n; y = np.concatenate([sm, sn]); mem = np.r_[np.ones(len(sm)), np.zeros(len(sn))]
    Xr = np.column_stack([np.ones(len(y)), mem, X_of(names, ["x", "sb", "fg", "Q"])])
    beta = np.linalg.lstsq(Xr, y, rcond=None)[0][1]; rng = np.random.default_rng(20261205); bb = []
    for _ in range(2000):
        im = rng.integers(0, len(sm), len(sm)); jn = len(sm) + rng.integers(0, len(sn), len(sn)); ix = np.r_[im, jn]
        bb.append(np.linalg.lstsq(Xr[ix], y[ix], rcond=None)[0][1])
    bb = np.array(bb); lo, hi = np.percentile(bb, [2.5, 97.5])
    VAR[f]["V-reg"] = dict(D=float(beta), sd=float(bb.std(ddof=1)), lo=float(lo), hi=float(hi), excl0=bool(not (lo <= 0 <= hi)))
    P(f"  [{f}] {'V-reg OLS member coefficient':34s} D {beta:+.4f} +- {bb.std(ddof=1):.4f} [{lo:+.4f}, {hi:+.4f}]{'  EXCLUDES 0' if VAR[f]['V-reg']['excl0'] else ''}")
    # V-pt: point-level bootstrap (galaxies fixed, low points resampled within each galaxy, Upsilon at its best value)
    rng = np.random.default_rng(20261205); Xm = X_of(nm_m, ["x"]); Xn = X_of(nm_n, ["x"])
    def pts(names, ks):
        o = []
        for n, k in zip(names, ks):
            i = IDX[n]; q = GALS[i]; r = fitrow(i, lgp(i, f), kfix=k)[4]; low = np.where(q["OK"][:, k] & (q["GB"][:, I05] < LOWG))[0]
            o.append((r[low, k], q["W"][low]))
        return o
    pm = pts(nm_m, d["km"]); pn = pts(nm_n, d["kn"]); out = []
    for _ in range(2000):
        def draw(pp): return np.array([((w[ix := rng.integers(0, len(r), len(r))] * r[ix]).sum() / w[ix].sum()) for r, w in pp])
        out.append(nnD(draw(pm), Xm, draw(pn), Xn)[0])
    out = np.array(out); VAR[f]["V-pt point bootstrap"] = dict(D=d["D"], sd=float(out.std(ddof=1)), lo=float(np.percentile(out, 2.5)), hi=float(np.percentile(out, 97.5)))
    P(f"  [{f}] {'V-pt point-level bootstrap':34s} sd {out.std(ddof=1):.4f} [{np.percentile(out, 2.5):+.4f}, {np.percentile(out, 97.5):+.4f}] (galaxy-level sd {d['sd']:.4f})")
RES["variants"] = VAR

# ------------------------------------------------------------------ plants: predicted D per cell, G10a per cell
def plant_GO(f, n, mask, tmode, k0):
    """g_obs at moved points times (the reading's prediction / the law's prediction) at Upsilon index k0."""
    i = IDX[n]; q = GALS[i]; p = parts(i, f)
    lmv = p["lg_N"][:, k0] + (p["T"][:, k0] if tmode == 2 else 0.0); lun = p["lg_law"][:, k0] + p["T"][:, k0]
    return np.where(mask, q["GO"] * 10 ** (lmv - lun), q["GO"])
def predicted_D(f, movers, tmode, pop=False):
    """movers: {name: mask}. Returns (D, movers-only D, measured movers-only D)."""
    d = DT[f]["pop"] if pop else DT[f]; kfix = I05 if pop else None
    sm = d["sm"].copy(); nm = d["nm_m"]; xm = X_of(nm, ["x"]); xn = X_of(d["nm_n"], ["x"])
    which = []
    for j, n in enumerate(nm):
        if n in movers and movers[n].any():
            k0 = I05 if pop else DT[f]["km"][DT[f]["nm_m"].index(n)]
            v, _ = svals(IDX[n], f, plant_GO(f, n, movers[n], tmode, k0), kfix); sm[j] = v; which.append(j)
    D = nnD(sm, xm, d["sn"], xn)[0]
    if which:
        w = np.array(which); Dmv = nnD(sm[w], xm[w], d["sn"], xn)[0]; Dmv0 = nnD(d["sm"][w], xm[w], d["sn"], xn)[0]
    else: Dmv = Dmv0 = None
    return D, Dmv, Dmv0, len(which)
def g10a(f, movers, tmode, exclude=()):
    rows = list(ROWS0[f]["G10a"])
    for n, m in movers.items():
        if n in exclude or not m.any(): continue
        i = IDX[n]; rows[i] = fitrow(i, lgp(i, f, m, tmode))[:3]
    ra, ma = pooled(rows, range(len(GALS))); rm, mm = pooled(rows, np.where(MASSIVE)[0])
    c = dict(rms_all=ra > LINE[f]["all"], mean_all=abs(ma) > 0.05, rms_massive=rm > LINE[f]["massive"], mean_massive=abs(mm) > 0.05)
    return dict(rms=ra, mean=ma, mrms=rm, mmean=mm, fails=any(c.values()), trips=[k for k, v in c.items() if v])
def movers_in(f, cell, reading, geo=None, names=None):
    out = {}; info = {}
    for n in (names or MEMN):
        st = state(f, n, cell, geo); b = boundary(st, reading)
        if math.isfinite(b):
            m = moved_mask(n, b)
            if m.any(): out[n] = m; info[n] = st
    return out, info

P("\n=== cells: G10a word and predicted D per reading (my code) ===")
CELLRES = {f: {} for f in FOOTS}
for f in FOOTS:
    for rd in READINGS:
        for cell in CELLS:
            mv, _ = movers_in(f, cell, rd)
            gr = g10a(f, mv, cell[4]); gx = g10a(f, mv, cell[4], exclude=("NGC5985",))
            D, Dmv, Dmv0, nmv = predicted_D(f, mv, cell[4]); Dp = predicted_D(f, mv, cell[4], pop=True)[0]
            CELLRES[f][(rd,) + cell] = dict(nmove=len(mv), movers=sorted(mv), N5985=("NGC5985" in mv), g10a=gr, g10a_noN5985=gx, D=D, Dmv=Dmv, Dmv0=Dmv0, nmv_stat=nmv, Dpop=Dp)
    P(f"  [{f}] {len(READINGS) * len(CELLS)} cells done  [{time.time()-T0:.0f}s]")

# summaries
SUM = {f: {} for f in FOOTS}
for f in FOOTS:
    sd = DT[f]["sd"]; Dm = DT[f]["D"]; sdp = DT[f]["pop"]["sd"]; Dmp = DT[f]["pop"]["D"]
    P(f"\n[{f}] measured D {Dm:+.4f} +- {sd:.4f}; V-pop (Upsilon 0.50 fixed) {Dmp:+.4f} +- {sdp:.4f}")
    P(f"  {'reading':6s} | G10a fails /180 | fail w/o N5985 moved | rms-line alone | fails with NGC5985 unmoved | pred D primary | pred D range (all) | sep >2sd / >3sd (180) | D2 only >2sd | W2 only >2sd | reasonable min |pred| (sep?) | V-pop sep >2sd")
    for rd in READINGS:
        cs = {c: CELLRES[f][(rd,) + c] for c in CELLS}
        nf = sum(v["g10a"]["fails"] for v in cs.values()); nf_noN = sum(1 for v in cs.values() if v["g10a"]["fails"] and not v["N5985"])
        nrms = sum(1 for v in cs.values() if "rms_all" in v["g10a"]["trips"])
        nfx = sum(v["g10a_noN5985"]["fails"] for v in cs.values())
        Ds = np.array([v["D"] for v in cs.values()]); s2 = int(np.sum(abs(Ds - Dm) > 2 * sd)); s3 = int(np.sum(abs(Ds - Dm) > 3 * sd))
        d2 = [c for c in CELLS if c[1] == "D2"]; w2 = [c for c in CELLS if c[3] == "W2"]
        s2d2 = sum(abs(cs[c]["D"] - Dm) > 2 * sd for c in d2); s2w2 = sum(abs(cs[c]["D"] - Dm) > 2 * sd for c in w2)
        rs = [c for c in CELLS if c[3] in ("W1", "W4", "W5")]; cmin = min(rs, key=lambda c: abs(cs[c]["D"])); dmin = cs[cmin]["D"]
        Dp = np.array([v["Dpop"] for v in cs.values()]); sp2 = int(np.sum(abs(Dp - Dmp) > 2 * sdp))
        pr = cs[PRIMARY]
        word = "PASSES" if nf == 0 else ("FAILS" if nf == 180 else "FRAGILE"); wordx = "PASSES" if nfx == 0 else ("FAILS" if nfx == 180 else "FRAGILE")
        SUM[f][rd] = dict(fails=nf, word=word, fails_without_N5985_moved=nf_noN, rms_line_alone=nrms, fails_N5985_unmoved=nfx, word_N5985_unmoved=wordx,
                          D_primary=pr["D"], nmove_primary=pr["nmove"], sigmas_primary=(Dm - pr["D"]) / sd, D_min=float(Ds.min()), D_max=float(Ds.max()),
                          sep2=s2, sep3=s3, sep2_D2=int(s2d2), n_D2=len(d2), sep2_W2=int(s2w2), n_W2=len(w2), reasonable_min=dict(cell=list(cmin), D=dmin, sep2=bool(abs(dmin - Dm) > 2 * sd)),
                          pop_sep2=sp2, pop_D_primary=pr["Dpop"], pop_D_range=[float(Dp.min()), float(Dp.max())],
                          g10a_primary=pr["g10a"], Dmv_primary=pr["Dmv"], Dmv0_primary=pr["Dmv0"])
        P(f"  {rd:6s} | {nf:3d} {word:8s} | {nf_noN:3d} | {nrms:3d} | {nfx:3d} {wordx:8s} | {pr['D']:+.3f} ({pr['nmove']} move; {(Dm - pr['D']) / sd:.1f} sd) | [{Ds.min():+.3f}, {Ds.max():+.3f}] | "
          f"{s2:3d} / {s3:3d} | {s2d2}/{len(d2)} | {s2w2}/{len(w2)} | {dmin:+.3f} {cmin} ({'yes' if abs(dmin - Dm) > 2 * sd else 'NO'}) | {sp2}/180 (primary {pr['Dpop']:+.3f})")
RES["summary"] = SUM
# per-axis separation counts (L-ACT and L-A), for the REVIEW table
AX = {f: {} for f in FOOTS}
for f in FOOTS:
    sd = DT[f]["sd"]; Dm = DT[f]["D"]
    for rd in ("L-A", "L-B", "L-ACT", "L-PB"):
        for ai, (axn, vals) in enumerate((("HP", HPS), ("D", DS), ("M", MSs), ("W", WS), ("T", TS))):
            for v in vals:
                cs = [CELLRES[f][(rd,) + c] for c in CELLS if c[ai] == v]
                AX[f][f"{rd}|{axn}={v}"] = dict(n=len(cs), sep2=int(sum(abs(x["D"] - Dm) > 2 * sd for x in cs)), Dmin=float(min(x["D"] for x in cs)), Dmax=float(max(x["D"] for x in cs)),
                                                fails=int(sum(x["g10a"]["fails"] for x in cs)))
RES["axes"] = AX
P("\nper-axis: separated at 2 sd / cells, predicted D range, G10a fails")
for f in FOOTS:
    for k, v in AX[f].items():
        if k.startswith(("L-ACT", "L-A|")): P(f"  [{f}] {k:14s} sep2 {v['sep2']:2d}/{v['n']:2d}  D [{v['Dmin']:+.3f}, {v['Dmax']:+.3f}]  fails {v['fails']}/{v['n']}")
P("\nprimary cell G10a under L-A / L-ACT:")
for f in FOOTS:
    for rd in ("L-A", "L-ACT", "L-PB", "L-PA"):
        g = CELLRES[f][(rd,) + PRIMARY]["g10a"]; P(f"  [{f}] {rd}: {CELLRES[f][(rd,) + PRIMARY]['nmove']} move; rms {g['rms']:.4f} (line {LINE[f]['all']:.4f}), massive {g['mrms']:.4f} (line {LINE[f]['massive']:.4f}), trips {g['trips']}")

# ------------------------------------------------------------------ twins
P("\n=== twins ===")
TW = {f: {} for f in FOOTS}
for f in FOOTS:
    d = DT[f]; xm = X_of(d["nm_m"], ["x"]); xn = X_of(d["nm_n"], ["x"])
    mv, _ = movers_in(f, PRIMARY, "L-ACT"); sm = d["sm"].copy()
    for j, n in enumerate(d["nm_m"]):
        if n in mv: sm[j] = svals(IDX[n], f, plant_GO(f, n, mv[n], 1, d["km"][j]))[0]
    D, _ = nnD(sm, xm, d["sn"], xn); sdb, lo, hi = boot(sm, xm, d["sn"], xn)
    TW[f]["TW-P"] = dict(D=D, lo=lo, hi=hi, bites=bool(hi < 0)); P(f"  [{f}] TW-P planted L-ACT primary removal: D {D:+.4f} [{lo:+.4f}, {hi:+.4f}] -> {'BITES' if hi < 0 else 'DOES NOT BITE'}")
    sm2 = []
    for j, n in enumerate(d["nm_m"]):
        i = IDX[n]; q = GALS[i]; m = q["GB"][:, I05] < LOWG; sm2.append(svals(i, f, np.where(m, q["GO"] * 10 ** -0.05, q["GO"]))[0])
    sm2 = np.array(sm2); D2_, _ = nnD(sm2, xm, d["sn"], xn); _, lo2, hi2 = boot(sm2, xm, d["sn"], xn)
    TW[f]["uniform -0.05"] = dict(D=D2_, lo=lo2, hi=hi2); P(f"  [{f}] uniform -0.05 dex on members' low points (refit): D {D2_:+.4f} [{lo2:+.4f}, {hi2:+.4f}]")
    # minimum detectable shift: share of 200 bootstrap draws with the planted D below -1.96 sd_real
    MDS = {}
    for delta in (0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.10):
        sp = []
        for j, n in enumerate(d["nm_m"]):
            i = IDX[n]; q = GALS[i]; m = q["GB"][:, I05] < LOWG; sp.append(svals(i, f, np.where(m, q["GO"] * 10 ** -delta, q["GO"]))[0])
        sp = np.array(sp); rng = np.random.default_rng(7); det = 0
        for b in range(200):
            im = rng.integers(0, len(sp), len(sp)); jn = rng.integers(0, len(d["sn"]), len(d["sn"]))
            det += nnD(sp[im], xm[im], d["sn"][jn], xn[jn])[0] < -1.96 * d["sd"]
        MDS[delta] = det / 200
    mds = next((dl for dl in sorted(MDS) if MDS[dl] >= 0.8), None); TW[f]["MDS"] = dict(table=MDS, mds=mds)
    P(f"  [{f}] minimum detectable shift (>= 80 % of 200 draws below -1.96 sd): {mds} dex; detection shares {MDS}")
    # TW-S label shuffle
    allS = np.concatenate([d["sm"], d["sn"]]); allX = np.vstack([xm, xn]); nM = len(d["sm"]); rng = np.random.default_rng(20261205); Ds = []; ex = 0
    for s_ in range(200):
        perm = rng.permutation(len(allS)); im, jn = perm[:nM], perm[nM:]
        D0 = nnD(allS[im], allX[im], allS[jn], allX[jn])[0]; _, l_, h_ = boot(allS[im], allX[im], allS[jn], allX[jn], nb=300, seed=s_)
        Ds.append(D0); ex += not (l_ <= 0 <= h_)
    ok = abs(np.mean(Ds)) <= 0.25 * d["sd"] and ex / 200 <= 0.12
    TW[f]["TW-S"] = dict(meanD=float(np.mean(Ds)), excl=ex, passes=bool(ok)); P(f"  [{f}] TW-S 200 shuffles: mean D {np.mean(Ds):+.4f} (line {0.25 * d['sd']:.4f}), intervals excluding 0 {ex}/200 -> {'PASS' if ok else 'FAIL'}")

# TW-W wrong membership
def wrong_list(seed):
    rng = np.random.default_rng(seed); pool = list(NONN); fake = [pool[j] for j in rng.choice(len(pool), 45, replace=False)]
    realgeo = [GEO[r["sparc_name"]] for r in MEM]; perm = rng.permutation(len(realgeo))
    geo = {n: (dict(realgeo[perm[j]], name=n) if realgeo[perm[j]] else None) for j, n in enumerate(fake)}
    return fake, geo
for f in FOOTS:
    fake, geo = wrong_list(20261205); mv, _ = movers_in(f, PRIMARY, "L-ACT", geo, fake)
    gr = g10a(f, mv, 1); real = CELLRES[f][("L-ACT",) + PRIMARY]["g10a"]
    nonpool = [n for n in NONN if n not in fake] + MEMN
    sm, nmm, _ = sample(f, fake); sn, nmn, _ = sample(f, nonpool); xm = X_of(nmm, ["x"]); xn = X_of(nmn, ["x"])
    D, _ = nnD(sm, xm, sn, xn); _, lo, hi = boot(sm, xm, sn, xn)
    ok = (not any(n in MEMN for n in mv)) and ("NGC5985" not in mv) and not (abs(gr["rms"] - real["rms"]) <= 0.001 and abs(gr["mrms"] - real["mrms"]) <= 0.001) and lo <= 0 <= hi
    shares = []; heavy = []
    for s_ in range(200):
        fk, ge = wrong_list(1000 + s_); m_, _ = movers_in(f, PRIMARY, "L-ACT", ge, fk); g_ = g10a(f, m_, 1)
        shares.append(g_["fails"]); heavy.append(any(MASSIVE[IDX[n]] for n in m_))
    TW[f]["TW-W"] = dict(nmove=len(mv), movers=sorted(mv), g10a=gr, D=D, lo=lo, hi=hi, passes=bool(ok), share_fail_200=float(np.mean(shares)), share_massive_moved_200=float(np.mean(heavy)))
    P(f"  [{f}] TW-W wrong list: {len(mv)} move (no real member: {not any(n in MEMN for n in mv)}; NGC5985 moved: {'NGC5985' in mv}); G10a rms {gr['rms']:.4f} massive {gr['mrms']:.4f} "
      f"(real {real['rms']:.4f} / {real['mrms']:.4f}) {'FAILS' if gr['fails'] else 'PASSES'}; data test D {D:+.4f} [{lo:+.4f}, {hi:+.4f}] -> {'PASS' if ok else 'FAIL'}")
    P(f"  [{f}] TW-W over 200 wrong lists: L-ACT primary cell FAILS G10a in {100 * np.mean(shares):.0f} %; a Vflat >= 250 galaxy moved in {100 * np.mean(heavy):.0f} %")
RES["twins"] = TW

# ------------------------------------------------------------------ NGC5985, 3-D placement, spot check
P("\n=== NGC5985 ===")
g = GEO["NGC5985"]; m3 = T3[g["pgc"]]; c3 = T3[g["pgc1"]]; g2 = T2[g["pgc1"]]
P(f"  member row: PGC {g['pgc']} {m3['Name']} HRV {m3['HRV']} Dist {m3['Dist']} e {m3['e_Dist']} % PGC1 {m3['PGC1']}")
P(f"  host  row: PGC {g['pgc1']} {c3['Name']} HRV {c3['HRV']} Dist {c3['Dist']} e {c3['e_Dist']} %; group: Nm {g2['Nm']} HRV {g2['HRV']} Dist {g2['Dist']} sigmaV {g2['sigmaV']} logMK {g2['logMK']} logK {g2['logK']}")
for f in FOOTS:
    for mk in MSs:
        st1 = state(f, "NGC5985", ("HP1", "D1", mk, "W1", 1)); st2 = state(f, "NGC5985", ("HP1", "D2", mk, "W1", 1))
        P(f"  [{f}] {mk}: d_proj {st1['d']:.1f} kpc, D2 {st2['d']:.1f} kpc, host R_3 {st1['R3h']:.1f} kpc -> {'inside' if st1['inside'] else 'outside'} / {'inside' if st2['inside'] else 'outside'}; "
              f"R_A at W1 ({st1['w']:.0f} km/s) {st1['RA']:.1f} kpc; R_last {GALS[IDX['NGC5985']]['R'][-1]:.1f} kpc")
P(f"  |Delta V_los| {abs(g['dV']):.0f} km/s vs sigma_V {g['sigV']} -> {abs(g['dV']) / g['sigV']:.1f} sigma_V" if g["sigV"] else "  no sigma_V")
P("\n=== 3-D placement of all members (HP1; per host-baryon choice: inside by projection / under D2) ===")
PLACE = {}
for f in ("canonical",):
    for n in MEMN:
        gg = GEO[n]
        if gg is None: continue
        row = []
        for mk in MSs:
            a = state(f, n, ("HP1", "D1", mk, "W1", 1)); b = state(f, n, ("HP1", "D2", mk, "W1", 1))
            row.append(f"{mk} {'in' if a and a['inside'] else 'out'}/{'in' if b and b['inside'] else 'out'} (R3h {a['R3h']:.0f})" if a else f"{mk} n/a")
        rat = abs(gg["dV"]) / gg["sigV"] if (gg["dV"] is not None and gg["sigV"]) else None
        PLACE[n] = dict(dproj=gg["d"]["HP1"]["D1"] if "HP1" in gg["d"] else None, d2=gg["d"]["HP1"]["D2"] if "HP1" in gg["d"] else None, dV_over_sig=rat, Dm=gg["Dm"], eDm=gg["eDm"], Dh=gg["Dh"], eDh=gg["eDh"])
        P(f"  {n:12s} d_proj {PLACE[n]['dproj']:7.1f} D2 {PLACE[n]['d2']:7.1f} kpc; D_m {gg['Dm']} +-{gg['eDm']}% D_h {gg['Dh']} +-{gg['eDh']}%; |dV|/sigV {('%.1f' % rat) if rat is not None else 'n/a'}; " + "; ".join(row))
nin = {mk: sum(1 for n in MEMN if (s := state("canonical", n, ("HP1", "D1", mk, "W1", 1))) and s["inside"]) for mk in MSs}
nin2 = {mk: sum(1 for n in MEMN if (s := state("canonical", n, ("HP1", "D2", mk, "W1", 1))) and s["inside"]) for mk in MSs}
ninter = [n for n, v in PLACE.items() if v["dV_over_sig"] is not None and v["dV_over_sig"] > 3]
P(f"  inside by projection {nin}; under D2 {nin2}; |dV| > 3 sigma_V: {ninter}")
RES["placement"] = dict(per_member=PLACE, inside_D1=nin, inside_D2=nin2, dV_gt_3sig=ninter)
P("\n=== ten-member spot check ===")
SPOT = {}
pick = [MEMN[j] for j in range(0, 45, 5)] + ["NGC5985"]
for n in pick:
    r = next(x for x in MEM if x["sparc_name"] == n); m3 = T3.get(r["pgc"]); ps = POS.get(n); g2 = T2.get(r["group_pgc1"])
    s_ = sep(fl(ps["_RAJ2000"]), fl(ps["_DEJ2000"]), fl(m3["RAJ2000"]), fl(m3["DEJ2000"])) * 206264.8 if ps and m3 else None
    Dk, eDk = fl(m3.get("Dist")), fl(m3.get("e_Dist")); Ds_, eDs = meta(n)["D"], meta(n)["eD"]
    zd = (abs(Dk - Ds_) / math.hypot(Dk * eDk / 100, eDs)) if (Dk and eDk) else None
    SPOT[n] = dict(kt_name=m3["Name"], sep_arcsec=s_, pgc1_ok=(m3["PGC1"] == r["group_pgc1"]), group_row=g2 is not None, D_kt=Dk, D_sparc=Ds_, z_dist=zd)
    P(f"  {n:12s} KT name '{m3['Name']}' sep {s_:.1f}\" PGC1 {m3['PGC1']} == {r['group_pgc1']}: {m3['PGC1'] == r['group_pgc1']}; group row {g2 is not None}; D KT {Dk} (+-{eDk}%) vs SPARC {Ds_} +- {eDs} -> z {('%.1f' % zd) if zd is not None else 'n/a'}")
RES["spot"] = SPOT

# ------------------------------------------------------------------ claim E: the movers' regime against XF1's
P("\n=== claim E: movers at the primary cell, L-ACT ===")
XC = json.load(open(os.path.join(ROOT, "closure_2026_11_08/XF1_moving_host_field/xf1_cells.json")))["cells"]
EM = {}
for f in FOOTS:
    mv, info = movers_in(f, PRIMARY, "L-ACT"); tot = 0; far = 0; rows = []
    for n in sorted(mv):
        q = GALS[IDX[n]]; st = info[n]; R = q["R"]; m = mv[n]; tot += m.sum(); far += (R[m] >= 10 * st["RA"]).sum()
        Rd = meta(n)["Rdisk"]; rM = math.sqrt(G * st["Mb"] * MS / A0[f]) / KPC; gpar = st["RA"] / (2 * Rd)
        gN = q["GB"][-1, I05]; gext_N = G * st["Mh"] * MS / (st["d"] * KPC) ** 2; gext = float(glaw(gext_N, A0[f]))
        rows.append(dict(name=n, Mb=st["Mb"], w=st["w"], RA=st["RA"], Rlast=float(R[-1]), Rdisk=Rd, rM=rM, frac10=float((R[m] >= 10 * st["RA"]).mean()), gpar=gpar, gN_gext=gN / gext, nmoved=int(m.sum()), npts=len(R)))
    EM[f] = dict(rows=rows, frac_points_ge_10RA=far / tot if tot else None, med_gpar=float(np.median([r["gpar"] for r in rows])), med_gN_gext=float(np.median([r["gN_gext"] for r in rows])))
    for r in rows: P(f"  [{f}] {r['name']:12s} M_b {r['Mb']:.2e} w {r['w']:.0f} R_A {r['RA']:6.2f} R_disk {r['Rdisk']:5.2f} r_M {r['rM']:5.2f} R_last {r['Rlast']:6.2f} kpc; moved {r['nmoved']}/{r['npts']}, at >= 10 R_A {100 * r['frac10']:.0f} %; gpar {r['gpar']:.2f}; g_N/g_ext at R_last {r['gN_gext']:.2f}")
    P(f"  [{f}] all moved points at r >= 10 R_A: {100 * EM[f]['frac_points_ge_10RA']:.0f} %; median gpar {EM[f]['med_gpar']:.2f}; median g_N/g_ext {EM[f]['med_gN_gext']:.2f}")
    for b in ("B1", "B2", "B3", "B4"):
        c = XC[f][b]; gp = [d_["gpar"] for r_ in c["rows"] for d_ in r_["derived"]]; gr_ = [ro["gN_over_gext"] for r_ in c["rows"] for d_ in r_["derived"] for ro in d_["readouts"]]
        ra = [ro["r_over_RA"] for r_ in c["rows"] for d_ in r_["derived"] for ro in d_["readouts"] if "r_over_RA" in ro]
        EM[f][f"XF1 {b}"] = dict(label=c["label"], gpar=[min(gp), max(gp)], gN_gext=[min(gr_), max(gr_)], r_over_RA=[min(ra), max(ra)] if ra else None)
        P(f"  [{f}] XF1 {b} ({c['label']}): gpar {min(gp):.1e}-{max(gp):.2f}; g_N/g_ext {min(gr_):.3f}-{max(gr_):.2f}" + (f"; r/R_A {min(ra):.1f}-{max(ra):.1f}" if ra else ""))
RES["claimE"] = EM

# ------------------------------------------------------------------ claim F: dwarf rows under L-PA (clause 4) and L-ACT
P("\n=== dwarf rows under L-PA (clause 4) and L-ACT (own code; RB2 statistic, X1 Newton rows) ===")
DW = {}
for f in FOOTS:
    for mwk, mwR in (("99.5", R3(f, 10.825)), ("Vc200", R3(f, math.log10(Mlaw(f, 200.0))))):
        for rd in ("L-PA", "L-ACT"):
            for w in (50.0, 300.0):
                for cls in ("MW classical", "MW ultra-faint", "bright M31"):
                    st = dwarf_class(f, cls, rd, w, mwR); DW[f"{f}|{mwk}|{rd}|{w:.0f}|{cls}"] = st
                    P(f"  [{f}] MW R_3 {mwR:.1f} {rd:5s} w {w:3.0f} {cls:14s}: {st['nmov']:2d}/{st['n']:2d} move, {st['median']:+.3f} [{st['lo']:+.3f}, {st['hi']:+.3f}] {st['label']}")
RES["dwarfs"] = DW

def jkey(d):
    if isinstance(d, dict): return {("|".join(map(str, k)) if isinstance(k, tuple) else str(k)): jkey(v) for k, v in d.items()}
    if isinstance(d, (list, tuple)): return [jkey(v) for v in d]
    if isinstance(d, (np.bool_,)): return bool(d)
    if isinstance(d, (np.integer,)): return int(d)
    if isinstance(d, (np.floating,)): return float(d)
    return d
RES["cells"] = jkey({f: {k: {kk: vv for kk, vv in v.items()} for k, v in CELLRES[f].items()} for f in FOOTS})
RES["seconds"] = time.time() - T0
json.dump(jkey(RES), open(os.path.join(HERE, "fcg2.json"), "w"), indent=0, default=float)
P(f"\ndone {RES['seconds']:.0f} s"); open(os.path.join(HERE, "fcg2.out"), "w").write("\n".join(L) + "\n")
