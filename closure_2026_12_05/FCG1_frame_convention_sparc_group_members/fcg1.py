"""FCG1 (FROZEN_CRITERIA.md 0516837f30): the PROPOSED frame convention's readings against the 45 SPARC group members on the
record's exact G10a grader (PD1's sparc(), verbatim copy pd1_lib.py), plus the direct data test with its twins and power.
Run: caffeinate -i nice -n 17 python3 -B fcg1.py  -> fcg1.out / fcg1.json
POST HOC, information only. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, csv, json, math, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); sys.dont_write_bytecode = True
import numpy as np
import pd1_lib as L1

ROOT = L1.REPO
G, MS, KPC_M = L1.G, L1.MS, L1.KPC
KMS = 1e3
VSTAR = {"canonical": 668.5, "alt": 807.9}                       # FORM6 FORM_B_SIX_RULES.md:40
FOOTS = L1.FOOTS
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
P("FCG1 run. POST HOC, information only. Adopts nothing; changes no row or gate word; the frame convention stays PROPOSED.")

# ------------------------------------------------------------------ the exact grader, per galaxy (PD1 sparc() inner loop, verbatim arithmetic)
GALS = L1.GALS; PRE = L1.PRE; NAMES = [q["name"] for q in GALS]; IDX = {n: i for i, n in enumerate(NAMES)}
IU50 = int(np.argmin(abs(L1.Q8.UPS - 0.50)))
def gal_row(f, a0, tab, i, rcut=None, keepT=False, GOfac=None):
    """PD1's per-galaxy block; rcut (kpc): points with R > rcut graded Newtonian (g_N at the grid Upsilon, PD1's leftover kept);
    the exact-field term dropped there unless keepT. GOfac multiplies g_obs (planted twins). Returns (wr2, wr, ws, k, r[:, k])."""
    q = GALS[i]; Tf = PRE[f][i]
    R = q["R"]; Rm = q["Rm"]; VB2 = np.sign(q["Vgas"]) * q["Vgas"] ** 2 + 0.5 * q["Vdisk"] ** 2 + 0.7 * q["Vbul"] ** 2
    Mbs = max(float(np.max(np.clip(VB2 * R / L1.G_KPC, 0, None))), 1e3); rt, rms, left = L1.halo_of(tab, Mbs, True); g = q["GB"]
    gt = G * Mbs * MS / rt ** 2 if math.isfinite(rt) else 0.0; ph_t = (float(L1.glaw(gt, a0)) - gt) if math.isfinite(rt) else 0.0
    inside = (Rm < rt)[:, None]; gout = g + ph_t * (rt / Rm[:, None]) ** 2 if math.isfinite(rt) else g
    lterm = (np.array([G * L1.m_left(r_, left, rms) / r_ ** 2 for r_ in Rm])[:, None] if left > 0 else 0.0)
    ge = np.where(inside, L1.glaw(g, a0), gout) + lterm
    Tuse = Tf
    if rcut is not None:
        mv = (R > rcut)[:, None]
        ge = np.where(mv, g + lterm, ge)
        if not keepT: Tuse = np.where(mv, 0.0, Tf)
    lgp = np.log10(np.maximum(ge, 1e-300)) + Tuse; GO = q["GO"] * (GOfac if GOfac is not None else 1.0)
    OK, W = q["OK"], q["W"]; r = np.where(OK, np.log10(GO)[:, None] - lgp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
    wr2 = (Wm * r * r).sum(0); wr = (Wm * r).sum(0); ws = Wm.sum(0); k = int(np.argmin(wr2 / np.maximum(ws, 1e-300)))
    return (float(wr2[k]), float(wr[k]), float(ws[k]), k, r[:, k], lgp)
MASSIVE = [i for i, q in enumerate(GALS) if q["meta"]["Vflat"] >= 250.0]
def pooled(rows, idx):
    wr2 = sum(rows[i][0] for i in idx); wr = sum(rows[i][1] for i in idx); ws = sum(rows[i][2] for i in idx); return math.sqrt(wr2 / ws), wr / ws
def grade(rows, base):
    a = pooled(rows, range(len(rows))); m = pooled(rows, MASSIVE)
    ok = a[0] <= base["all"]["rms"] + 0.010 and abs(a[1]) <= 0.05 and m[0] <= base["massive"]["rms"] + 0.010 and abs(m[1]) <= 0.05
    return dict(rms=a[0], mean=a[1], mrms=m[0], mmean=m[1], word="PASSES" if ok else "FAILS")

# ------------------------------------------------------------------ R_3 from RGK1's grid (HSG2's method), KA-R
NPZ = np.load(os.path.join(ROOT, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz"), allow_pickle=True)
LMG = NPZ["LMG"]; ZG = NPZ["ZG"]; IV = list(NPZ["variants"]).index("c"); IZ = int(np.argmin(abs(ZG)))
R3TAB = {f: np.log10(NPZ["R3_kpc"][list(NPZ["foots"]).index(f), IV, :, IZ]) for f in FOOTS}
FIT = {f: np.polyfit(LMG, R3TAB[f], 1) for f in FOOTS}
def R3(f, lM):
    if LMG[0] <= lM <= LMG[-1]: return float(10 ** np.interp(lM, LMG, R3TAB[f]))
    return float(10 ** np.polyval(FIT[f], lM))
def Vlaw(f, Mb): return (G * Mb * MS * L1.A0[f]) ** 0.25 / KMS
KA = {}
mw = {f: R3(f, 10.825) for f in FOOTS}; h200 = {f: R3(f, math.log10((200 * KMS) ** 4 / (G * L1.A0[f]) / MS)) for f in FOOTS}
KA["KA-R"] = all(abs(mw[f] / r - 1) <= 0.005 for f, r in (("canonical", 99.49), ("alt", 99.45))) and all(abs(h200[f] / r - 1) <= 0.01 for f, r in (("canonical", 123.9), ("alt", 116.2)))
P(f"KA-R: MW R_3 {mw['canonical']:.2f} / {mw['alt']:.2f} kpc (99.49 / 99.45, 0.5 %); host at 200 km/s {h200['canonical']:.1f} / {h200['alt']:.1f} (123.9 / 116.2, 1 %) -> {'PASS' if KA['KA-R'] else 'FAIL'}")

# ------------------------------------------------------------------ the base and KA-0
TAB = {}; BASE = {}; ROWS0 = {}
for f in FOOTS:
    B = L1.footing_bg(f); a0 = L1.A0[f]; TAB[f] = L1.share_table(B, a0, 0.0)
    BASE[f] = L1.sparc(f, a0, TAB[f], trunc=False); s = L1.sparc(f, a0, TAB[f])
    ROWS0[f] = [gal_row(f, a0, TAB[f], i) for i in range(len(GALS))]
    g0 = grade(ROWS0[f], BASE[f])
    d0 = max(abs(g0["rms"] - s["all"]["rms"]), abs(g0["mean"] - s["all"]["mean"]), abs(g0["mrms"] - s["massive"]["rms"]), abs(g0["mmean"] - s["massive"]["mean"]))
    KA[f"KA-0 {f}"] = d0 <= 1e-12
    P(f"KA-0 [{f}] empty moving set: rms {g0['rms']:.5f} mean {g0['mean']:+.5f} massive {g0['mrms']:.5f}; max |diff| vs PD1 sparc() {d0:.1e} (line 1e-12) -> {'PASS' if d0 <= 1e-12 else 'FAIL'}; "
      f"line {BASE[f]['all']['rms'] + 0.010:.5f}, massive line {BASE[f]['massive']['rms'] + 0.010:.5f}; word {g0['word']}")
if not all(KA.values()):
    P("A KNOWN ANSWER FAILED: nothing graded."); open(os.path.join(HERE, "fcg1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1)

# ------------------------------------------------------------------ members, hosts, geometry
def read_tsv(path):
    rows = []; hdr = None; skip = 0
    for line in open(path, encoding="utf-8", errors="replace"):
        if line.startswith("#") or not line.strip(): continue
        tok = [t.strip() for t in line.rstrip("\n").split("\t")]
        if hdr is None: hdr = tok; skip = 2; continue
        if skip: skip -= 1; continue
        rows.append(dict(zip(hdr, tok)))
    return rows
CD = os.path.join(ROOT, "campaign_fresh_gravity/CFG393_group_catalogue_rar")
kt3 = {r["PGC"].strip(): r for r in read_tsv(os.path.join(CD, "data/kt2017_table3.tsv"))}
kt2 = {r["PGC1"].strip(): r for r in read_tsv(os.path.join(CD, "data/kt2017_table2.tsv"))}
MATCH = list(csv.DictReader(open(os.path.join(CD, "cfg393_match_table.csv"))))
def angsep(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(math.radians, (ra1, de1, ra2, de2))
    c = math.sin(d1) * math.sin(d2) + math.cos(d1) * math.cos(d2) * math.cos(r1 - r2); return math.acos(max(-1, min(1, c)))
fl = lambda s: float(s) if (s is not None and s.strip() not in ("", "nan")) else float("nan")
MEM = [r for r in MATCH if r["flag"] == "OK" and r["catalogue"] == "KT2017" and r["pgc"] != r["group_pgc1"]]
NONMEM = [r["sparc_name"] for r in MATCH if r["flag"] == "OK" and r["pgc"] == r["group_pgc1"]]
P(f"\nMembers (KT2017, flag OK, not the group's brightest): {len(MEM)}; non-members (flag OK, own group's brightest, either catalogue): {len(NONMEM)}")
GEO = []; MISSING = []
for r in MEM:
    nm = r["sparc_name"]; s3 = kt3.get(r["pgc"]); c3 = kt3.get(r["group_pgc1"]); g2 = kt2.get(r["group_pgc1"])
    if not (s3 and c3 and g2 and nm in IDX): MISSING.append(nm); continue
    meta = GALS[IDX[nm]]["meta"]; Dg = fl(g2["Dist"]); Dg = Dg if Dg == Dg else meta["D"]
    Mb = (0.5 * meta["L36"] + 1.33 * meta["MHI"]) * 1e9; Vf = meta["Vflat"] if meta["Vflat"] > 0 else float(np.max(GALS[IDX[nm]]["Vobs"]))
    pos = {"HP1": (fl(c3["RAJ2000"]), fl(c3["DEJ2000"])), "HP2": (fl(g2["_RA.icrs"]), fl(g2["_DE.icrs"]))}
    Dm, eDm = fl(s3["Dist"]), fl(s3["e_Dist"])
    Dh = {"HP1": (fl(c3["Dist"]), fl(c3["e_Dist"])) if fl(c3["Dist"]) == fl(c3["Dist"]) else (fl(g2["Dist"]), fl(g2["e_Dist"])), "HP2": (fl(g2["Dist"]), fl(g2["e_Dist"]))}
    dist = {}
    for hp in ("HP1", "HP2"):
        dp = Dg * 1e3 * angsep(fl(s3["RAJ2000"]), fl(s3["DEJ2000"]), *pos[hp])
        Dh_, eDh_ = Dh[hp]
        if Dm == Dm and Dh_ == Dh_ and eDm == eDm and eDh_ == eDh_:
            sig = math.hypot(Dm * eDm / 100, Dh_ * eDh_ / 100) * 1e3; los = max(0.0, abs(Dm - Dh_) * 1e3 - 2 * sig); lb = math.hypot(dp, los)
        else: lb = dp
        dist[hp] = {"D1": dp, "D2": lb, "D3": 4 / math.pi * dp}
    MH = {"Ma": 0.6 * 10 ** fl(c3["logK"]), "Mb": 10 ** fl(g2["logMK"]) / 6.41, "Mc": 0.6 * 10 ** fl(g2["logK"])}
    sig = fl(g2["sigmaV"]); dv = abs(fl(s3["HRV"]) - fl(g2["HRV"]))
    GEO.append(dict(name=nm, i=IDX[nm], Mb=Mb, Vf=Vf, dist=dist, MH=MH, sigV=sig, dV=dv, Nm=g2["Nm"], Rlast=float(GALS[IDX[nm]]["R"][-1])))
P(f"  geometry for {len(GEO)}; missing from KT2017 tables or SPARC: {MISSING}")

HPS, DS, MSS, WS, TS = ("HP1", "HP2"), ("D1", "D2", "D3"), ("Ma", "Mb", "Mc"), ("W1", "W2", "W3", "W4", "W5"), ("T1", "T2")
READ = ("L-RGD", "L-A", "L-B", "L-PA", "L-PB", "L-ACT")
def member_cut(f, m, hp, dk, mk, wk, reading):
    """returns (status, rcut kpc or None): status in INSIDE/OUTSIDE/HOT/NOSPEED/NOMASS."""
    Mh = m["MH"][mk]
    if not (Mh > 0): return "NOMASS", None
    d = m["dist"][hp][dk]; hR3 = R3(f, math.log10(Mh)); Vh = Vlaw(f, Mh)
    w = {"W1": math.sqrt(3) * m["sigV"], "W2": 50.0, "W3": 300.0, "W4": Vh, "W5": math.sqrt(3) * m["dV"]}[wk]
    if not (d < hR3): return "OUTSIDE", None
    if not (w > 0): return "NOSPEED", None
    RA = 2 * G * m["Mb"] * MS / (w * KMS) ** 2 / KPC_M
    own3 = R3(f, math.log10(m["Mb"]))
    rJA = d * m["Vf"] / (math.sqrt(2) * Vh)
    rJB = d * KPC_M * (G * m["Mb"] * MS / (2 * (Vh * KMS) ** 2 * d * KPC_M)) ** (1 / 3) / KPC_M
    hot = Vh >= VSTAR[f]
    if reading == "L-RGD": cut = max(RA, own3)
    elif reading == "L-A": cut = None if own3 < rJA else RA
    elif reading == "L-B": cut = None if own3 < rJB else RA
    elif reading == "L-PA": cut = max(RA, min(own3, rJA))
    elif reading == "L-PB": cut = max(RA, min(own3, rJB))
    elif reading == "L-ACT": cut = RA
    if hot: return "HOT", (RA if reading else None)                       # H1 untouched in cell words; H2 = L-ACT (printed)
    return "INSIDE", cut

RES = dict(criteria="0516837f30", KA=KA, base={f: dict(all=BASE[f]["all"], massive=BASE[f]["massive"]) for f in FOOTS}, cells={}, words={}, members={})
CACHE = {}
def moved_rows(f, cuts, keepT):
    rows = list(ROWS0[f]); a0 = L1.A0[f]
    for i, rc in cuts.items():
        key = (f, i, round(rc, 9), keepT)
        if key not in CACHE: CACHE[key] = gal_row(f, a0, TAB[f], i, rcut=rc, keepT=keepT)
        rows[i] = CACHE[key]
    return rows

P("\n=== G10a on the exact grader, per reading, per footing (cells: HP x D x M x W x T = 180) ===")
for f in FOOTS:
    RES["cells"][f] = {}; RES["words"][f] = {}
    # member table at the primary cell
    P(f"\n[{f}] members at HP1 / D1 / Mb / W1 (d, host R_3, host V, own R_3, r_J(A), r_J(B), R_A, R_last; INSIDE?):")
    RES["members"][f] = []
    for m in GEO:
        Mh = m["MH"]["Mb"]; d = m["dist"]["HP1"]["D1"]; hR3 = R3(f, math.log10(Mh)); Vh = Vlaw(f, Mh); own3 = R3(f, math.log10(m["Mb"]))
        rJA = d * m["Vf"] / (math.sqrt(2) * Vh); rJB = d * KPC_M * (G * m["Mb"] * MS / (2 * (Vh * KMS) ** 2 * d * KPC_M)) ** (1 / 3) / KPC_M
        w = math.sqrt(3) * m["sigV"]; RA = 2 * G * m["Mb"] * MS / (w * KMS) ** 2 / KPC_M if w > 0 else float("nan")
        rec = dict(name=m["name"], logMb=math.log10(m["Mb"]), d=d, d2=m["dist"]["HP1"]["D2"], d_HP2=m["dist"]["HP2"]["D1"], hR3=hR3, Vh=Vh, own3=own3, rJA=rJA, rJB=rJB, RA=RA, Rlast=m["Rlast"], inside=d < hR3)
        RES["members"][f].append(rec)
        P(f"  {m['name']:12s} logMb {rec['logMb']:5.2f} d {d:6.1f} (3D-LB {rec['d2']:7.1f}, HP2 {rec['d_HP2']:6.1f}) hostR3 {hR3:6.1f} Vh {Vh:5.0f} ownR3 {own3:6.1f} rJA {rJA:6.1f} rJB {rJB:5.1f} R_A {RA:7.2f} R_last {m['Rlast']:5.1f} {'INSIDE' if rec['inside'] else 'outside'}")
    for rd in READ:
        cells = {}
        for hp, dk, mk, wk, tk in itertools.product(HPS, DS, MSS, WS, TS):
            cuts = {}; hot = []; nospeed = 0
            for m in GEO:
                st, rc = member_cut(f, m, hp, dk, mk, wk, rd)
                if st == "INSIDE" and rc is not None and rc < m["Rlast"]: cuts[m["i"]] = rc
                elif st == "HOT": hot.append(m["name"])
                elif st == "NOSPEED": nospeed += 1
            g_ = grade(moved_rows(f, cuts, tk == "T2"), BASE[f])
            g_.update(nmov=len(cuts), moved=sorted(NAMES[i] for i in cuts), hot=hot, nospeed=nospeed)
            cells[(hp, dk, mk, wk, tk)] = g_
        RES["cells"][f][rd] = {"|".join(k): v for k, v in cells.items()}
        wds = [v["word"] for v in cells.values()]
        nf = sum(w == "FAILS" for w in wds)
        word = "PASSES" if nf == 0 else ("FAILS" if nf == len(wds) else "FRAGILE")
        flips = []
        for ax, vals in enumerate((HPS, DS, MSS, WS, TS)):
            fl_ = False
            for k, v in cells.items():
                for alt in vals:
                    k2 = list(k); k2[ax] = alt; k2 = tuple(k2)
                    if cells[k2]["word"] != v["word"]: fl_ = True; break
                if fl_: break
            if fl_: flips.append(("HP", "D", "M", "W", "T")[ax])
        rmss = [v["rms"] for v in cells.values()]; nmv = [v["nmov"] for v in cells.values()]
        prim = cells[("HP1", "D1", "Mb", "W1", "T1")]
        RES["words"][f][rd] = dict(word=word, n_fail=nf, n_cells=len(wds), flips=flips, rms_min=min(rmss), rms_max=max(rmss), nmov_min=min(nmv), nmov_max=max(nmv), primary=prim,
                                   hot_any=sorted({h for v in cells.values() for h in v["hot"]}))
        P(f"\n[{f}] {rd}: {word} ({nf}/{len(wds)} cells fail; flips on {flips if flips else 'none'}); movers {min(nmv)}-{max(nmv)}; rms {min(rmss):.4f}-{max(rmss):.4f} (line {BASE[f]['all']['rms'] + 0.010:.4f}); "
          f"hot-host members in any cell: {RES['words'][f][rd]['hot_any'] or 'none'}")
        P(f"    primary cell HP1 D1 Mb W1 T1: {prim['nmov']} move, rms {prim['rms']:.4f} mean {prim['mean']:+.4f} massive {prim['mrms']:.4f} ({prim['mmean']:+.4f}) -> {prim['word']}; moved {prim['moved']}")
        for ax, vals in ((2, MSS), (3, WS), (1, DS), (0, HPS), (4, TS)):
            parts = []
            for v_ in vals:
                sub = [c for k, c in cells.items() if k[ax] == v_]
                parts.append(f"{v_}: {sum(c['word'] == 'FAILS' for c in sub)}/{len(sub)} fail, movers {min(c['nmov'] for c in sub)}-{max(c['nmov'] for c in sub)}, rms {min(c['rms'] for c in sub):.4f}-{max(c['rms'] for c in sub):.4f}")
            P("    by " + ("HP", "D", "M", "W", "T")[ax] + ": " + "; ".join(parts))

# K reading: information, members excluded
P("\n=== Reading K (KFR2's text): satellites NOT GRADED; word kept, marked as resting on an ungraded case. Information: G10a without the members ===")
for f in FOOTS:
    keep = [i for i in range(len(GALS)) if NAMES[i] not in {m["name"] for m in GEO}]
    a = pooled(ROWS0[f], keep); P(f"  [{f}] G10a rms without the {len(GEO)} members: {a[0]:.4f} mean {a[1]:+.4f} (all: {grade(ROWS0[f], BASE[f])['rms']:.4f})")

# RECOMMENDATION rule
P("\n=== Words and the RECOMMENDATION by the frozen rule ===")
RES["recommendation"] = {"K": "COMPATIBLE (by construction; rests on a case the text leaves ungraded)"}
P("  K: canonical PASSES (NOT GRADED) / alt PASSES (NOT GRADED) -> COMPATIBLE (by construction; rests on a case the text leaves ungraded)")
for rd in READ:
    wc, wa = RES["words"]["canonical"][rd], RES["words"]["alt"][rd]
    if wc["word"] == "FAILS" and wa["word"] == "FAILS": rec = "NOT COMPATIBLE WITH G10a AS GRADED"
    elif wc["n_fail"] == 0 and wa["n_fail"] == 0: rec = "COMPATIBLE"
    else: rec = "FRAGILE"
    RES["recommendation"][rd] = rec
    P(f"  {rd}: canonical {wc['word']} ({wc['n_fail']}/180, flips {wc['flips']}) / alt {wa['word']} ({wa['n_fail']}/180, flips {wa['flips']}) -> {rec}")

# ------------------------------------------------------------------ the direct data test
P("\n=== Direct data test (no convention): members vs acceleration-matched non-members, exact G10a grader ===")
SB = {n: GALS[IDX[n]]["meta"]["SBdisk"] for n in NAMES}
def stat_s(row, i):
    q = GALS[i]; r = row[4]; sel = q["OK"][:, IU50] & (q["GB"][:, IU50] < 10 ** -10.5)
    if not sel.any(): return float("nan")
    W = q["W"][sel]; return float(np.sum(W * r[sel]) / np.sum(W))
def xacc(i):
    q = GALS[i]; ok = q["OK"][:, IU50]; return float(np.median(np.log10(q["GB"][ok, IU50])))
MEMN = [m["name"] for m in GEO]
def Dstat(sv, memn, nonn, key, rng=None, nb=0):
    xm = np.array([key(n) for n in memn]); sm = np.array([sv[n] for n in memn])
    xn = np.array([key(n) for n in nonn]); sn = np.array([sv[n] for n in nonn])
    okm = np.isfinite(sm) & np.isfinite(xm); okn = np.isfinite(sn) & np.isfinite(xn); xm, sm, xn, sn = xm[okm], sm[okm], xn[okn], sn[okn]
    def one(xm_, sm_, xn_, sn_):
        d = np.abs(xm_[:, None] - xn_[None, :]); nn = np.argsort(d, axis=1)[:, :10]; return float(np.mean(sm_ - sn_[nn].mean(1)))
    D = one(xm, sm, xn, sn)
    if not nb: return D, None, int(okm.sum()), int(okn.sum())
    bs = np.empty(nb)
    for b in range(nb):
        im = rng.integers(0, len(xm), len(xm)); jn = rng.integers(0, len(xn), len(xn)); bs[b] = one(xm[im], sm[im], xn[jn], sn[jn])
    return D, dict(sd=float(bs.std()), lo=float(np.percentile(bs, 2.5)), hi=float(np.percentile(bs, 97.5))), int(okm.sum()), int(okn.sum())
KEYX = {}
for n in NAMES: KEYX[n] = xacc(IDX[n])
keyA = lambda n: KEYX[n]; keyS = lambda n: math.log10(SB[n]) if SB[n] > 0 else float("nan")
NONN = [n for n in NONMEM if n in IDX]
RES["datatest"] = {}
for f in FOOTS:
    sv = {n: stat_s(ROWS0[f][IDX[n]], IDX[n]) for n in NAMES}
    out = {}
    for lab, key in (("acceleration (primary)", keyA), ("log SBdisk (secondary)", keyS)):
        D, bs, nm_, nn_ = Dstat(sv, MEMN, NONN, key, np.random.default_rng(20261205), 2000)
        word = "NO DIFFERENCE FOUND" if bs["lo"] <= 0 <= bs["hi"] else ("MEMBERS DIFFER (LOW)" if bs["hi"] < 0 else "MEMBERS DIFFER (HIGH)")
        out[lab] = dict(D=D, **bs, n_mem=nm_, n_non=nn_, word=word)
        P(f"  [{f}] match in {lab}: D = {D:+.4f} dex, sd {bs['sd']:.4f}, 95 % [{bs['lo']:+.4f}, {bs['hi']:+.4f}] ({nm_} members, {nn_} non-members with low-g points) -> {word}")
    # TW-D planted removal (all members, beyond R_A at W1 with Mb; all points if sigma missing)
    def planted(cutmap):
        sv2 = dict(sv); a0 = L1.A0[f]
        for i, rc in cutmap.items():
            r0 = ROWS0[f][i]; k = r0[3]; lgp_law = r0[5][:, k]
            mvrow = gal_row(f, a0, TAB[f], i, rcut=rc); lgp_mv = mvrow[5][:, k]
            fac = 10 ** (lgp_mv - lgp_law); row = gal_row(f, a0, TAB[f], i, GOfac=fac); sv2[NAMES[i]] = stat_s(row, i)
        return sv2
    cutD = {}
    for m in GEO:
        w = math.sqrt(3) * m["sigV"]; cutD[m["i"]] = 2 * G * m["Mb"] * MS / (w * KMS) ** 2 / KPC_M if w > 0 else 0.0
    svD = planted(cutD); Dd, bsd, _, _ = Dstat(svD, MEMN, NONN, keyA, np.random.default_rng(20261205), 2000)
    twd = bsd["hi"] < 0
    P(f"  [{f}] TW-D planted removal on all {len(cutD)} members beyond R_A (W1): D = {Dd:+.4f}, 95 % [{bsd['lo']:+.4f}, {bsd['hi']:+.4f}] -> {'PASS (detected)' if twd else 'FAIL (not detected)'}")
    # TW-S label shuffle
    rng = np.random.default_rng(777); pool = [n for n in MEMN + NONN]; Ds = []; nex = 0
    for s_ in range(200):
        perm = rng.permutation(len(pool)); mm = [pool[j] for j in perm[:len(MEMN)]]; nn = [pool[j] for j in perm[len(MEMN):]]
        D_, b_, _, _ = Dstat(sv, mm, nn, keyA, np.random.default_rng(1000 + s_), 300); Ds.append(D_); nex += not (b_["lo"] <= 0 <= b_["hi"])
    sdr = out["acceleration (primary)"]["sd"]; tws = abs(np.mean(Ds)) <= 0.25 * sdr and nex / 200 <= 0.10
    P(f"  [{f}] TW-S 200 label shuffles: mean D {np.mean(Ds):+.4f} (line |.| <= {0.25 * sdr:.4f}), sd {np.std(Ds):.4f}; interval excludes 0 in {nex}/200 (line <= 20) -> {'PASS' if tws else 'FAIL'}")
    out.update(TW_D=dict(D=Dd, **bsd, pass_=bool(twd)), TW_S=dict(mean=float(np.mean(Ds)), sd=float(np.std(Ds)), n_excl=nex, pass_=bool(tws)))
    if not (twd and tws): out["word"] = "NOT DECIDED (TWIN FAILED)"
    else: out["word"] = out["acceleration (primary)"]["word"]
    # power per reading at the primary cell
    out["power"] = {}
    real = out["acceleration (primary)"]
    for rd in READ:
        cuts = {}
        for m in GEO:
            st, rc = member_cut(f, m, "HP1", "D1", "Mb", "W1", rd)
            if st == "INSIDE" and rc is not None and rc < m["Rlast"]: cuts[m["i"]] = rc
        if cuts:
            Dp, _, _, _ = Dstat(planted(cuts), MEMN, NONN, keyA)
        else: Dp = real["D"]
        sep = not (real["lo"] <= Dp <= real["hi"])
        out["power"][rd] = dict(nmov=len(cuts), D_pred=Dp, word="DATA DISFAVOUR THE READING'S PREDICTION" if sep else "NOT SEPARATED")
        P(f"  [{f}] power {rd}: {len(cuts)} movers at the primary cell -> predicted D {Dp:+.4f} (real {real['D']:+.4f} [{real['lo']:+.4f}, {real['hi']:+.4f}]) -> {out['power'][rd]['word']}")
    P(f"  [{f}] data-test word: {out['word']}")
    RES["datatest"][f] = out

json.dump(RES, open(os.path.join(HERE, "fcg1.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o))
P("\nkappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.")
open(os.path.join(HERE, "fcg1.out"), "w").write("\n".join(OUT) + "\n")
