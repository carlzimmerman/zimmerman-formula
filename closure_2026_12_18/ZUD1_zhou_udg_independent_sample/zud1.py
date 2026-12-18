#!/usr/bin/env python3
"""ZUD1: does the gas-rich ultra-diffuse low of gate G10c repeat on the 112 HI-detected ultra-diffuse galaxies of
Zhou et al. 2026 (ApJ 1009, 5), which exclude the Leisman et al. 2017 sources the record's 105 come from?

    python3 -I -B zud1.py            -> zud1.out, zud1.json, zud1_table.csv
    python3 -I -B zud1.py --mutate   -> zud1_MUTATE.out, zud1_MUTATE.json   (nu -> 1; LCDM halo mass -> 0)

Criteria: FROZEN_CRITERIA.md (committed alone before any download); column map: AVAILABILITY.md (committed before
any residual).  LCU1's machinery (laws, LCDM halo recipes, graded statistic) is executed read-only and unedited up to
its main block; it in turn executes HIW1 up to its main block, which supplies the record's Leisman rows.
Adopts nothing.  kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Cold dark energy is a gravitating field
component, never a particle; LCDM's component is called LCDM's halo.
"""
import os, sys, json, math, csv, time, importlib.util
import numpy as np

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); CL = os.path.dirname(HERE); REPO = os.path.dirname(CL)
MUT = "--mutate" in sys.argv
TAG = "zud1_MUTATE" if MUT else "zud1"
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

# ------------------------------------------------------------------ LCU1 executed up to its main block (read-only)
LCU = os.path.join(REPO, "closure_2026_11_19", "LCU1_lcdm_on_hud_wall", "lcu1.py")
_src = open(LCU).read()
_cut = _src.index("# ================================================================== main")
_argv = sys.argv[:]; sys.argv = [LCU]
NS = {"__file__": LCU, "__name__": "lcu1_exec"}
exec(compile(_src[:_cut], LCU, "exec"), NS)
sys.argv = _argv
G, MSUN, KPC, A0, A0_MOND = (NS[k] for k in ("G", "MSUN", "KPC", "A0", "A0_MOND"))
HUD, HOBJ, SOBJ, ND = NS["HUD"], NS["HOBJ"], NS["SOBJ"], NS["ND"]
run_lcdm, run_law, xr = NS["run_lcdm"], NS["run_law"], NS["xr"]
if MUT:
    NS["gl"] = lambda x: np.asarray(x, float)          # nu -> 1 inside LCU1's law_logg as well
LN10 = math.log(10.0)
FOOTS = ("canonical", "alt")
COMBOS = [(r, p) for r in ("R1", "R2", "R3", "R4") for p in ("NFW", "DC14")]
LINE = -0.10

def gl(x):
    """the law in units of a0: g/a0 = nu(y) y, nu(y) = 1/2 + sqrt(1/4 + 1/y)."""
    x = np.asarray(x, float)
    return x if MUT else 0.5 * x + np.sqrt(0.25 * x * x + x)

def boot_median(vals, sds, nb=4000, seed=11):          # UDP1's, copied
    rng = np.random.default_rng(seed); vals = np.asarray(vals); sds = np.asarray(sds); n = len(vals); meds = np.empty(nb)
    for b in range(nb):
        ix = rng.integers(0, n, n); meds[b] = np.median(vals[ix] + rng.normal(0, 1, n) * sds[ix])
    q = np.percentile(meds, [2.5, 50, 97.5])
    return dict(median=float(np.median(vals)), ci95=[float(q[0]), float(q[2])], n=int(n))

# ------------------------------------------------------------------ the table
_sp = importlib.util.spec_from_file_location("zud1_table", os.path.join(HERE, "zud1_table.py"))
ZT = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(ZT)
ROWS = ZT.load()
UDG = [r for r in ROWS if r["kind"] == "UDG"]; LSB = [r for r in ROWS if r["kind"] == "LSB"]

# ------------------------------------------------------------------ K4 inputs: the record's Leisman table, the paper's Table 1
LEIS = []
_hdr = None
for l in open(os.path.join(REPO, "real_research", "data", "alfalfa_huds_leisman2017.tsv")):
    if l.startswith("#") or not l.strip(): continue
    p = [x.strip() for x in l.rstrip("\n").split("\t")]
    if _hdr is None: _hdr = {h: i for i, h in enumerate(p)}; continue
    if not p[_hdr["AGC"]].isdigit(): continue
    LEIS.append(dict(agc=p[_hdr["AGC"]], ra=float(p[_hdr["RAJ2000"]]), de=float(p[_hdr["DEJ2000"]])))
PREV = {}
_t1 = open(os.path.join(HERE, "raw", "iop", "apjae99dct1_mrt.txt")).read().split("\n")
for l in _t1[[i for i, x in enumerate(_t1) if x.startswith("-----")][-1] + 1:]:
    if l.strip(): PREV[l[:18].strip()] = l[19:26].strip()

def sep_arcmin(a, d, a2, d2):
    a, d, a2, d2 = map(math.radians, (a, d, a2, d2))
    c = math.sin(d) * math.sin(d2) + math.cos(d) * math.cos(d2) * math.cos(a - a2)
    return math.degrees(math.acos(max(-1.0, min(1.0, c)))) * 60.0

# ------------------------------------------------------------------ chains
QCLIP = 0.995
def sini_of(q, tilt):
    q = min(max(q, 0.0), QCLIP)
    if tilt == "b": return math.sqrt(1.0 - q * q)
    c2 = (q * q - 0.09) / (1.0 - 0.09)                 # I-c, q0 = 0.3
    return 1.0 if c2 <= 0 else math.sqrt(1.0 - c2)

def build(rows, width="a", tilt="a", gate=None, shift=0.0, mfac=1.0, H0=70.0):
    """objects in LCU1's format for one chain; returns (objects, skipped names)."""
    f = 70.0 / H0; objs = []; skip = []
    for r in rows:
        if width == "a": W, eW = r["W50"], r["e_W50"]
        else:
            if not r["W20"] or r["W20"] <= 0: skip.append((r["Name"], "no W20")); continue
            W, eW = r["W20"], r["e_W20"]
            if width == "c":
                if W <= 38.0: skip.append((r["Name"], "W20 <= 38")); continue
                Wc = math.sqrt(W * W - 38.0 ** 2); eW = eW * W / Wc; W = Wc
        if tilt == "a":
            si, s_i, inc = 0.866, 0.27, 60.0
        else:
            si = sini_of(r["ba"], tilt); inc = math.degrees(math.asin(si))
            if gate is not None and inc < gate: skip.append((r["Name"], f"i {inc:.0f} < {gate:.0f}")); continue
            s_i = abs(math.log10(sini_of(r["ba"] - 0.10, tilt) / sini_of(r["ba"] + 0.10, tilt)))
        V = W / (2.0 * si)
        Ms = 10 ** r["logMs"] * mfac * f * f; MHI = 10 ** r["logMHI"] * f * f; Mb = Ms + 1.33 * MHI
        R = 3.0 * r["Reff"] * f
        gN = G * Mb * MSUN / (R * KPC) ** 2
        go = (V * 1e3) ** 2 / (R * KPC) * 10 ** shift
        s = math.sqrt(((2 / LN10) * eW / W) ** 2 + s_i ** 2 + 0.10 ** 2)
        objs.append(dict(name=r["Name"], R=np.array([R]), gbar=np.array([gN]), gobs=np.array([go]), lMs=math.log10(Ms),
                         lMHI=math.log10(MHI), lMb=math.log10(Mb), rh=r["Reff"] * f, s=s, V=V, inc=inc, survey=r["survey"]))
    return objs, skip

def delta(o, law):
    gb = float(o["gbar"][0])
    if law == "N": gp = gb
    else:
        a0 = A0_MOND if law == "M" else A0[law]
        gp = float(gl(gb / a0)) * a0
    return math.log10(float(o["gobs"][0]) / gp)

def stat(objs, law):
    D = [delta(o, law) for o in objs]; s = [o["s"] for o in objs]
    b = boot_median(D, s)
    b["frac_low"] = float(np.mean([d + 2 * x < 0 for d, x in zip(D, s)]))
    b["frac_high"] = float(np.mean([d - 2 * x > 0 for d, x in zip(D, s)]))
    return b
def fmt(b): return f"{b['median']:+.3f} [{b['ci95'][0]:+.3f}, {b['ci95'][1]:+.3f}] (n {b['n']})"

CHAINS = {"P": dict(), "Z": dict(width="b", tilt="b"), "C1": dict(width="b"), "C2": dict(width="c"),
          "C3": dict(tilt="b", gate=30.0), "C4": dict(tilt="c", gate=30.0), "C5": dict(shift=0.05), "C6": dict(shift=0.228),
          "C7": dict(mfac=2.0), "C8": dict(mfac=0.5), "C9": dict(H0=67.0), "C10": dict(H0=74.0)}
LABEL = {"P": "W50, sin i 0.866 (the record's recipe)", "Z": "W20, cos i = b/a (the paper's)", "C1": "W20 as published",
         "C2": "W20 with 38 km/s removed", "C3": "per-galaxy b/a tilt, i >= 30", "C4": "b/a tilt with q0 0.3, i >= 30",
         "C5": "+0.05 (HIW1 central conversion)", "C6": "+0.228 (HIW1 most favourable corner)", "C7": "M* x 2", "C8": "M* x 0.5",
         "C9": "H0 67", "C10": "H0 74"}

def leisman_objs():
    """the record's Leisman rows under the identical chain P (HIW1's row list, UDP1's recipe)."""
    objs = []
    for h in HUD:
        V = h["W"] / (2 * 0.866); Ms = 0.77 * h["Lr"]; Mb = Ms + 1.33 * h["MHI"]; R = 3 * h["rh"]
        objs.append(dict(name=h["name"], R=np.array([R]), gbar=np.array([G * Mb * MSUN / (R * KPC) ** 2]),
                         gobs=np.array([(V * 1e3) ** 2 / (R * KPC)]), lMs=math.log10(Ms), lMHI=math.log10(h["MHI"]),
                         lMb=math.log10(Mb), rh=h["rh"], s=h["s"], V=V, inc=60.0, survey="ALFALFA"))
    return objs

# ================================================================== main
P(f"ZUD1 {'MUTATE (nu -> 1; LCDM halo mass -> 0)' if MUT else ''}  table rows {len(ROWS)}: ultra-diffuse {len(UDG)}, "
  f"low-surface-brightness {len(LSB)};  Leisman rows on record {len(HUD)}")
RES = {"table_sha256": ZT.RAW_SHA256, "mutate": MUT}

# ---------------- K4 independence (before anything is graded)
P("\n== K4 independence ==")
agc = {x["agc"] for x in LEIS}
drop = {}; LISTED = {}
for r in UDG + LSB:
    why = []
    if r["survey"] == "ALFALFA" and r["ID"] in agc: why.append("AGC number in Leisman's table")
    m = min(sep_arcmin(r["RAoc"], r["DEoc"], x["ra"], x["de"]) for x in LEIS)
    if m <= 1.0: why.append(f"position within {m:.2f} arcmin of a Leisman source")
    if why: drop[r["Name"]] = "; ".join(why)
    if r["Name"] in PREV: LISTED[r["Name"]] = PREV[r["Name"]]      # reported only (DEPARTURES D1)
nearest = sorted(min(sep_arcmin(r["RAoc"], r["DEoc"], x["ra"], x["de"]) for x in LEIS) for r in UDG)
P(f"Leisman sources on record {len(LEIS)}; the paper's Table 1 lists {len(PREV)} removed candidates "
  f"({sum(1 for v in PREV.values() if 'L17' in v)} from Leisman et al. 2017)")
P(f"matches with a Leisman source among the 160 rows (AGC number, or position within 1 arcmin): {len(drop)} {drop}")
P(f"nearest Leisman source to any ultra-diffuse row: {nearest[0]:.1f} arcmin (next {nearest[1]:.1f}, {nearest[2]:.1f})")
P(f"rows that the paper's own Table 1 lists as already studied, kept and flagged: {LISTED}")
UDG = [r for r in UDG if r["Name"] not in drop]; LSB = [r for r in LSB if r["Name"] not in drop]
K4 = True
P(f"K4 PASS: graded ultra-diffuse rows {len(UDG)} (dropped {112 - len(UDG)}), comparison rows {len(LSB)}")
RES["K4"] = dict(matches=drop, listed_in_table1=LISTED, n_udg=len(UDG), n_lsb=len(LSB), nearest_arcmin=nearest[:3], leisman_n=len(LEIS), table1_n=len(PREV))

# ---------------- chains on the ultra-diffuse rows
OBJ = {}; SKIP = {}
for c, kw in CHAINS.items():
    OBJ[c], SKIP[c] = build(UDG, **kw)
ST = {f: {c: stat(OBJ[c], f) for c in CHAINS} for f in FOOTS}
TW = {law: {c: stat(OBJ[c], law) for c in ("P", "Z")} for law in ("N", "M")}

if MUT:
    P("\n== MUTATE ==")
    base = json.load(open(os.path.join(HERE, "zud1.json")))
    ok = True
    for f in FOOTS:
        m0 = base["stats"][f]["P"]["median"]; m1 = ST[f]["P"]["median"]; u1 = ST[f]["P"]["ci95"][1]
        low0 = base["stats"][f]["P"]["ci95"][1] < LINE; low1 = u1 < LINE
        moved = abs(m1 - m0) > 0.10
        P(f"  [{f}] chain P class median {m0:+.4f} -> {m1:+.4f} (moved {m1 - m0:+.3f}); reading 'upper end below -0.10': "
          f"{low0} -> {low1}: {'bites' if moved and low0 != low1 else 'DOES NOT BITE'}")
        ok = ok and moved and (low0 != low1)
        dN = max(abs(delta(o, f) - delta(o, "N")) for o in OBJ["P"])
        P(f"        mutated law equals Newton on every row to {dN:.1e}")
        ok = ok and dN < 1e-12
    worst = 0.0
    lawN = np.array([delta(o, "N") for o in OBJ["P"]])
    for rel, prof in COMBOS:
        r, _, _ = run_lcdm(OBJ["P"], rel, prof, {}, 7, halo_off=True)
        d = float(np.max(np.abs(np.array(r["D"]) - lawN))); worst = max(worst, d)
        P(f"  LCDM {rel}+{prof:5s} halo mass 0: max |D_LCDM - D_Newton| = {d:.2e}")
    ok = ok and worst < 1e-12
    P(f"MUTATE {'PASS (the twin bites)' if ok else 'FAIL'}: worst LCDM-Newton difference {worst:.2e}")
    RES["mutate_pass"] = bool(ok); RES["stats"] = ST
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n"); sys.exit()

# ---------------- controls K1, K2, K3, K5
P("\n== Controls ==")
KA = {"K4": K4}
LOBJ = leisman_objs()
LS = {f: stat(LOBJ, f) for f in FOOTS}
KA["K1"] = abs(LS["canonical"]["median"] + 0.698) < 0.002
P(f"K1 chain P code on the record's {len(LOBJ)} Leisman rows: canonical {fmt(LS['canonical'])}, alt {fmt(LS['alt'])} "
  f"(UDP1 -0.698 / -0.735): {'PASS' if KA['K1'] else 'FAIL'}")
LJ = json.load(open(os.path.join(os.path.dirname(LCU), "lcu1.json")))
k2 = run_lcdm(HOBJ, "R1", "NFW", {}, 100)[0]["median"]; k2ref = LJ["table"]["HUD"]["LCDM R1+NFW"]["median"]
KA["K2"] = abs(k2 - k2ref) < 1e-9
P(f"K2 executed LCU1 machinery, R1+NFW on the 105: {k2:+.9f} vs lcu1.json {k2ref:+.9f}: {'PASS' if KA['K2'] else 'FAIL'}")
r3 = UDG[0]
V3 = r3["W50"] / (2 * 0.866) * 1e3; Mb3 = (10 ** r3["logMs"] + 1.33 * 10 ** r3["logMHI"]) * MSUN; R3 = 3 * r3["Reff"] * KPC
y3 = G * Mb3 / R3 ** 2 / A0["canonical"]; Vp2 = (0.5 * y3 + math.sqrt(0.25 * y3 * y3 + y3)) * A0["canonical"] * R3
h3 = 2 * math.log10(V3) - math.log10(Vp2); m3 = delta(OBJ["P"][0], "canonical")
KA["K3"] = abs(h3 - m3) < 1e-6 and OBJ["P"][0]["name"] == r3["Name"]
P(f"K3 by hand in SI, {r3['Name']}: {h3:+.7f} vs module {m3:+.7f}: {'PASS' if KA['K3'] else 'FAIL'}")
k5 = {}
for f in FOOTS:
    rng = np.random.default_rng(505); medL = []; medN = []; upN = []
    for it in range(200):
        oL = []; oN = []
        for o, r in zip(OBJ["P"], UDG):
            si = math.sqrt(1 - rng.random() ** 2)            # random orientation: cos i uniform
            R = float(o["R"][0]) * KPC; gb = float(o["gbar"][0])
            for lst, g in ((oL, float(gl(gb / A0[f])) * A0[f]), (oN, gb)):
                W = max(2 * math.sqrt(g * R) / 1e3 * si + rng.normal(0, r["e_W50"]), 1.0)
                lst.append(dict(o, gobs=np.array([(W / (2 * 0.866) * 1e3) ** 2 / R])))
        medL.append(float(np.median([delta(o, f) for o in oL]))); medN.append(float(np.median([delta(o, f) for o in oN])))
        if it < 20: upN.append(boot_median([delta(o, f) for o in oN], [o["s"] for o in oN], nb=1000, seed=it)["ci95"][1])
    k5[f] = dict(law_median=float(np.median(medL)), law_lo=float(np.percentile(medL, 2.5)), law_hi=float(np.percentile(medL, 97.5)),
                 newton_median=float(np.median(medN)), newton_upper_max=float(max(upN)))
    P(f"K5 [{f}] planted law, 200 skies: class median {k5[f]['law_median']:+.3f} [{k5[f]['law_lo']:+.3f}, {k5[f]['law_hi']:+.3f}]; "
      f"planted Newton {k5[f]['newton_median']:+.3f}, largest 95 % upper end in 20 skies {k5[f]['newton_upper_max']:+.3f}")
KA["K5"] = all(abs(k5[f]["law_median"]) < 0.10 and k5[f]["newton_median"] < LINE and k5[f]["newton_upper_max"] < LINE for f in FOOTS)
P(f"K5 {'PASS' if KA['K5'] else 'FAIL'}")
RES["controls"] = {k: bool(v) for k, v in KA.items()}; RES["K5"] = k5; RES["leisman_P"] = LS

# ---------------- the chains
P("\n== Class medians of the ultra-diffuse rows, dex in g, 95 % interval ==")
for c in CHAINS:
    P(f"  {c:3s} {LABEL[c]:40s} canonical {fmt(ST['canonical'][c])}   alt {fmt(ST['alt'][c])}"
      + (f"   not graded: {len(SKIP[c])}" if SKIP[c] else ""))
for c in ("P", "Z"):
    P(f"  {c} twins: Newton {fmt(TW['N'][c])}; MOND 1.2e-10 {fmt(TW['M'][c])}; rows LOW by 2 sigma (canonical) "
      f"{ST['canonical'][c]['frac_low']:.2f}, HIGH {ST['canonical'][c]['frac_high']:.2f}")
RES["stats"] = ST; RES["twins"] = TW; RES["not_graded"] = {c: SKIP[c] for c in CHAINS}

# ---------------- words
P("\n== Words ==")
WORD = {}
for f in FOOTS:
    U = {c: ST[f][c]["ci95"][1] for c in CHAINS}; Lo = {c: ST[f][c]["ci95"][0] for c in CHAINS}
    reach = [c for c in CHAINS if c not in ("P", "Z") and U[c] >= LINE]
    if ST[f]["P"]["n"] < 60 or not all(KA.values()): w = "NOT EVALUABLE"
    elif U["P"] < LINE and U["Z"] < LINE: w = "REPLICATES, ROBUST" if not reach else "REPLICATES, FRAGILE"
    elif Lo["P"] > LINE and Lo["Z"] > LINE: w = "DOES NOT REPLICATE"
    else: w = "NO VERDICT"
    WORD[f] = dict(word=w, corners_reaching=reach, U_P=U["P"], U_Z=U["Z"], L_P=Lo["P"], L_Z=Lo["Z"])
    P(f"  [{f}] {w}: U(P) {U['P']:+.3f}, U(Z) {U['Z']:+.3f}; L(P) {Lo['P']:+.3f}, L(Z) {Lo['Z']:+.3f}"
      + (f"; corners with the upper end at or above -0.10: {', '.join(reach)}" if reach else "; no corner reaches -0.10"))
lane = WORD["canonical"]["word"] if WORD["canonical"]["word"] == WORD["alt"]["word"] else "NO VERDICT"
P(f"LANE WORD: {lane}")
RES["words"] = WORD; RES["lane_word"] = lane

# ---------------- size against the Leisman rows, identical chain P
P("\n== Size: Zhou minus Leisman under the identical chain P ==")
SZ = {}
for f in FOOTS:
    rng = np.random.default_rng(21)
    dz = np.array([delta(o, f) for o in OBJ["P"]]); sz = np.array([o["s"] for o in OBJ["P"]])
    dl = np.array([delta(o, f) for o in LOBJ]); sl = np.array([o["s"] for o in LOBJ]); dd = []
    for _ in range(4000):
        i1 = rng.integers(0, len(dz), len(dz)); i2 = rng.integers(0, len(dl), len(dl))
        dd.append(np.median(dz[i1] + rng.normal(0, 1, len(dz)) * sz[i1]) - np.median(dl[i2] + rng.normal(0, 1, len(dl)) * sl[i2]))
    q = np.percentile(dd, [2.5, 97.5]); d0 = float(np.median(dz) - np.median(dl))
    SZ[f] = dict(diff=d0, ci95=[float(q[0]), float(q[1])], word="SAME SIZE" if q[0] <= 0 <= q[1] else ("SMALLER LOW" if d0 > 0 else "LARGER LOW"))
    P(f"  [{f}] Zhou {np.median(dz):+.3f}, Leisman {np.median(dl):+.3f}, difference {d0:+.3f} [{q[0]:+.3f}, {q[1]:+.3f}]: {SZ[f]['word']}")
RES["size"] = SZ

# ---------------- LCDM like for like, chains P and Z
P("\n== LCDM like for like (LCU1's eight combinations and graded statistic) ==")
def fm2(r): return f"median {r['median']:+.3f}  p_low {r['p_low']:.4g}  {r['word']}"
LC = {}
for c in ("P", "Z"):
    LC[c] = {}
    for law, nm in (("canonical", "form B canonical"), ("alt", "form B alt"), ("M", "MOND 1.2e-10"), ("N", "Newton")):
        r = run_law(OBJ[c], law, 11); LC[c][nm] = {k: r[k] for k in ("median", "p_low", "z", "word", "n")}
        P(f"  chain {c} {nm:18s} {fm2(r)}")
    for i, (rel, prof) in enumerate(COMBOS):
        r, dr, ref = run_lcdm(OBJ[c], rel, prof, {}, 100 + i); LC[c][f"LCDM {rel}+{prof}"] = {k: r[k] for k in ("median", "p_low", "z", "word", "n")}
        if (c, rel, prof) == ("P", "R1", "NFW"): DPRIM = r["D"]
        P(f"  chain {c} LCDM {rel}+{prof:5s}      {fm2(r)}")
    lw = [LC[c][f"LCDM {r}+{p}"]["word"] for r, p in COMBOS]
    LC[c]["class_word"] = lw[0] if len(set(lw)) == 1 else "NO VERDICT"
    med = [LC[c][f"LCDM {r}+{p}"]["median"] for r, p in COMBOS]
    P(f"  chain {c} LCDM class word: {LC[c]['class_word']} (medians {min(med):+.3f} to {max(med):+.3f})")
RES["lcdm"] = LC

# ---------------- reported, no word
P("\n== Reported, no word ==")
REP = {}
for c in ("P", "Z"):
    for sv in ("FASHI", "ALFALFA"):
        sub = [o for o in OBJ[c] if o["survey"] == sv]
        REP[f"{c}_{sv}"] = {f: stat(sub, f) for f in FOOTS}
        P(f"  chain {c} {sv:7s} rows: canonical {fmt(REP[f'{c}_{sv}']['canonical'])}   alt {fmt(REP[f'{c}_{sv}']['alt'])}")
for nm, kw in (("W50, b/a tilt, i >= 45", dict(tilt="b", gate=45.0)), ("W20, b/a tilt, i >= 45", dict(width="b", tilt="b", gate=45.0)),
               ("W50, b/a tilt, i >= 60", dict(tilt="b", gate=60.0))):
    ob, _ = build(UDG, **kw); REP[nm] = {f: stat(ob, f) for f in FOOTS}
    P(f"  {nm:24s}: canonical {fmt(REP[nm]['canonical'])}   alt {fmt(REP[nm]['alt'])}")
for nm, c in (("W50", "P"), ("W20", "C1")):
    for f in FOOTS:
        s0 = 0.866 * 10 ** (ST[f][c]["median"] / 2.0)
        REP[f"sini_zero_{nm}_{f}"] = s0
        P(f"  single tilt that brings the class median to zero, {nm} [{f}]: sin i = {s0:.3f} (i = {math.degrees(math.asin(min(s0, 1.0))):.0f} deg)")
ib = sorted(math.degrees(math.asin(sini_of(r["ba"], "b"))) for r in UDG)
P(f"  optical thin-disc tilts of the graded rows: median {ib[len(ib) // 2]:.0f} deg, 16-84 % {ib[int(0.16 * len(ib))]:.0f} to {ib[int(0.84 * len(ib))]:.0f}; "
  f"under 30 deg: {sum(1 for x in ib if x < 30)}; random orientation would give a median of 60")
REP["tilt_median_deg"] = ib[len(ib) // 2]; REP["tilt_under_30"] = sum(1 for x in ib if x < 30)
for c in ("P", "Z"):
    ob, _ = build(LSB, **CHAINS[c]); REP[f"LSB_{c}"] = {f: stat(ob, f) for f in FOOTS}
    P(f"  the paper's low-surface-brightness rows, chain {c}: canonical {fmt(REP[f'LSB_{c}']['canonical'])}   alt {fmt(REP[f'LSB_{c}']['alt'])}")
# CDT1-style matched SPARC control (canonical matching, as LCU1)
PAIRS = {}
for o in OBJ["P"]:
    m = [s["name"] for s in SOBJ.values() if abs(s["lMb"] - o["lMb"]) <= 0.3 and abs(math.log10(xr(s) / xr(o))) <= 0.15]
    if m: PAIRS[o["name"]] = m
SM = sorted(set(n for v in PAIRS.values() for n in v)); SOBJ_M = [SOBJ[n] for n in SM]
P(f"  matched SPARC control: {len(PAIRS)} of {len(OBJ['P'])} ultra-diffuse rows have a match; {len(SM)} SPARC galaxies")
MC = {}
if SOBJ_M:
    sl, _, _ = run_lcdm(SOBJ_M, "R1", "NFW", {}, 100)
    for nm, DZ, DS in (("form B canonical", {o["name"]: delta(o, "canonical") for o in OBJ["P"]}, dict(zip(SM, [NS["delta_law"](s, "canonical") for s in SOBJ_M]))),
                       ("form B alt", {o["name"]: delta(o, "alt") for o in OBJ["P"]}, dict(zip(SM, [NS["delta_law"](s, "alt") for s in SOBJ_M]))),
                       ("LCDM R1+NFW", dict(zip([o["name"] for o in OBJ["P"]], DPRIM)), dict(zip(SM, sl["D"])))):
        pr = [(DZ[hn], float(np.median([DS[s] for s in ss]))) for hn, ss in PAIRS.items()]
        MC[nm] = dict(zhou=float(np.median([p[0] for p in pr])), sparc=float(np.median([p[1] for p in pr])), pairs=len(pr))
        P(f"    {nm:18s} ultra-diffuse {MC[nm]['zhou']:+.3f}   matched SPARC {MC[nm]['sparc']:+.3f}   difference {MC[nm]['zhou'] - MC[nm]['sparc']:+.3f}")
REP["matched_sparc"] = MC
P(f"  ranges of the graded rows: log M_b {min(o['lMb'] for o in OBJ['P']):.2f} to {max(o['lMb'] for o in OBJ['P']):.2f} (median {np.median([o['lMb'] for o in OBJ['P']]):.2f}); "
  f"W50 median {np.median([r['W50'] for r in UDG]):.0f} km/s; Leisman rows log M_b median {np.median([o['lMb'] for o in LOBJ]):.2f}, W50 median {np.median([h['W'] for h in HUD]):.0f}")
RES["reported"] = REP

# ---------------- post hoc (DEPARTURES P1 to P5): added after the first run, no word
P("\n== Post hoc, added after the first run (no word) ==")
PH = {}
def boot_diff(A, B, f, seed=21, nb=4000):
    rng = np.random.default_rng(seed)
    da = np.array([delta(o, f) for o in A]); sa = np.array([o["s"] for o in A])
    db = np.array([delta(o, f) for o in B]); sb = np.array([o["s"] for o in B]); dd = []
    for _ in range(nb):
        i1 = rng.integers(0, len(da), len(da)); i2 = rng.integers(0, len(db), len(db))
        dd.append(np.median(da[i1] + rng.normal(0, 1, len(da)) * sa[i1]) - np.median(db[i2] + rng.normal(0, 1, len(db)) * sb[i2]))
    q = np.percentile(dd, [2.5, 97.5])
    return dict(diff=float(np.median(da) - np.median(db)), ci95=[float(q[0]), float(q[1])], n_a=len(A), n_b=len(B))
def fd(b): return f"{b['diff']:+.3f} [{b['ci95'][0]:+.3f}, {b['ci95'][1]:+.3f}]"
UL = [r for r in UDG if r["Name"] not in LISTED]
for c in ("P", "Z"):
    ob, _ = build(UL, **CHAINS[c]); PH[f"P1_{c}"] = {f: stat(ob, f) for f in FOOTS}
    P(f"  P1 chain {c} without the {len(UDG) - len(UL)} row(s) the paper's Table 1 lists: canonical {fmt(PH[f'P1_{c}']['canonical'])}   alt {fmt(PH[f'P1_{c}']['alt'])}")
ob, _ = build(UDG, tilt="b"); PH["P2"] = {f: stat(ob, f) for f in FOOTS}
P(f"  P2 W50 with the b/a tilt, every row: canonical {fmt(PH['P2']['canonical'])}   alt {fmt(PH['P2']['alt'])}")
for c in ("P", "Z"):
    lo, _ = build(LSB, **CHAINS[c]); PH[f"P3_{c}"] = {f: boot_diff(OBJ[c], lo, f) for f in FOOTS}
    P(f"  P3 ultra-diffuse minus the paper's low-surface-brightness rows, chain {c}: canonical {fd(PH[f'P3_{c}']['canonical'])}   alt {fd(PH[f'P3_{c}']['alt'])}")
fr = lambda rows: float(np.mean([r["ba"] > 0.7 for r in rows]))
lb = [h["ba"] for h in HUD if h["ba"] is not None]
PH["P4"] = dict(udg=fr(UDG), lsb=fr(LSB), leisman_sdss=float(np.mean([b > 0.7 for b in lb])), leisman_n=len(lb), thin_random=0.30)
P(f"  P4 share of rows with b/a > 0.7: ultra-diffuse {PH['P4']['udg']:.2f}, low-surface-brightness {PH['P4']['lsb']:.2f}; the record's Leisman rows "
  f"(SDSS b/a, n {len(lb)}) {PH['P4']['leisman_sdss']:.2f}; randomly oriented thin discs 0.30")
LZ = []
for h in HUD:
    if h["ba"] is None: continue
    W = h["W"] + 19.0; si = sini_of(h["ba"], "b"); V = W / (2 * si); Ms = 0.77 * h["Lr"]; Mb = Ms + 1.33 * h["MHI"]; R = 3 * h["rh"]
    s_i = abs(math.log10(sini_of(h["ba"] - 0.10, "b") / sini_of(h["ba"] + 0.10, "b")))
    LZ.append(dict(name=h["name"], R=np.array([R]), gbar=np.array([G * Mb * MSUN / (R * KPC) ** 2]), gobs=np.array([(V * 1e3) ** 2 / (R * KPC)]),
                   lMb=math.log10(Mb), s=math.sqrt(((2 / LN10) * h["eW"] / W) ** 2 + s_i ** 2 + 0.10 ** 2)))
PH["P5"] = {f: stat(LZ, f) for f in FOOTS}; PH["P5_diff"] = {f: boot_diff(OBJ["Z"], LZ, f) for f in FOOTS}
P(f"  P5 the record's Leisman rows in the paper's convention (W20 := W50 + 19, cos i = SDSS b/a): canonical {fmt(PH['P5']['canonical'])}   alt {fmt(PH['P5']['alt'])}")
P(f"     Zhou chain Z minus that: canonical {fd(PH['P5_diff']['canonical'])}   alt {fd(PH['P5_diff']['alt'])}")
RES["post_hoc"] = PH

# ---------------- outputs
ZO = {o["name"]: o for o in OBJ["Z"]}
with open(os.path.join(HERE, "zud1_table.csv"), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["name", "type", "W50", "W20", "b/a", "i_thin_deg", "log_Mb", "R_out_kpc", "V_P", "D_P_canonical", "D_P_alt", "D_P_Newton",
                "V_Z", "D_Z_canonical", "D_Z_alt", "D_P_LCDM_R1NFW", "s_P"])
    for o, r, dl in zip(OBJ["P"], UDG, DPRIM):
        z = ZO.get(o["name"])
        w.writerow([o["name"], r["Type"], r["W50"], r["W20"], r["ba"], f"{math.degrees(math.asin(sini_of(r['ba'], 'b'))):.1f}", f"{o['lMb']:.3f}",
                    f"{float(o['R'][0]):.2f}", f"{o['V']:.2f}", f"{delta(o, 'canonical'):+.4f}", f"{delta(o, 'alt'):+.4f}", f"{delta(o, 'N'):+.4f}",
                    f"{z['V']:.2f}" if z else "", f"{delta(z, 'canonical'):+.4f}" if z else "", f"{delta(z, 'alt'):+.4f}" if z else "", f"{dl:+.4f}", f"{o['s']:.3f}"])
RES["runtime_s"] = time.time() - T0
json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
P(f"\nruntime {time.time() - T0:.0f} s.  Adopts nothing; no gate word moves.  kappa = 1/2 and 5.41 FITTED; footings never pooled.")
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
