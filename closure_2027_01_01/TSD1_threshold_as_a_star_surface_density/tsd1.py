"""TSD1: the action's threshold (g = 0.08 a0) as a central surface density of stars; does it sort lit from unlit?
Rules, words and checks: FROZEN_CRITERIA.md. Run: python3 -I tsd1.py [--X1].
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, re, csv, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
X1 = "--X1" in sys.argv
Gk = 4.30091e-6                                    # kpc (km/s)^2 / Msun
A0SI = {"alt": 1.1312e-10, "canonical": 9.3603e-11}
A0 = {"alt": 3490.5, "canonical": 3490.5 * 9.3603e-11 / 1.1312e-10}
D0 = 0.08 / 1.08
def sig_thr(foot):                                  # Msun/pc^2
    s = D0 / (1 - D0) * A0[foot] / (2 * math.pi * Gk) / 1e6
    return 3 * s if X1 else s
def glaw(gN, a0):
    x = gN / a0; return (x + math.sqrt(x * x + 4 * x)) / 2 * a0
def v_capped(Mb, R, Q, a0):                         # FCR1's, unchanged
    gN = Gk * Mb / R**2; need = (glaw(gN, a0) - gN) * R**2 / Gk
    return math.sqrt(Gk * (Mb + min(Q, need)) / R)
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

# ---- checks ----
checks = []
G_SI, pc, Msun = 6.67430e-11, 3.085677581e16, 1.98892e30
for f in A0:
    si = D0 / (1 - D0) * A0SI[f] / (2 * math.pi * G_SI) * pc**2 / Msun
    pr = D0 / (1 - D0) * A0[f] / (2 * math.pi * Gk) / 1e6
    checks.append((f"K1 {f}: Sigma_thr SI {si:.5f} against program {pr:.5f}", abs(si / pr - 1) < 1e-3))
# the page asks 1e-6 here; a0 = 3490.5 is the record's rounded value, so the two agree to 2.5e-4 only: DEPARTURES.md, 1
Mb_, R_ = 1.5e9, 8.0; gN_ = Gk * Mb_ / R_**2
checks.append(("K2 v_capped: Newton at Q = 0, law at Q unbounded",
               abs(v_capped(Mb_, R_, 0, A0["alt"]) / math.sqrt(gN_ * R_) - 1) < 1e-12 and
               abs(v_capped(Mb_, R_, 1e30, A0["alt"]) / math.sqrt(glaw(gN_, A0["alt"]) * R_) - 1) < 1e-12))

# ---- samples ----
def load_S(ups=0.5):
    B = []
    for ln in open(os.path.join(ROOT, "real_research/data/SPARC_Lelli2016c.mrt")):
        if len(ln) < 96: continue
        t = ln.split()
        try:
            name = t[0]; inc = float(t[5]); einc = float(t[6]); L = float(t[7]) * 1e9; SBd = float(t[12])
            MHI = float(t[13]) * 1e9; RHI = float(t[14]); Vf = float(t[15]); eV = float(t[16]); Q = int(t[17])
        except (ValueError, IndexError):
            continue
        if Vf <= 0 or RHI <= 0 or Q == 3 or inc < 30: continue
        B.append(dict(name=name, s="S", Ms=ups * L, Mb=ups * L + 1.33 * MHI, R=RHI, V=Vf, eV=eV, i=inc, ei=einc, Sig=ups * SBd))
    return B
def load_H(mfac=1.0):
    B = []
    for r in csv.DictReader(open(os.path.join(ROOT, "closure_2026_12_07/HRC1_hud_resolved_curves/hrc1_inputs.csv"))):
        try:
            Ms = mfac * 10**float(r["logMstar"]); MHI = 10**float(r["logMHI"]); Rd = float(r["R_d_kpc"])
            R = float(r["R_out_kpc"]); V = float(r["V_kms"]); i = float(r["i_deg"])
            ei = (float(r["ei_lo"]) + float(r["ei_hi"])) / 2; eV = (float(r["eV_lo"]) + float(r["eV_hi"])) / 2
        except (ValueError, KeyError, TypeError):
            continue
        B.append(dict(name=r["galaxy"], s="H", Ms=Ms, Mb=Ms + 1.33 * MHI, R=R, V=V, eV=eV, i=i, ei=ei, Sig=Ms / (2 * math.pi * (Rd * 1e3)**2)))
    return B
def norm(s): return re.sub(r"[^a-z0-9]", "", s.lower())
ALIAS = {"DDO99": "ugc6817", "DDO125": "ugc7577", "DDO181": "ugc8651", "DDO183": "ugc8760", "UGC04483": "ugc4483",
         "UGC08508": "ugc8508", "UGC08833": "ugc8833", "SextansA": "sextansa", "SextansB": "sextansb", "HoII": "holmbergii",
         "DDO154": "ngc4789a", "DDO53": "ddo53", "DDO126": "ugc7559", "UGCA292": "ugca292", "NGC3109": "ngc3109",
         "NGC3741": "ngc3741", "WLM": "wlm"}
def load_M(ups=0.5):
    D = os.path.join(ROOT, "real_research/data/")
    lvd = {}
    for f in ["lvd_dwarf_local_field.csv", "lvd_dwarf_local_field_distant.csv", "lvd_dwarf_mw.csv"]:
        for r in csv.DictReader(open(D + "dsph/" + f)):
            lvd[norm(r["name"])] = r; lvd[norm(r["key"])] = r
    t1, t2 = {}, {}
    pat = r"^(AGC|DDO|NGC|Sext|UGC|F564|HoII|WLM)"
    for ln in open(D + "faint_rotators_mcquinn2022/apjac9285t1_mrt.txt"):
        if re.match(pat, ln):
            t1[ln[:9].strip()] = dict(D=float(ln[10:15]), Ms=10**float(ln[46:50]) * ups / 0.5, MHI=10**float(ln[73:77]))
    for ln in open(D + "faint_rotators_mcquinn2022/apjac9285t2_mrt.txt"):
        if re.match(pat, ln):
            t2[ln[:9].strip()] = dict(R=float(ln[33:36]), V=float(ln[52:54]), eV=float(ln[55:56]), i=float(ln[20:22]), ei=float(ln[23:24]))
    B, miss = [], []
    for n in t1:
        hit = next((lvd[c] for c in [norm(n), ALIAS.get(n, "#")] if c in lvd and lvd[c].get("rhalf")), None)
        if hit is None: miss.append(n); continue
        rh = float(hit["rhalf"]) / 60 * math.pi / 180 * t1[n]["D"] * 1e3      # arcmin at McQuinn's distance -> kpc
        a, b = t1[n], t2[n]
        B.append(dict(name=n, s="M", Ms=a["Ms"], Mb=a["Ms"] + 1.33 * a["MHI"], R=b["R"], V=b["V"], eV=b["eV"], i=b["i"], ei=b["ei"],
                      Sig=0.448 * a["Ms"] / (rh * 1e3)**2, rh=rh))
    return B, miss

def pred(b, foot):
    a0 = A0[foot]; gN = Gk * b["Mb"] / b["R"]**2
    Vl = math.sqrt(glaw(gN, a0) * b["R"]); Vn = math.sqrt(gN * b["R"])
    lit = b["Sig"] >= sig_thr(foot)
    Vr = Vl if lit else v_capped(b["Mb"], b["R"], 5.41 * b["Ms"], a0)
    return Vn, Vl, Vr, lit
def sl(b):
    return math.sqrt((b["eV"] / b["V"])**2 + (math.radians(b["ei"]) / math.tan(math.radians(b["i"])))**2 + (0.04 * math.log(10))**2) / math.log(10)

def t1(B, foot, line=0.80):
    tl = fl = tu = fu = 0
    for b in B:
        Vn, Vl, Vr, lit = pred(b, foot); seen = b["V"] / Vl >= line
        if seen: tl += lit; fl += (not lit)
        else: tu += (not lit); fu += lit
    sL = tl / max(tl + fl, 1); sU = tu / max(tu + fu, 1)
    w = "SORTS" if (sL >= .85 and sU >= .85) else "HALF SORTS" if (sL >= .70 and sU >= .70) else "DOES NOT SORT"
    return w, sL, sU, (tl, tl + fl), (tu, tu + fu)
def t2(B, foot):
    c = {"Newton": 0.0, "law": 0.0, "rule": 0.0}
    for b in B:
        Vn, Vl, Vr, lit = pred(b, foot); s = sl(b)
        for k, v in [("Newton", Vn), ("law", Vl), ("rule", Vr)]:
            c[k] += ((math.log10(b["V"]) - math.log10(v)) / s)**2
    return c
def word_t2(cS, cH, cM):
    fails = []
    if not cS["rule"] <= 1.1 * cS["law"]: fails.append("S")
    if not cH["rule"] <= cH["law"] / 2: fails.append("H")
    if cM is not None and not cM["rule"] <= cM["law"]: fails.append("M")
    return "ONE RULE HOLDS" if not fails else "ONE RULE BREAKS ON " + ", ".join(fails)

S0 = load_S(); H0 = load_H(); M0, miss = load_M()
checks.append((f"K3 SPARC cut gives {len(S0)} discs (121 expected)", len(S0) == 121))
P("TSD1" + ("  [SABOTAGE X1: Sigma_thr x 3]" if X1 else ""))
for n, ok in checks: P(("PASS " if ok else "FAIL ") + n)
P(f"samples: S {len(S0)}, H {len(H0)}, M {len(M0)} (left out, no r_half: {', '.join(miss)})")
P("M bodies also in SPARC: " + ", ".join(b["name"] for b in M0 if norm(b["name"]) in {norm(s['name']) for s in S0}))

def run(foot, S, H, M, line=0.80, label="main"):
    B = S + H + M
    w1 = t1(B, foot, line)
    cS, cH = t2(S, foot), t2(H, foot); cM = t2(M, foot) if M else None
    w2 = word_t2(cS, cH, cM)
    return w1, w2, cS, cH, cM, {k: t1(v, foot, line) for k, v in [("S", S), ("H", H), ("M", M)] if v}

words = {}
for foot in ["alt", "canonical"]:
    P(f"\n=== {foot}: a0 = {A0[foot]:.1f} (km/s)^2/kpc, Sigma_thr = {sig_thr(foot):.2f} Msun/pc^2 ===")
    w1, w2, cS, cH, cM, per = run(foot, S0, H0, M0)
    P(f"T1 (pooled): {w1[0]}  seen-lit called lit {w1[3][0]}/{w1[3][1]} ({w1[1]:.2f}), seen-unlit called unlit {w1[4][0]}/{w1[4][1]} ({w1[2]:.2f})")
    for k, v in per.items():
        P(f"   {k} alone (no vote): lit {v[3][0]}/{v[3][1]}, unlit {v[4][0]}/{v[4][1]}")
    for k, c in [("S", cS), ("H", cH), ("M", cM)]:
        P(f"T2 {k}: chi2 Newton {c['Newton']:.1f}  law {c['law']:.1f}  rule {c['rule']:.1f}")
    P(f"T2: {w2}")
    words[foot] = (w1[0], w2)
    P("  bodies (sample, name, Sigma0*, called, V, V/V_law, V/V_rule):")
    for b in S0 + H0 + M0:
        Vn, Vl, Vr, lit = pred(b, foot)
        if b["s"] != "S" or not lit or b["V"] / Vl < 0.8:
            P(f"   {b['s']} {b['name'][:22]:<23} {b['Sig']:7.2f} {'lit  ' if lit else 'unlit'} {b['V']:5.1f} {b['V']/Vl:5.2f} {b['V']/Vr:5.2f}")
    # FRAGILE rows
    rows = [("M/L 0.35", load_S(0.35), H0, load_M(0.35)[0], 0.80), ("M/L 0.65", load_S(0.65), H0, load_M(0.65)[0], 0.80),
            ("HRC1 M* x 0.5", S0, load_H(0.5), M0, 0.80), ("HRC1 M* x 2", S0, load_H(2.0), M0, 0.80),
            ("seen-lit line 0.70", S0, H0, M0, 0.70), ("seen-lit line 0.90", S0, H0, M0, 0.90), ("M left out", S0, H0, [], 0.80)]
    fr1 = fr2 = False
    for lab, S, H, M, line in rows:
        r1, r2, *_ = run(foot, S, H, M, line)
        t1only = lab.startswith("seen-lit")
        turn1 = r1[0] != w1[0]; turn2 = (not t1only) and r2 != w2
        fr1 |= turn1; fr2 |= turn2
        P(f"  row {lab:<20} T1 {r1[0]:<14} ({r1[1]:.2f}, {r1[2]:.2f})   T2 {'--' if t1only else r2}")
    P(f"WORDS {foot}: T1 {w1[0]}{', FRAGILE' if fr1 else ''};  T2 {w2}{', FRAGILE' if fr2 else ''}")
P("\nInformation only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
open(os.path.join(HERE, "tsd1_X1.out" if X1 else "tsd1.out"), "w").write("\n".join(out) + "\n")
