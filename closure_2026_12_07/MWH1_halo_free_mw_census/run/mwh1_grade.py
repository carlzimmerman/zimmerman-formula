#!/usr/bin/env python3
"""MWH1 grade (MWH1_CRITERIA.md, committed alone: local 7f1de02be1 / origin 90c978ef7c): controls C0-C3, K3, KE, K6, MUTATE;
corner words (G12 band headline, point beside; direct a0 per corner); census and footing words; sensitivities; Lean files.
  python3 -B mwh1_grade.py   -> run/mwh1_grade.json, run/mwh1_grade.out, ../MWH1.lean, ../MWH1_MUTATE.lean
kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing."""
import contextlib, hashlib, io, json, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); ROOT = os.path.abspath(os.path.join(LANE, "..", ".."))
sys.path.insert(0, HERE)
import mwh1_shapes as SH   # noqa: E402
C = SH.M
MWC1 = SH.MWC1; MWS1 = C.MWS1
FOOTS = ("canonical", "alt"); GAP = -9.0
IN = json.load(open(os.path.join(HERE, "mwh1_inputs.json"))); CEN = IN["census"]; CORN = IN["corners"]; MT = IN["mutate_tag"]
LOG, CHK = [], []


def P(*a):
    s = " ".join(str(x) for x in a); print(s); LOG.append(s)


def J(*p):
    return json.load(open(os.path.join(*p)))


def check(ok, msg):
    CHK.append(dict(ok=bool(ok), msg=msg)); P(f"  [{'PASS' if ok else 'FAIL'}] {msg}")


def rows(t, base=HERE):
    return J(base, "out", t, "rows.json")


def tab(t):
    return J(HERE, f"tab_{t}.json")


def word(g):
    if g["mwb1_excluded"]:
        return "FAILS"
    d = g["delta"]
    if abs(d - GAP) < 1.0:
        return "ON THE KNIFE EDGE"
    return "PASSES" if d >= -8.0 else "FAILS"


P("MWH1 grade. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.")
P("== controls")
missing = [t for t in CEN if not os.path.exists(os.path.join(HERE, "out", t, "rows.json"))]
check(not missing, f"every tag graded ({len(CEN)} tags; missing {missing})")
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()
check(sha(os.path.join(HERE, "tab_mcm.json")) == sha(os.path.join(MWC1, "tab_mcm.json")), "C0 tab_mcm.json byte-identical to MWC1's")
# C1 flips
MWCG = J(MWC1, "mwc1_grade.json")
ok1 = True; flips = {}
for shape, f, lo, hi in (("mcm", "canonical", "4.15", "4.20"), ("mcm", "alt", "3.65", "3.70"), ("lian", "canonical", "4.60", "4.65"), ("lian", "alt", "4.00", "4.05")):
    pts = []
    for m in (lo, hi):
        t = f"P_{shape}_{m}"
        d_new, d_old = rows(t)["G12"][f]["delta"], rows(t, MWC1)["G12"][f]["delta"]
        ok1 &= abs(d_new - d_old) <= 1e-9 * max(1, abs(d_old)); pts.append((CEN[t]["M"], d_new))
    (m1, d1), (m2, d2) = pts
    x = m1 + (GAP - d1) * (m2 - m1) / (d2 - d1)
    ref = MWCG["flips"][f"{shape}|{f}"]["crossings"][0]
    ok1 &= abs(x - ref) < 1e6; flips[f"{shape}|{f}"] = x
    P(f"  C1 {shape:4s} {f:9s}: Delta {d1:+.4f} at {m1 / 1e10:.2f}, {d2:+.4f} at {m2 / 1e10:.2f} -> flip {x / 1e10:.4f}e10 (MWC1 {ref / 1e10:.4f}e10)")
check(ok1, "C1 MWC1's four flips reproduced (Delta to 1e-9, crossings to 1e6 Msun)")
ok2 = True
for t in ("R_McK_L_Val", "R_Lian_L_Lia"):
    for f in FOOTS:
        a, b = rows(t)["G12"][f], rows(t, MWC1)["G12"][f]
        ok2 &= abs(a["delta"] - b["delta"]) <= 1e-9 * max(1, abs(b["delta"])) and a["word"] == b["word"]
    P(f"  C2 {t}: Delta " + " / ".join(f"{rows(t)['G12'][f]['delta']:+.4f}" for f in FOOTS) + " (MWC1 " + " / ".join(f"{rows(t, MWC1)['G12'][f]['delta']:+.4f}" for f in FOOTS) + ")")
check(ok2, "C2 MWC1 rows R_McK_L_Val, R_Lian_L_Lia reproduced (Delta 1e-9, words equal)")
mine = [l for l in open(os.path.join(HERE, "out", "N3", "rows.out")).read().splitlines() if l.startswith("FTG1(iii)")]
theirs = [l for l in open(os.path.join(MWS1, "N3", "rows.out")).read().splitlines() if l.startswith("FTG1(iii)")]
check(mine == theirs and len(mine) == 2, "C3 N3 FTG1(iii) lines byte-identical to MWS1 N3 (FTG2's N3 direct-a0 line): " + (mine[0][:90] if mine else "none"))

# K3 (MWC1's formula)
SRC = os.path.join(ROOT, "campaign_fresh_gravity", "CFG532_mw_gaia_rotation_curves", "cfg532_mw_curves.py")
src = open(SRC).read(); head = src.split("\n# ------------------------------------------------------------------ controls\n")[0]
head = head.replace("CR, CV, CE = parse_compilation(REVIEW_TEX)", "CR, CV, CE = np.array([10.0, 20.0]), np.array([220.0, 200.0]), np.array([5.0, 5.0])")
N5 = {"__file__": SRC}
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(head, "cfg532_head", "exec"), N5)
GR = N5["GR"]; rst = N5["ns"]["ns"]["rho_stars_only"]; rmcm = N5["rho_mcm"]; R0 = N5["ns"]["R0"]
mg = lambda f: float(2 * np.sum(2 * math.pi * f(GR.RR, GR.ZZ) * GR.VOL))
zc = np.linspace(0.0, 1.1, 2201); Rc = np.full_like(zc, R0)
S11 = lambda f: float(2 * np.trapz(f(Rc, zc), zc) / 1e6)
gas11 = S11(lambda R, z: rmcm(R, z) - rst(R, z)); MGM = mg(rst)
k3 = {}
for t, c in CEN.items():
    if c["spec"]["kind"] != "comp":
        continue
    f = C.make_comp(c["spec"]["disc"], c["spec"]["Sigma0"], c["spec"]["Mb"])
    s1 = tab(t)["settings"]["s_list"][2]
    want = s1 * MGM / mg(f) * S11(f) + gas11; mcmv = s1 * S11(rst) + gas11
    got = tab(t)["predictions"]["canonical"]["RMv"]["B1_s1"]["P3"]["Sigma11_baryon_Msun_pc2"]
    k3[t] = dict(got=got, want=want, mcmillan_shape=mcmv, match=abs(got / want - 1) < 1e-4, distinct=abs(want / mcmv - 1) > 0.01)
k3rows = [t for t in k3 if t != MT]
nd = [t for t in k3rows if not k3[t]["distinct"]]
check(all(k3[t]["match"] for t in k3rows), f"K3 every composite tab's Sigma11(R0) equals its own density ({len(k3rows)} tags); within 1 % of McMillan's shape (named): {nd}")
m = k3[MT]
P(f"  K3 {MT}: tab {m['got']:.4f}, composite expects {m['want']:.4f}, McMillan shape {m['mcmillan_shape']:.4f}")
check(not m["match"], f"MUTATE ({MT}, hook skipped) caught by K3: DETECTED")
check(IN["KE"], "KE E-shape numeric disc mass = analytic (1e-5)")
check(all(rows(t)["K6"] for t in CEN if t != MT), "K6 (MWS1's census check) in every run")
CTRL = all(c["ok"] for c in CHK)
P(f"controls: {'ALL PASS' if CTRL else 'FAILURE'} ({sum(c['ok'] for c in CHK)}/{len(CHK)})")

# ---------------------------------------------------------------- words
A0 = J(LANE, "..", "FTG2_footing_retally", "ftg2.json")["si"]["a0"]
LA = {f: math.log10(A0[f]) for f in FOOTS}
P("== corners (G12 band headline; point word beside; direct a0 FTG1(iii) canonical scan, alt scan beside)")
RES = {}
for t in CORN:
    c = CEN[t]; r = rows(t); q = rows("Q" + t)
    RES[t] = dict(M=c["M"], err=c["err"], shape=c["shape"], bulge=c["bulge"], g12={}, direct={})
    for f in FOOTS:
        g, gq = r["G12"][f], q["G12"][f]
        w, wq = word(g), word(gq)
        RES[t]["g12"][f] = dict(word=w, delta=g["delta"], excl=g["mwb1_excluded"], s_F=g["s_F"], point_word=wq, point_delta=gq["delta"], point_excl=gq["mwb1_excluded"])
        P(f"  {t} ({c['shape']}, {c['bulge']}) M {c['M'] / 1e10:.3f} +- {c['err'] / 1e10:.3f}e10 [{f:9s}] G12 Delta {g['delta']:+.2f}"
          + (f" MWB1 EXCLUDED {g['mwb1_excluded']}" if g["mwb1_excluded"] else "") + f" (s_F {g['s_F']:.3f}) -> {w}; point {gq['delta']:+.2f} -> {wq}")
    for f in FOOTS:
        d = r["FTG1"][f]; L, s = d["comb_L"], d["comb_s"]
        zc_, za_ = (L - LA["canonical"]) / s, (L - LA["alt"]) / s
        RES[t]["direct"][f] = dict(L=L, s=s, a0=10 ** L, z_can=zc_, z_alt=za_, nearer="canonical" if abs(zc_) < abs(za_) else "alt",
                                   kappa=d["kappa"], kappa_err=d["kappa_err"], kdr4_L=d["kdr4_L"], kdr4_s=d["kdr4_s"])
        P(f"  {t} direct a0 [{f:9s} scan] KDR4 {d['kdr4_L']:+.4f} +- {d['kdr4_s']:.4f}; with CFG493 {L:+.4f} +- {s:.4f} (a0 {10 ** L:.3e}); "
          f"z vs canonical {zc_:+.2f}, vs alt {za_:+.2f} -> {RES[t]['direct'][f]['nearer']} nearer; kappa_{f} {d['kappa']:.3f} +- {d['kappa_err']:.3f}")
CW = {}
for f in FOOTS:
    ws = {RES[t]["g12"][f]["word"] for t in CORN}
    CW[f] = f"G12 ON THE HALO-FREE CENSUS {ws.pop()}" if len(ws) == 1 else "BRACKETS THE FLIP (" + ", ".join(f"{t} {RES[t]['g12'][f]['word']}" for t in CORN) + ")"
    P(f"CENSUS G12 [{f}]: {CW[f]}")
nr = {RES[t]["direct"]["canonical"]["nearer"] for t in CORN}
DW = f"{nr.pop().upper()} NEARER AT EVERY CORNER" if len(nr) == 1 else "SPLIT (" + ", ".join(f"{t} {RES[t]['direct']['canonical']['nearer']}" for t in CORN) + ")"
P(f"CENSUS DIRECT a0 (canonical scan, FTG2 convention): {DW}")
if any(w.startswith("BRACKETS") for w in CW.values()):
    FW = "BRACKETS THE FLIP"
else:
    FW = None
    for f, o in (("canonical", "alt"), ("alt", "canonical")):
        if CW[f].endswith("PASSES") and CW[o].endswith("FAILS") and DW.startswith(f.upper() + " NEARER"):
            FW = f"SETTLES: {f}"
    if FW is None:
        FW = "DOES NOT DISCRIMINATE"
if not CTRL:
    FW = "NOT EVALUABLE (controls failed)"
P(f"FOOTING WORD: {FW}")
P("== sensitivities (G12 only, no word)")
SENS = {}
for t in ("S1", "S2", "S3"):
    c = CEN[t]; r = rows(t)
    SENS[t] = {f: dict(delta=r["G12"][f]["delta"], word=word(r["G12"][f]), excl=r["G12"][f]["mwb1_excluded"]) for f in FOOTS}
    SENS[t].update(M=c["M"], err=c["err"], shape=c["shape"], Sigma=c["Sigma"])
    P(f"  {t} ({c['shape']}, Valenti, Sigma {c['Sigma']:.2f}) M {c['M'] / 1e10:.3f} +- {c['err'] / 1e10:.3f}: " + "; ".join(f"{f} {SENS[t][f]['delta']:+.2f} {SENS[t][f]['word']}" for f in FOOTS))

json.dump(dict(controls=CHK, controls_pass=CTRL, flips=flips, k3=k3, corners=RES, census_g12=CW, census_direct=DW, footing_word=FW, sens=SENS, LA=LA),
          open(os.path.join(HERE, "mwh1_grade.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "mwh1_grade.out"), "w").write("\n".join(LOG) + "\n")

# ---------------------------------------------------------------- Lean
W = {"PASSES": "W.passes", "FAILS": "W.fails", "ON THE KNIFE EDGE": "W.knife"}
def I(x): return int(round(100 * x))
L = ["-- MWH1: corner words from printed Delta x 100 (and MWB1 exclusion flags), census and footing words. decide only.",
     "inductive W | passes | fails | knife deriving DecidableEq, Repr",
     "def word (excl : Bool) (d : Int) : W := if excl then W.fails else if -1000 < d && d < -800 then W.knife else if d >= -800 then W.passes else W.fails",
     "def allSame : List W -> Bool | [] => true | (x :: xs) => xs.all (· == x)"]
for t in CORN:
    for f in FOOTS:
        g = RES[t]["g12"][f]
        L.append(f"theorem {t}_{f} : word {str(bool(g['excl'])).lower()} ({I(g['delta'])}) = {W[g['word']]} := by decide")
for f in FOOTS:
    lst = ", ".join(f"word {str(bool(RES[t]['g12'][f]['excl'])).lower()} ({I(RES[t]['g12'][f]['delta'])})" for t in CORN)
    same = not CW[f].startswith("BRACKETS")
    L.append(f"theorem census_{f} : allSame [{lst}] = {str(same).lower()} := by decide")
# direct a0: |z| x 100 comparisons
for t in CORN:
    d = RES[t]["direct"]["canonical"]
    rel = "<" if d["nearer"] == "canonical" else ">"
    L.append(f"theorem direct_{t} : ({abs(I(d['z_can']))} : Int) {rel} {abs(I(d['z_alt']))} := by decide")
L.append(f"theorem controls : {str(CTRL).lower()} = true := by decide")
open(os.path.join(LANE, "MWH1.lean"), "w").write("\n".join(L) + "\n")
h1 = RES[CORN[0]]["g12"]["canonical"]
LM = L[:4] + [f"-- MUTATE: claims corner {CORN[0]} canonical PASSES",
              f"theorem mutate : word {str(bool(h1['excl'])).lower()} ({I(h1['delta'])}) = W.passes := by decide"]
open(os.path.join(LANE, "MWH1_MUTATE.lean"), "w").write("\n".join(LM) + "\n")
P(f"Lean files written: {len(L) - 4} theorems; MUTATE claims {CORN[0]} canonical PASSES")
