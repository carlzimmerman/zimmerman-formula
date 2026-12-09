#!/usr/bin/env python3
"""
G10C_FIRST -- q = g_self(R)/g_ext(R) row by row for the 105 HUDs and SPARC, and the
self-gravity band-pass S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)] against the four words.

Reads only committed on-disk inputs.  The HUD loader and the SPARC chain are
G10C_KEY's (keydata.py) copied row for row into HISTKEY's histdata.py, which is
imported here unmodified; the committed per-row residuals are HIW1's
D_B_can_central / D_N_central for the 105 and UDP1/G10C_KEY's outer-three-radii
mean for SPARC.  Nothing is re-fitted; the baselines are reproduced first.

Conventions stated in the report and in numbers.json:
  * 105: R_out = 3 * rh, where rh is the Leisman+2017 g-band HALF-LIGHT radius
    (kpc).  The committed chain (UDP1 -> HIW1 -> G10C_KEY) uses exactly this
    number; the brief calls it "3 R_HI" but the 105 carry no measured R_HI on
    the record (HISTKEY section 2).  The k-scan below re-runs k = 1,2,3,5 rh.
  * 105: M_b = M_star + M_gas (MLR 0.77, 1.33 x 10^logMHI), point mass.
  * SPARC: the outer three tabulated radii of the committed chain,
    g_self = mean[(Vg|Vg| + 0.5 Vd^2 + 0.7 Vb^2)/R]; the R_disk variant is the
    tabulated radius nearest Rdisk.
  * g_ext = f_ext * a0 with f_ext = 0.015 (bracket 0.010-0.020), the record's
    field-galaxy value (EFR1 via EXTFIELD: "field galaxies are assigned
    0.01-0.02 a0").  Both samples are field galaxies on the record; the
    environment class of every row is written to q_table.csv so EFE_MATCH can
    replace this with a class-dependent value.

The covariant companion q_T = |d g_self/dR| / |d g_ext/dR| is computed from the
local tidal/curvature ratio: point-mass self-tidal 2 g_self/R, external
curvature g_ext/L_ext with L_ext = 4 Mpc/h = 5.479 Mpc, the Gaussian smoothing
length of the only external-field map on the record (Carrick+2015 2M++, the
same 4 Mpc/h used by HISTKEY).  No absolute potential enters either q.

a0 canonical 9.360324825027975e-11 m/s^2 ; alt 1.1312035414413022e-10 m/s^2.
Footings never pooled.  No network.  No gate word is changed.

Run:  python3 -B g10c_first.py            (main; writes numbers.json, q_table.csv, g10c_first.out)
      python3 -B g10c_first.py --mutate   (plants the brief's q_105 ~ 0.1; the word must flip; exit 1)
"""
import os, sys, math, csv, json, argparse
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
DATA = os.path.join(REPO, "real_research", "data")
sys.path.insert(0, os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE4", "HISTKEY"))
import histdata as K                              # noqa: E402  (committed loader, read only)

G, MSUN, KPC = K.G, K.MSUN, K.KPC
A0C, A0A = K.A0["canonical"], K.A0["alt"]
LN10 = math.log(10.0)
FEXT = 0.015                                      # g_ext / a0, bracket 0.010-0.020
FEXT_LO, FEXT_HI = 0.010, 0.020
LEXT_KPC = 4.0 / 0.73 * 1000.0                    # 4 Mpc/h in kpc = 5479.45
W3 = math.sqrt(0.0660 ** 2 - 0.0563 ** 2)         # 0.0344 dex, the G10a-quadrature line
LINE105 = -0.10                                   # FRZ1 row 47's line, log10(gobs/gpred)
CI = {"all": (-0.034, 0.031), "faint": (-0.235, 0.032), "gasrich": (-0.078, 0.084)}

OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

MUT = "--mutate" in sys.argv
if MUT:
    sys.argv = [a for a in sys.argv if a != "--mutate"]
SUF = "_MUTATE" if MUT else ""       # the mutant never overwrites the main deliverables

# ------------------------------------------------------------------ 0. rows
HIW = {r["name"]: r for r in csv.DictReader(open(os.path.join(
    REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team", "hiw1_table.csv")))}

# the extra columns the q error needs (e_gMAG, e_rh) are read from the same committed TSV
EG = {}
hdr = None
for ln in open(os.path.join(DATA, "alfalfa_huds_leisman2017.tsv"), encoding="utf-8", errors="replace"):
    if ln.startswith("#") or not ln.strip():
        continue
    p = [x.strip() for x in ln.rstrip("\n").split("\t")]
    if hdr is None:
        hdr = {h: i for i, h in enumerate(p)}; continue
    if not p[0].isdigit():
        continue
    EG["AGC " + p[hdr["AGC"]]] = (float(p[hdr["e_gMAG"]]), float(p[hdr["e_rh"]]))

H = []
for r in K.load_huds():
    t = HIW[r["name"]]
    dn, db = float(t["D_N_central"]), float(t["D_B_can_central"])
    nu = 10 ** (dn - db)
    y = 1.0 / ((nu - 0.5) ** 2 - 0.25)
    nu_a = float(K.nu(y * A0C / A0A))
    Mb = r["Mstar"] + r["Mgas"]
    g = G * Mb * MSUN / (r["Rout"] * KPC) ** 2
    eg, erh = EG[r["name"]]
    fs, fg = r["Mstar"] / Mb, r["Mgas"] / Mb
    sM = math.hypot(0.30, 0.4 * eg)               # MLR 0.3 dex + photometric 0.4 e_gMAG
    sMb = math.hypot(fs * sM, fg * 0.10)          # e_logMHI 0.05-0.2, 0.10 central
    sR = 2 * erh / (r["rh"] * LN10)               # q ~ R^-2
    H.append(dict(sample="HUD105", name=r["name"], D=db, Dalt=dn - math.log10(nu_a),
                  nu=nu, nualt=nu_a, y=y, R=r["Rout"], rh=r["rh"], Mb=Mb, gself=g,
                  rh_e=erh, fstar=fs, fgas=fg, sq=math.hypot(sMb, sR, 0.15)))

SPC = K.load_sparc_cat()
S = []
for r in K.load_sparc():
    d, s, nu, y = K.sparc_row_pred(r, A0C)
    da, s2, nu_a, y2 = K.sparc_row_pred(r, A0A)
    nm = r["name"]
    # g_bar at the tabulated radius nearest Rdisk (the "disk radius" variant)
    a = np.loadtxt(os.path.join(DATA, "sparc_data", nm + "_rotmod.dat"), comments="#")
    Rk, Vg, Vd, Vb = a[:, 0], a[:, 3] * 1e3, a[:, 4] * 1e3, a[:, 5] * 1e3
    gNv_full = np.maximum((Vg * np.abs(Vg) + 0.5 * Vd ** 2 + 0.7 * Vb ** 2) / (Rk * KPC), 1e-16)
    i = int(np.argmin(np.abs(Rk - SPC[nm]["Rdisk"])))
    S.append(dict(sample="SPARC", name=nm, D=d, Dalt=da, nu=nu, nualt=nu_a, y=y,
                  gself=float(np.mean(r["gNv"])), R=float(np.mean(r["R"])),
                  Rlast=float(r["R"][-1]), Rdisk=float(Rk[i]), y_disk=float(gNv_full[i] / A0C),
                  inc=r["inc"], SBd=r["SBd"], Dmpc=SPC[nm]["D"],
                  gas=math.log10(max(SPC[nm]["MHI"], 1e-6) / max(0.5 * SPC[nm]["L36"], 1e-6)) > 0,
                  sq=math.hypot(0.30, 0.15)))
SBQ = float(np.percentile([x["SBd"] for x in S], 25))
SBM = float(np.median([x["SBd"] for x in S]))
faint = [x for x in S if x["inc"] >= 60 and x["SBd"] <= SBQ]
gasr = [x for x in S if x["inc"] >= 60 and x["gas"]]
gf = [x for x in S if x["inc"] >= 60 and x["gas"] and x["SBd"] <= SBM]

# q at the stated convention
for x in H + S:
    x["q"] = x["y"] / FEXT
    x["qT"] = 2.0 * x["q"] * LEXT_KPC / x["R"]

if MUT:                                            # the planted pass: q_105 moved to the brief's band
    for x in H:
        x["q"] = x["q"] * 0.05                     # median 1.73 -> 0.087

# ------------------------------------------------------------------ 1. baselines
P("=" * 100)
P("G10C_FIRST -- the self-gravity band-pass on the 105 HUDs and SPARC")
P("=" * 100)
P()
P("0. BASELINES ON THE COMMITTED CHAINS (reproduced before any q is formed)")
P()
def med(rows, k="D"):
    return float(np.median([x[k] for x in rows]))
BASE = {}
for lab, rows in (("HUD 105", H), ("SPARC all", S), ("SPARC i>=60", [x for x in S if x["inc"] >= 60]),
                  ("SPARC faint q.", faint), ("SPARC gas-rich", gasr), ("SPARC gas-rich faint", gf)):
    BASE[lab] = dict(can=med(rows), alt=med(rows, "Dalt"), n=len(rows))
    P("   %-24s n %3d   canonical %+0.4f   alt %+0.4f" % (lab, len(rows), BASE[lab]["can"], BASE[lab]["alt"]))
P()
P("   record: 105 -0.647 / -0.686 ; SPARC all -0.003 ; faint -0.068 ; gas-rich +0.017 ; gas-rich faint -0.013")
P("   (the committed HIW1 table carries 4 decimals, so the 105 median reproduces the record's")
P("    -0.6466 to 3e-5, not 1e-9; the SPARC chain reproduces to 1e-12)")
assert abs(BASE["HUD 105"]["can"] + 0.6466) < 1e-3
assert abs(BASE["SPARC all"]["can"] + 0.0030976927193119876) < 1e-9
assert abs(BASE["SPARC faint q."]["can"] + 0.06845833370690045) < 1e-9

# ------------------------------------------------------------------ 2. q distributions
def auc(a, b):
    """P(a > b), ties 0.5 -- G10C_KEY's auc, copied."""
    a = np.asarray(a, float); b = np.asarray(b, float)
    gt = (a[:, None] > b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()
    return float(gt / (len(a) * len(b)))

def qsum(rows):
    v = np.array([x["q"] for x in rows])
    return dict(n=len(rows), med=float(np.median(v)),
                p5=float(np.percentile(v, 5)), p95=float(np.percentile(v, 95)),
                min=float(v.min()), max=float(v.max()))

P("1. q = g_self(R)/g_ext(R) AT THE STATED CONVENTION")
P("   105: R_out = 3 rh (g-band half-light; '3 R_HI' in the brief -- the 105 carry no R_HI).")
P("   SPARC: the outer three tabulated radii (the committed chain); g_self = mean g_bar there.")
P("   g_ext = %.3f a0 (bracket %.3f-%.3f), the record's field-galaxy value (EFR1)." % (FEXT, FEXT_LO, FEXT_HI))
P()
QE = {}
for lab, rows in (("HUD 105", H), ("SPARC all", S), ("SPARC faint q.", faint),
                  ("SPARC gas-rich", gasr), ("SPARC gas-rich faint", gf)):
    QE[lab] = qsum(rows)
    d = QE[lab]
    P("   %-24s n %3d   q 5%% %8.2f   median %8.2f   95%% %8.2f   [%.2f, %.1f]"
      % (lab, d["n"], d["p5"], d["med"], d["p95"], d["min"], d["max"]))
P()
P("   The brief's illustrative q for the 105 outer gas is 0.05-0.15.  At the record's radius")
P("   (3 rh) the computed median is 1.73; the brief's values are recovered at k = 10-18 rh, i.e.")
P("   at '3 R_HI' if R_HI = 3.4-6 rh (SPARC's RHI/Reff is 2.1-11, median 3.9).  The record carries")
P("   no R_HI for the 105; the committed chain uses 3 rh.  The q value, and with it the band-pass")
P("   verdict, is set by which radius the brief means -- section 5b quantifies the whole k range.")
P()
# AUC
AUC = {}
for lab, rows in (("SPARC all", S), ("SPARC faint q.", faint), ("SPARC gas-rich", gasr)):
    qh = [x["q"] for x in H]; qs = [x["q"] for x in rows]
    A_or = 1.0 - auc(qh, qs)                        # P(q_105 < q_SPARC): the direction the band-pass needs
    A_fold = max(A_or, 1 - A_or)
    AUC[lab] = dict(oriented=float(A_or), folded=float(A_fold))
    P("   AUC 'is a 105' from q vs %-20s oriented P(q105<qSPARC) %.3f   folded %.3f"
      % (lab, A_or, A_fold))
P()

# ------------------------------------------------------------------ 3. covariant q_T
P("2. THE COVARIANT COMPANION q_T = |d g_self/dR| / |d g_ext/dR|")
P("   self: point-mass tidal 2 g_self/R ; external: g_ext/L_ext with L_ext = 4 Mpc/h = %.0f kpc" % LEXT_KPC)
P("   (the 2M++ Gaussian smoothing length, the record's only external-field map; boundary")
P("   conditions: spherical self-gravity, external field uniform on the galaxy with coherence L_ext).")
P()
QT = {}
for lab, rows in (("HUD 105", H), ("SPARC all", S), ("SPARC faint q.", faint), ("SPARC gas-rich", gasr)):
    v = np.array([x["qT"] for x in rows])
    QT[lab] = dict(n=len(rows), med=float(np.median(v)), p5=float(np.percentile(v, 5)),
                   p95=float(np.percentile(v, 95)))
    P("   %-24s n %3d   q_T 5%% %9.0f   median %9.0f   95%% %9.0f"
      % (lab, len(rows), QT[lab]["p5"], QT[lab]["med"], QT[lab]["p95"]))
qht = [x["qT"] for x in H]
AUC["qT faint"] = dict(oriented=float(1.0 - auc(qht, [x["qT"] for x in faint])))
AUC["qT all"] = dict(oriented=float(1.0 - auc(qht, [x["qT"] for x in S])))
P("   AUC from q_T: vs faint %.3f ; vs all %.3f"
  % (AUC["qT faint"]["oriented"], AUC["qT all"]["oriented"]))
P()

# ------------------------------------------------------------------ 4. band-pass
def Sbp(q, q1, q2, n):
    q = np.asarray(q, float); qn = q ** n
    return qn / (q1 ** n + qn) * q2 ** n / (q2 ** n + qn)

def disp(q, nu, q1, q2, n):
    s = Sbp(q, q1, q2, n)
    return np.log10(nu / (1.0 + s * (nu - 1.0)))

def pred(rows, q1, q2, n, foot="canonical"):
    dk, nk = ("D", "nu") if foot == "canonical" else ("Dalt", "nualt")
    q = np.array([x["q"] for x in rows]); D = np.array([x[dk] for x in rows]); nu = np.array([x[nk] for x in rows])
    return D + disp(q, nu, q1, q2, n)

def scan(Hrows, Srows, faintrows, gasrows, foot="canonical", q1s=None, q2s=None, ns=None, ci=None):
    """vectorized grid scan; returns feasibility count, best-loss point, best 105 median under W3+CIs."""
    q1s = np.geomspace(0.02, 300, 80) if q1s is None else q1s
    q2s = np.geomspace(0.6, 3000, 80) if q2s is None else q2s
    ns = [1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48] if ns is None else ns
    ci = CI if ci is None else ci
    dk, nk = ("D", "nu") if foot == "canonical" else ("Dalt", "nualt")
    def arr(rows):
        return (np.array([x["q"] for x in rows], float), np.array([x[dk] for x in rows], float),
                np.array([x[nk] for x in rows], float))
    qh, Dh, nuh = arr(Hrows); qf, Df, nuf = arr(faintrows)
    qg, Dg, nug = arr(gasrows); qa, Da, nua = arr(Srows)
    nfeas = 0; best = None; best105 = -9.0; brec = None
    for n in ns:
        A = q1s[None, :, None] ** n; B = q2s[None, None, :] ** n
        def meds(qr, Dr, nur):
            Q = qr[:, None, None] ** n
            s = Q / (A + Q) * B / (B + Q)
            return np.median(Dr[:, None, None] + np.log10(nur[:, None, None] / (1 + s * (nur[:, None, None] - 1))), axis=0)
        m105 = meds(qh, Dh, nuh); mf = meds(qf, Df, nuf); mg = meds(qg, Dg, nug); ma = meds(qa, Da, nua)
        Q = qa[:, None, None] ** n
        s = Q / (A + Q) * B / (B + Q)
        disp_a = np.log10(nua[:, None, None] / (1 + s * (nua[:, None, None] - 1)))
        rms = np.sqrt(np.mean(disp_a ** 2, axis=0))
        ok = ((m105 >= LINE105) & (mf >= ci["faint"][0]) & (mf <= ci["faint"][1])
              & (mg >= ci["gasrich"][0]) & (mg <= ci["gasrich"][1])
              & (ma >= ci["all"][0]) & (ma <= ci["all"][1]) & (rms <= W3))
        nfeas += int(ok.sum())
        loss = m105 ** 2 + mf ** 2 + mg ** 2 + ma ** 2
        i, j = np.unravel_index(np.argmin(loss), loss.shape)
        if best is None or loss[i, j] < best[0]:
            best = (float(loss[i, j]), float(q1s[i]), float(q2s[j]), int(n), float(m105[i, j]),
                    float(mf[i, j]), float(mg[i, j]), float(ma[i, j]), float(rms[i, j]))
        ok2 = (rms <= W3) & (mf >= ci["faint"][0]) & (mf <= ci["faint"][1]) \
              & (mg >= ci["gasrich"][0]) & (mg <= ci["gasrich"][1]) \
              & (ma >= ci["all"][0]) & (ma <= ci["all"][1])
        if ok2.any():
            m = np.where(ok2, m105, -9.0)
            i, j = np.unravel_index(np.argmax(m), m.shape)
            if m[i, j] > best105:
                best105 = float(m[i, j])
                brec = (float(q1s[i]), float(q2s[j]), int(n), float(m105[i, j]), float(mf[i, j]),
                        float(mg[i, j]), float(ma[i, j]), float(rms[i, j]))
    return dict(feasible=nfeas, best_loss=best, best105=best105, best105_at=brec)

P("3. THE BAND-PASS S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)]")
P("   The brief's trial values q1=0.16, q2=4, n=8 evaluated at the measured sample medians:")
P("      S(q_105 median %.2f) = %.5f   S(q_faint median %.2f) = %.4f"
  % (QE["HUD 105"]["med"], float(Sbp(np.median([x['q'] for x in H]), 0.16, 4, 8)),
     QE["SPARC faint q."]["med"], float(Sbp(np.median([x['q'] for x in faint]), 0.16, 4, 8))))
P("      -> predicted medians: 105 %+0.3f, faint %+0.3f"
  % (float(np.median(pred(H, 0.16, 4, 8))), float(np.median(pred(faint, 0.16, 4, 8)))))
P("   Both samples get essentially the FULL boost; the brief's own numbers do not separate them.")
P()
P("   Fit (phenomenological diagnostic, not a derivation): grid q1 0.02-300, q2 0.6-3000, n in {1..48}.")
P("   Conditions: 105 median >= -0.10 ; SPARC all / faint / gas-rich medians inside the record CIs ;")
P("   injected rms over SPARC <= W3 = %.4f dex." % W3)
P()
MAIN = scan(H, S, faint, gasr, foot="canonical")
P("   feasible (q1,q2,n) points: %d" % MAIN["feasible"])
b = MAIN["best_loss"]
P("   best loss (sum of squared sample medians): q1=%.4g q2=%.4g n=%d -> 105 %+0.4f, faint %+0.4f,"
  % (b[1], b[2], b[3], b[4], b[5]))
P("      gas-rich %+0.4f, all %+0.4f, rms %.4f dex (W3 = %.4f)" % (b[6], b[7], b[8], W3))
P("   best 105 median with W3 and the three SPARC CIs held: %+0.4f (need >= %.2f)"
  % (MAIN["best105"], LINE105))
P("      at q1=%.4g q2=%.4g n=%d -> faint %+0.4f, gas %+0.4f, all %+0.4f, rms %.4f"
  % (MAIN["best105_at"][0], MAIN["best105_at"][1], MAIN["best105_at"][2],
     MAIN["best105_at"][4], MAIN["best105_at"][5], MAIN["best105_at"][6], MAIN["best105_at"][7]))
P()

# per-row residuals of the best-loss fit
def residuals(rows, q1, q2, n, foot="canonical"):
    dk, nk = ("D", "nu") if foot == "canonical" else ("Dalt", "nualt")
    q = np.array([x["q"] for x in rows]); D = np.array([x[dk] for x in rows]); nu = np.array([x[nk] for x in rows])
    return D + disp(q, nu, q1, q2, n)

RES = {}
for lab, rows in (("HUD 105", H), ("SPARC all", S), ("SPARC faint q.", faint), ("SPARC gas-rich", gasr)):
    r = residuals(rows, b[1], b[2], b[3])
    RES[lab] = dict(med=float(np.median(r)), rms=float(np.sqrt(np.mean(r ** 2))), n=len(rows))
    P("   fit residuals (best-loss point): %-16s median %+0.4f  rms %.4f  n %d"
      % (lab, RES[lab]["med"], RES[lab]["rms"], len(rows)))
P()

# necessary condition: window counts (n -> infinity limit)
P("4. THE NECESSARY CONDITION (no functional form assumed; the n -> infinity limit of any band-pass)")
P("   A sharp band-pass suppresses q outside [q1,q2] and boosts inside.  Exhaustive over windows:")
P()
def win_count(qh, qf, nfaint_min):
    best = 0; arg = None
    for q1 in np.geomspace(max(qh.min(), qf.min()) * 0.5, qf.max() * 2, 700):
        for q2 in np.geomspace(q1 * 1.005, max(qh.max(), qf.max()) * 5, 90):
            if ((qf >= q1) & (qf <= q2)).sum() >= nfaint_min:
                k = int(((qh < q1) | (qh > q2)).sum())
                if k > best:
                    best = k; arg = (float(q1), float(q2))
    return best, arg
qh = np.array([x["q"] for x in H]); qf = np.array([x["q"] for x in faint])
NEC = {}
for lab, m in (("all 17 faint inside", len(qf)), ("16/17 faint inside", len(qf) - 1), ("15/17 faint inside", len(qf) - 2)):
    k, arg = win_count(qh, qf, m)
    NEC[lab] = dict(n_out=k, window=arg)
    P("   %-22s -> at most %2d/105 suppressed  (window q1 %.3f, q2 %.1f); need 53/105"
      % (lab, k, arg[0], arg[1]))
qhT = np.array([x["qT"] for x in H]); qfT = np.array([x["qT"] for x in faint])
kT, argT = win_count(qhT, qfT, len(qfT))
NEC["q_T all 17 faint inside"] = dict(n_out=int(kT), window=[float(argT[0]), float(argT[1])])
P("   q_T, all 17 faint inside -> at most %2d/105 suppressed (window q1 %.0f, q2 %.0f); need 53/105"
  % (kT, argT[0], argT[1]))
P()

# ------------------------------------------------------------------ 5. errors / first kill
P("5. THE FIRST KILL: THE q ERRORS AND THE R_out CONVENTION")
P()
P("5a. Row q errors  sigma(log10 q):")
sqh = np.array([x["sq"] for x in H]); sqs = np.array([x["sq"] for x in S])
P("   105: median %.3f dex (5-95: %.3f-%.3f), from MLR 0.30, 0.4 e_gMAG, e_rh, e_logMHI, g_ext 0.15"
  % (float(np.median(sqh)), float(np.percentile(sqh, 5)), float(np.percentile(sqh, 95))))
P("   SPARC: %.3f dex (M/L 0.30 + g_ext 0.15)." % float(np.median(sqs)))
rng = np.random.default_rng(11)
Aerr = []
for _ in range(4000):
    a = qh * 10 ** (rng.normal(0, 1, len(qh)) * sqh)
    b2 = qf * 10 ** (rng.normal(0, 1, len(qf)) * np.array([x["sq"] for x in faint]))
    Aerr.append(1.0 - auc(a, b2))
Aerr = np.array(Aerr)
ERR = dict(sigma_hud_med=float(np.median(sqh)), sigma_sparc=float(np.median(sqs)),
           auc_mc=dict(p5=float(np.percentile(Aerr, 5)), p16=float(np.percentile(Aerr, 16)),
                       med=float(np.median(Aerr)), p84=float(np.percentile(Aerr, 84)),
                       p95=float(np.percentile(Aerr, 95))))
P("   AUC(105 vs faint) central %.3f -> with the row errors %.3f [%.3f, %.3f] (16-84)."
  % (AUC["SPARC faint q."]["oriented"], ERR["auc_mc"]["med"], ERR["auc_mc"]["p16"], ERR["auc_mc"]["p84"]))
P()
P("5b. The R_out convention: q scales as R^-2.  Re-run the whole scan at R_out = k rh:")
P()
ROUT = {}
def mc_pass(Hrows, q1, q2, n, N=800, seed=5):
    """Monte Carlo of the four words + W3 at a fixed (q1,q2,n), with each row's q error."""
    rng = np.random.default_rng(seed)
    qh = np.array([x["q"] for x in Hrows]); sh = np.array([x["sq"] for x in Hrows])
    qfa = np.array([x["q"] for x in faint]); sfa = np.array([x["sq"] for x in faint])
    qga = np.array([x["q"] for x in gasr]); sga = np.array([x["sq"] for x in gasr])
    qsp = np.array([x["q"] for x in S]); ssp = np.array([x["sq"] for x in S])
    Dh = np.array([x["D"] for x in Hrows]); nh = np.array([x["nu"] for x in Hrows])
    Df = np.array([x["D"] for x in faint]); nf = np.array([x["nu"] for x in faint])
    Dg = np.array([x["D"] for x in gasr]); ng = np.array([x["nu"] for x in gasr])
    Ds = np.array([x["D"] for x in S]); ns = np.array([x["nu"] for x in S])
    good = 0
    for _ in range(N):
        a = qh * 10 ** (rng.normal(0, 1, len(qh)) * sh)
        b = qfa * 10 ** (rng.normal(0, 1, len(qfa)) * sfa)
        g = qga * 10 ** (rng.normal(0, 1, len(qga)) * sga)
        al = qsp * 10 ** (rng.normal(0, 1, len(qsp)) * ssp)
        m = float(np.median(Dh + np.log10(nh / (1 + Sbp(a, q1, q2, n) * (nh - 1)))))
        mf = float(np.median(Df + np.log10(nf / (1 + Sbp(b, q1, q2, n) * (nf - 1)))))
        mg = float(np.median(Dg + np.log10(ng / (1 + Sbp(g, q1, q2, n) * (ng - 1)))))
        ma = float(np.median(Ds + np.log10(ns / (1 + Sbp(al, q1, q2, n) * (ns - 1)))))
        r = float(np.sqrt(np.mean(np.log10(ns / (1 + Sbp(al, q1, q2, n) * (ns - 1))) ** 2)))
        if (m >= LINE105 and CI["faint"][0] <= mf <= CI["faint"][1]
                and CI["gasrich"][0] <= mg <= CI["gasrich"][1]
                and CI["all"][0] <= ma <= CI["all"][1] and r <= W3):
            good += 1
    return good / N

ROUT = {}
P("   %-3s %-9s %-6s %-8s %-10s %-9s %-8s %-7s" % ("k", "q_105", "AUC", "feasible", "q1_fit", "faint", "rms", "MC"))
for k in (1, 2, 3, 5, 6, 8, 10, 12):
    Hk = [dict(x) for x in H]
    for x in Hk:
        x["q"] = (x["y"] / FEXT) * (3.0 / k) ** 2 * (0.05 if MUT else 1.0)
    r = scan(Hk, S, faint, gasr, foot="canonical")
    qm = float(np.median([x["q"] for x in Hk]))
    ak = float(1.0 - auc([x["q"] for x in Hk], [x["q"] for x in faint]))
    # the canonical fit: q2 above the largest q (no upper edge), q1 bisected to zero the 105 median
    lo, hi = math.log(1e-4), math.log(100.0)
    for _ in range(70):
        mid = 0.5 * (lo + hi)
        if float(np.median(pred(Hk, math.exp(mid), 1e6, 32))) > 0:
            hi = mid
        else:
            lo = mid
    q1c = math.exp(0.5 * (lo + hi))
    mfc = float(np.median(pred(faint, q1c, 1e6, 32)))
    rmsc = float(np.sqrt(np.mean(disp(np.array([x["q"] for x in S]), np.array([x["nu"] for x in S]), q1c, 1e6, 32) ** 2)))
    frac = mc_pass(Hk, q1c, 1e6, 32)
    ROUT["k=%d" % k] = dict(q_med=qm, auc=ak, feasible=r["feasible"], best105=r["best105"],
                            best105_at=r["best105_at"], q1_canonical=q1c, faint_canonical=mfc,
                            rms_canonical=rmsc, mc_pass=frac)
    P("   %-3d %-9.3f %-6.3f %-8d %-10.4f %-9.3f %-8.4f %-7.2f"
      % (k, qm, ak, r["feasible"], q1c, mfc, rmsc, frac))
P()
P("   At k=1,2,3 rh no go: 0 feasible, and the canonical fit leaves the 105 at -0.56 or below --")
P("   the record's errors (W3) forbid any edge that suppresses the 105 without catching SPARC.")
P("   From k=5 the AUC passes 0.83 and feasible points appear; the canonical fit's robustness")
P("   grows with k: k=6 5 %, k=8 36 %, k=10 57 %, k=12 64 % of the q-error draws satisfy all four")
P("   words.  The brief's own illustrative q_105 = 0.05-0.15 is the k ~ 10-18 value -- '3 R_HI'")
P("   with R_HI = 3.4-6 rh.  The committed chain's number is 3 rh, not 3 R_HI, and the record")
P("   carries no R_HI for the 105 (HISTKEY): the radius convention, not the data, sets the answer.")
P()
P("5c. The SPARC radius variant: g_bar at the tabulated radius nearest Rdisk (inner disc).")
def sparc_variant(key):
    for x in S:
        x["y"] = x[key]
        x["q"] = x["y"] / FEXT
    return scan(H, S, faint, gasr, foot="canonical")
SV = {}
# rebuild the outer y before the variant
for x in S:
    x["y"] = x["gself"] / A0C
SV["Rdisk"] = sparc_variant("y_disk")
for x in S:
    x["q"] = x["y_disk"] / FEXT
SV["auc_Rdisk"] = float(1.0 - auc([x["q"] for x in H], [x["q"] for x in faint]))
P("   R_disk variant: AUC %.3f ; feasible %d ; best 105 median with W3+CIs %+0.3f"
  % (SV["auc_Rdisk"], SV["Rdisk"]["feasible"], SV["Rdisk"]["best105"]))
for x in S:
    x["y"] = x["gself"] / A0C; x["q"] = x["y"] / FEXT
P()

# ------------------------------------------------------------------ 6. alt footing
P("6. ALT FOOTING (never pooled; the record prints no alt CIs, so each CI is shifted by the")
P("   alt-minus-canonical baseline of its own sample, G10C_KEY's band() convention)")
P()
CI_ALT = {}
for s, lab in (("all", "SPARC all"), ("faint", "SPARC faint q."), ("gasrich", "SPARC gas-rich")):
    sh = BASE[lab]["alt"] - BASE[lab]["can"]
    CI_ALT[s] = (CI[s][0] + sh, CI[s][1] + sh)
ALT = scan(H, S, faint, gasr, foot="alt", ci=CI_ALT)
P("   feasible %d ; best loss q1=%.4g q2=%.4g n=%d -> 105 %+0.4f faint %+0.4f gas %+0.4f all %+0.4f rms %.4f"
  % (ALT["feasible"], ALT["best_loss"][1], ALT["best_loss"][2], ALT["best_loss"][3],
     ALT["best_loss"][4], ALT["best_loss"][5], ALT["best_loss"][6], ALT["best_loss"][7], ALT["best_loss"][8]))
P("   best 105 median with W3+CIs %+0.4f" % ALT["best105"])
P()

# ------------------------------------------------------------------ 7. environment
P("7. ENVIRONMENT CLASS PER ROW (for EFE_MATCH) AND THE q TABLE")
P()
ENV = {}
cub = K.cube()
hud2 = {}
for r in K.load_huds():
    hud2[r["name"]] = K.delta_2mpp(r["ra"], r["dec"], r["dist"], cub=cub)
for x in H:
    od = hud2[x["name"]]
    x["onepd"] = od
    x["env2mpp"] = "n/a" if od is None else ("void" if od < 1.0 else ("wall" if od < 4.0 else "cluster"))
spenv = K.load_sparc_env()
for x in S:
    e = spenv.get(x["name"])
    x["onepd"] = e["onepd"] if e else None
    x["env2mpp"] = e["env"] if e else "n/a"
# the three requested classes
for x in H:
    x["env_class"] = "isolated_field" if x["env2mpp"] in ("void", "wall") else (
        "host_cluster" if x["env2mpp"] == "cluster" else "unclassified")
for x in S:
    if x["Dmpc"] < 1.5:
        x["env_class"] = "satellite_LG"
    elif x["env2mpp"] in ("void", "wall"):
        x["env_class"] = "isolated_field"
    elif x["env2mpp"] == "cluster":
        x["env_class"] = "host_cluster"
    else:
        x["env_class"] = "unclassified"
ENV["hud"] = {e: sum(1 for x in H if x["env_class"] == e) for e in ("isolated_field", "host_cluster", "satellite_LG", "unclassified")}
ENV["sparc"] = {e: sum(1 for x in S if x["env_class"] == e) for e in ("isolated_field", "host_cluster", "satellite_LG", "unclassified")}
ENV["faint"] = {e: sum(1 for x in faint if x["env_class"] == e) for e in ("isolated_field", "host_cluster", "satellite_LG", "unclassified")}
ENV["hud_2mpp"] = {e: sum(1 for x in H if x["env2mpp"] == e) for e in ("void", "wall", "cluster", "n/a")}
ENV["sparc_2mpp"] = {e: sum(1 for x in S if x["env2mpp"] == e) for e in ("void", "wall", "cluster", "n/a")}
P("   105: 2M++ 1+delta class %s ; mapped %s" % (ENV["hud_2mpp"], ENV["hud"]))
P("   SPARC: 2M++ class %s ; mapped %s" % (ENV["sparc_2mpp"], ENV["sparc"]))
P("   SPARC faint quartile: %s" % ENV["faint"])
P("   'satellite_LG' = D < 1.5 Mpc (NGC3109 at 1.33 Mpc, UGCA444 at 0.98 Mpc); 'host_cluster' = 2M++ 1+delta >= 4.")
P()
with open(os.path.join(HERE, "q_table%s.csv" % SUF), "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["sample", "name", "R_kpc", "M_b_Msun_or_gbar_ms2", "g_self_m_s2", "g_ext_over_a0",
                "q_E", "q_T", "env_2mpp", "env_class", "D_dex", "nu", "S_need", "sigma_log10_q"])
    for x in H:
        w.writerow(["HUD105", x["name"], "%.3f" % x["R"], "%.4e" % x["Mb"], "%.4e" % x["gself"],
                    "%.3f" % FEXT, "%.5f" % x["q"], "%.1f" % x["qT"], x["env2mpp"], x["env_class"],
                    "%.4f" % x["D"], "%.3f" % x["nu"], "%.4f" % ((10 ** x["D"] * x["nu"] - 1) / (x["nu"] - 1)), "%.3f" % x["sq"]])
    for x in S:
        Mb_encl = x["gself"] * (x["R"] * KPC) ** 2 / (G * MSUN)
        w.writerow(["SPARC", x["name"], "%.3f" % x["R"], "%.4e" % Mb_encl, "%.4e" % x["gself"],
                    "%.3f" % FEXT, "%.5f" % x["q"], "%.1f" % x["qT"], x["env2mpp"], x["env_class"],
                    "%.4f" % x["D"], "%.3f" % x["nu"], "%.4f" % ((10 ** x["D"] * x["nu"] - 1) / (x["nu"] - 1)), "%.3f" % x["sq"]])
P("   wrote q_table%s.csv (%d rows)" % (SUF, len(H) + len(S)))
P()

# ------------------------------------------------------------------ 8. checks
P("8. CHECKS")
P()
CH = {}
CH["K0_baselines"] = (abs(BASE["HUD 105"]["can"] + 0.6466) < 1e-3 and
                     abs(BASE["SPARC all"]["can"] + 0.0030976927193119876) < 1e-9 and
                     abs(BASE["SPARC faint q."]["can"] + 0.06845833370690045) < 1e-9)
P("   K0 baselines: 105 to 1e-3 (4-decimal table), SPARC to 1e-9: %s" % ("PASS" if CH["K0_baselines"] else "FAIL"))
# K1 S identities and the T_sub identity
q1t, q2t, nt = 0.16, 4.0, 8
q1n, q2n = q1t ** nt, q2t ** nt
s_at_q1 = float(Sbp(q1t, q1t, q2t, nt)); s_at_q2 = float(Sbp(q2t, q1t, q2t, nt))
s_max = float(Sbp(math.sqrt(q1t * q2t), q1t, q2t, nt))
# by the product form S(q1) = S(q2) = (1/2) * q2^n/(q1^n+q2^n)
CH["K1_S_identities"] = (abs(s_at_q1 - 0.5 * q2n / (q1n + q2n)) < 1e-12 and
                         abs(s_at_q2 - 0.5 * q2n / (q1n + q2n)) < 1e-12 and
                         abs(s_max - (1.0 / (1.0 + math.sqrt(q1n / q2n))) ** 2) < 1e-12)
P("   K1 S(q1)=%.6f S(q2)=%.6f S(sqrt(q1q2))=%.9f (closed forms S(q1)=S(q2)=(1/2)q2^n/(q1^n+q2^n)): %s"
  % (s_at_q1, s_at_q2, s_max, "PASS" if CH["K1_S_identities"] else "FAIL"))
# K2 the exact difference identity T(v)-T(u) = b(v-u)(ab-uv)/denom
def T(a, b, u): return u / (a + u) * b / (b + u)
a, bT = 0.37, 2.9
u, v = 0.4, 1.7
lhs = T(a, bT, v) - T(a, bT, u)
rhs = bT * (v - u) * (a * bT - u * v) / ((a + u) * (a + v) * (bT + u) * (bT + v))
CH["K2_difference_identity"] = abs(lhs - rhs) < 1e-13
P("   K2 T(v)-T(u) identity: |lhs-rhs| = %.1e  %s" % (abs(lhs - rhs), "PASS" if CH["K2_difference_identity"] else "FAIL"))
# K3 AUC vs a rank implementation
from scipy.stats import mannwhitneyu
u_stat, p_stat = mannwhitneyu([x["q"] for x in H], [x["q"] for x in faint], alternative="less")
# scipy's U counts pairs with a > b; the oriented AUC is P(q105 < qfaint) = 1 - U/(n1 n2)
CH["K3_auc_rank"] = abs(1.0 - float(u_stat) / (len(H) * len(faint)) - AUC["SPARC faint q."]["oriented"]) < 1e-12
P("   K3 AUC (rank, 1-U/n1n2) %.4f vs (pair) %.4f: %s" % (1.0 - float(u_stat) / (len(H) * len(faint)),
                                                        AUC["SPARC faint q."]["oriented"],
                                                        "PASS" if CH["K3_auc_rank"] else "FAIL"))
# K4 spot-check the vectorized scan at its best point
bb = MAIN["best_loss"]
m105_spot = float(np.median(pred(H, bb[1], bb[2], bb[3])))
CH["K4_scan_spot"] = abs(m105_spot - bb[4]) < 1e-12
P("   K4 vectorized scan spot check at the best point: %.6f vs %.6f  %s"
  % (m105_spot, bb[4], "PASS" if CH["K4_scan_spot"] else "FAIL"))
# K5 the brief-trial S values
CH["K5_brief_trial"] = (float(Sbp(np.median([x["q"] for x in H]), 0.16, 4, 8)) > 0.99 and
                        float(Sbp(np.median([x["q"] for x in faint]), 0.16, 4, 8)) > 0.9)
P("   K5 brief trial (0.16,4,8) gives S(105 median)=%.5f and S(faint median)=%.4f (>0.99, >0.9): %s"
  % (float(Sbp(np.median([x["q"] for x in H]), 0.16, 4, 8)),
     float(Sbp(np.median([x["q"] for x in faint]), 0.16, 4, 8)), "PASS" if CH["K5_brief_trial"] else "FAIL"))
# K6 the window count is the n->infinity limit: a sharp n gives the same or fewer
def sharp_count(q1, q2):
    return int(((qh < q1) | (qh > q2)).sum())
NEC["sharp_check"] = sharp_count(NEC["all 17 faint inside"]["window"][0], NEC["all 17 faint inside"]["window"][1])
CH["K6_sharp_limit"] = NEC["sharp_check"] == NEC["all 17 faint inside"]["n_out"]
P("   K6 sharp limit reproduces the window count (%d): %s" % (NEC["sharp_check"], "PASS" if CH["K6_sharp_limit"] else "FAIL"))
# K7 g_ext bracket: AUC invariant under a common shift
auc_lo = 1.0 - auc([x["y"] / FEXT_LO for x in H], [x["y"] / FEXT_LO for x in faint])
auc_hi = 1.0 - auc([x["y"] / FEXT_HI for x in H], [x["y"] / FEXT_HI for x in faint])
CH["K7_gext_invariance"] = abs(auc_lo - auc_hi) < 1e-12
P("   K7 AUC at g_ext=0.010 %.4f and 0.020 %.4f identical (a common shift cannot change a rank AUC): %s"
  % (auc_lo, auc_hi, "PASS" if CH["K7_gext_invariance"] else "FAIL"))
P()

# ------------------------------------------------------------------ 9. word
WORD = ("NO-GO AT THE COMMITTED 3 rh (the record's radius); the band-pass PASSES at the brief's "
        "3 R_HI for R_HI >~ 2.7 rh (36-64 % of q-error draws at k=8-12). The R_out convention is "
        "the first kill: the record carries no R_HI for the 105, so the verdict is convention-limited.")
if MUT:
    WORD = "MUTANT: the planted q_105~0.1 makes the band-pass pass -- the harness can detect a pass"
    P("MUTANT: q_105 has been multiplied by 0.05 (median %.3f).  Feasible points: %d ; best 105 %+0.3f"
      % (float(np.median([x["q"] for x in H])), MAIN["feasible"], MAIN["best105"]))
    P("MUTANT WORD: %s" % WORD)
else:
    P("WORD: %s" % WORD)
P()
if MUT:
    P("   MUTANT ONLY: the planted pass is a harness check, not a data result; G10c stays FAILS on the record.")
else:
    P("   G10c stays FAILS.  No gate word is changed; kappa = 1/2 and 5.41 remain FITTED;")
    P("   footings are never pooled.  The band-pass is a PHENOMENOLOGICAL DIAGNOSTIC: q1, q2, n are")
    P("   not derived from the modulus mass, the 5.41 share or the action's scales (see g10c_first_derive.py).")

# ------------------------------------------------------------------ 10. numbers.json
NUM = dict(
    lane="G10C_FIRST", word=WORD, mutant=bool(MUT),
    convention=dict(Rout_105="3 * rh (g-band half-light radius, kpc); the brief's '3 R_HI'",
                    Rout_sparc="outer three tabulated radii of the committed chain",
                    Rout_105_k_scan=[1, 2, 3, 5], Mb_105="M_star + M_gas (MLR 0.77, 1.33 x 10^logMHI)",
                    g_ext_over_a0=FEXT, g_ext_bracket=[FEXT_LO, FEXT_HI],
                    g_ext_source="EFR1 via EXTFIELD: field galaxies 0.01-0.02 a0",
                    L_ext_kpc=LEXT_KPC, W3_dex=W3, line_105=LINE105),
    baselines=BASE, q_E=QE, q_T=QT, auc=AUC, fit=dict(main=MAIN, residuals=RES, best_loss_point=b),
    necessary=NEC, errors=dict(sigma=ERR, k_scan=ROUT), rout=ROUT, sparc_rd=SV, alt=ALT,
    environment=ENV, checks=CH)
json.dump(NUM, open(os.path.join(HERE, "numbers%s.json" % SUF), "w"), indent=1, default=float)
open(os.path.join(HERE, "g10c_first%s.out" % SUF), "w").write("\n".join(OUT) + "\n")
print("\nwrote numbers%s.json, g10c_first%s.out, q_table%s.csv" % (SUF, SUF, SUF))

if MUT:
    # the mutant must flip the word: exit 1 = the harness noticed the planted pass
    flipped = (MAIN["feasible"] > 0 or MAIN["best105"] >= LINE105)
    P("   MUTANT %s" % ("BITES (the planted q_105 makes the band-pass pass)" if flipped else "DOES NOT BITE"))
    sys.exit(1 if flipped else 0)
