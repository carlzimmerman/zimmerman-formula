# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA1 G6, the SPARC knee: candidate C's nu_C(y) = 1 + y^-1/2 (eps5 = 0, g_sf = 0) on the record's algebraic SPARC grader.
The loader, mask, weights, U grid and pooled rms are copied verbatim from QX8 (closure_2026_11_06/QX8_sparc_exact_field/qx8.py,
functions load_sparc, fit_one, pooled, line); nothing is imported from it and no record file is edited. Data read-only from
real_research/data/. Criteria: CRITERIA.md (frozen, 8b3e535243). Writes pa1_sparc.out / pa1_sparc.json.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
Run from this folder: nice -n 19 python3 pa1_sparc.py
"""
import os, sys, math, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
DATA = os.path.join(REPO, "real_research", "data")
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
UPS = np.round(np.arange(0.30, 1.2001, 0.01), 2)
KPC_S = 3.0857e19


def load_sparc():                                            # verbatim logic from QX8
    d_ = os.path.join(DATA, "sparc_data"); gal = []
    for f in sorted(os.listdir(d_)):
        if not f.endswith("_rotmod.dat"):
            continue
        try:
            d = np.genfromtxt(os.path.join(d_, f), comments="#")
        except Exception:
            continue
        if d.ndim != 2 or d.shape[1] < 6:
            continue
        gal.append(dict(name=f.replace("_rotmod.dat", ""), R=d[:, 0], Vobs=d[:, 1], eV=d[:, 2], Vgas=d[:, 3], Vdisk=d[:, 4],
                        Vbul=d[:, 5]))
    keys = ("T", "D", "eD", "fD", "Inc", "eInc", "L36", "eL36", "Reff", "SBeff", "Rdisk", "SBdisk", "MHI", "RHI", "Vflat", "eVflat", "Q")
    tab = {}
    for line in open(os.path.join(DATA, "SPARC_Lelli2016c.mrt")):
        tok = line.split()
        if len(tok) != 19:
            continue
        try:
            tab[tok[0]] = dict(zip(keys, [float(t) for t in tok[1:18]]))
        except ValueError:
            continue
    for g_ in gal:
        g_["meta"] = tab[g_["name"]]
        R = g_["R"] * KPC_S
        VB2 = np.sign(g_["Vgas"])[:, None] * g_["Vgas"][:, None] ** 2 + UPS[None, :] * g_["Vdisk"][:, None] ** 2 + 1.4 * UPS[None, :] * g_["Vbul"][:, None] ** 2
        GB = VB2 * 1e6 / R[:, None]
        GO = (g_["Vobs"] * 1e3) ** 2 / R
        OK = (GB > 0) & (GO > 0)[:, None] & np.isfinite(GB) & (g_["Vobs"] > 0)[:, None]
        g_.update(Rm=R, GB=GB, GO=GO, OK=OK, W=1.0 / (np.clip(g_["eV"], 1, None) / np.clip(g_["Vobs"], 1, None)) ** 2)
    return gal


def fit_one(q, lgp):                                         # verbatim from QX8
    OK, W = q["OK"], q["W"]
    r = np.where(OK, np.log10(q["GO"])[:, None] - lgp, 0.0)
    Wm = np.where(OK, W[:, None], 0.0)
    wr2 = (Wm * r * r).sum(-2); ws = np.broadcast_to(Wm.sum(-2), wr2.shape)
    i = np.argmin(wr2 / np.maximum(ws, 1e-300), axis=-1)
    take = lambda a: np.take_along_axis(a, i[..., None], -1)[..., 0]
    return take(wr2), take(ws), i


def pooled(rows):
    wr2 = [r[0] for r in rows]; ws = [r[1] for r in rows]; iu = [r[2] for r in rows]
    return dict(rms=float(math.sqrt(np.sum(wr2) / np.sum(ws))), U_median=float(np.median(UPS[np.asarray(iu)])),
                U_floor_frac=float(np.mean(np.asarray(iu) == 0)))


def line(st):
    return bool(st["rms"] <= 0.110 and 0.50 <= st["U_median"] <= 0.80)


nu_law = lambda y: 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-300))
nu_C = lambda y: 1.0 + 1.0 / np.sqrt(np.maximum(y, 1e-300))
def nu_Ce(e):                                                # eps5 > 0: (g_N + a_ph)/g_N with a_ph from a_ph^2/(a0 + e a_ph) = g_N
    return lambda y: 1.0 + 0.5 * (e + np.sqrt(e * e + 4.0 / np.maximum(y, 1e-300)))
nu_N = lambda y: np.ones_like(y)

OUT, RES, OKALL = [], {"banner": "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory."}, [True]
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

P("PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.")
P("PA1 G6: SPARC knee on the record's algebraic grader (QX8 logic, copied). kappa = 1/2 FITTED. Footings never pooled. Adopts nothing.")
GALS = load_sparc()
P(f"galaxies loaded: {len(GALS)}")
EPS = 1.15001e-05
P4R = {"canonical": (0.054087447879939264, 0.52), "alt": (0.05371798965550355, 0.44)}
for foot, a0 in FOOT.items():
    R = {}
    P(f"\n=== {foot} (a0 {a0:.4e})")
    for tag, nu in (("law (KA6)", nu_law), ("candidate C, eps5 = 0", nu_C), ("candidate C, eps5 = Cassini edge", nu_Ce(EPS)), ("MT6 Newton", nu_N)):
        rows = [fit_one(q, np.log10(np.maximum(nu(q["GB"] / a0) * q["GB"], 1e-300))) for q in GALS]
        st = pooled(rows); st["line"] = line(st); R[tag] = st
        P(f"{tag:34s} rms {st['rms']:.6f} @ median U {st['U_median']:.2f} (galaxies at the U = 0.30 floor: {st['U_floor_frac']:.3f}) -> line {'PASS' if st['line'] else 'FAIL'}")
    ka6 = abs(R["law (KA6)"]["rms"] - P4R[foot][0]) <= 1e-4 and R["law (KA6)"]["U_median"] == P4R[foot][1]
    mt6 = not R["MT6 Newton"]["line"]
    P(f"KA6 law reproduces P4 {P4R[foot][0]:.6f} @ {P4R[foot][1]:.2f}: {'PASS' if ka6 else 'FAIL'};  MT6 Newton fails the line: {'BITES' if mt6 else 'DOES NOT BITE'}")
    OKALL[0] &= ka6 and mt6
    st = R["candidate C, eps5 = 0"]
    R["G6_word"] = "PASS" if st["line"] else "FAIL"
    R["d_rms_vs_law"] = st["rms"] - R["law (KA6)"]["rms"]; R["dU_vs_law"] = st["U_median"] - R["law (KA6)"]["U_median"]
    P(f"G6 [{foot}]: {R['G6_word']}  (candidate - law: rms {R['d_rms_vs_law']:+.4f}, median U {R['dU_vs_law']:+.2f})")
    RES[foot] = R
RES["all_ok"] = OKALL[0]
P(f"\nCHECKS {'PASS' if OKALL[0] else 'FAIL'}")
open(os.path.join(HERE, "pa1_sparc.out"), "w").write("\n".join(OUT) + "\n")
json.dump(RES, open(os.path.join(HERE, "pa1_sparc.json"), "w"), indent=1)
sys.exit(0 if OKALL[0] else 1)
