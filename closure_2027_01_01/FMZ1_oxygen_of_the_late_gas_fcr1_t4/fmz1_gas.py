"""FMZ1 addendum 1 (ADDENDUM_1_gas_matched_row.md): the three measured galaxies against SDSS dwarfs of the same star mass AND gas-to-star ratio.

    python3 -B fmz1_gas.py        -> fmz1_gas.out
    python3 -B fmz1_gas.py sab    G2: every control's HI mass x 10   -> fmz1_gas_SAB.out

The reference dwarfs, calibration and cuts are fmz1.py's own (imported). Shown, no vote. The oxygen does not depend on the footing.
"""
import os, sys, warnings, numpy as np, pandas as pd
warnings.filterwarnings("ignore", message=".*encountered in matmul")   # spurious on this machine's BLAS; the plane is checked by its scatter
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
SAB = len(sys.argv) > 1 and sys.argv[1] == "sab"
sys.argv = sys.argv[:1]
import importlib.util, io, contextlib
spec = importlib.util.spec_from_file_location("fmz1", os.path.join(HERE, "fmz1.py")); F1 = importlib.util.module_from_spec(spec)
with contextlib.redirect_stdout(io.StringIO()):
    _w = open; spec.loader.exec_module(F1)      # fmz1.py rewrites its own fmz1.out, with the same numbers
L = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); L.append(s)
C = 299792.458

# ---- reference dwarfs with N2 (fmz1.py's cuts), with their places and speeds
d = pd.read_csv(os.path.join(ROOT, "_external_data", "fmz1", "sdss_control.csv"))
R = F1.reference(); R["ra"], R["dec"], R["z"] = d.ra.values, d.dec.values, d.z.values
R = R[np.isfinite(R.N2) & (R.lgMs >= 7.0) & (R.lgMs <= 9.6)].reset_index(drop=True)

# ---- ALFALFA on disk
def sexa(s, f):
    out = []
    for x in s:
        p = x.split(); sg = -1 if p[0].startswith("-") else 1; out.append(sg * (abs(float(p[0])) + float(p[1]) / 60 + float(p[2]) / 3600) * f)
    return np.array(out)
rows = [l.rstrip("\n").split("\t") for l in open(os.path.join(ROOT, "real_research/data/alfalfa_a100_positions.tsv")) if not l.startswith("#") and l.strip()][3:]
A = pd.DataFrame([r[:13] for r in rows], columns=["AGC", "ra_s", "de_s", "Vhel", "W50", "eW50", "flux", "SNR", "Dist", "eDist", "logMHI", "elogMHI", "HI"])
A["ra"], A["dec"] = sexa(A.ra_s, 15.), sexa(A.de_s, 1.)
for c in ("Vhel", "Dist", "logMHI"): A[c] = pd.to_numeric(A[c], errors="coerce")
A = A[np.isfinite(A.logMHI) & np.isfinite(A.Dist) & (A.Dist > 0)].reset_index(drop=True)

# ---- match: nearest within 30 arcsec and 150 km/s
from scipy.spatial import cKDTree
def xyz(ra, dec):
    a, b = np.radians(ra), np.radians(dec); return np.c_[np.cos(b) * np.cos(a), np.cos(b) * np.sin(a), np.sin(b)]
T = cKDTree(xyz(A.ra.values, A.dec.values)); rad = 2 * np.sin(np.radians(30 / 3600) / 2)
best = np.full(len(R), -1); bsep = np.full(len(R), np.inf)
for i, nb in enumerate(T.query_ball_point(xyz(R.ra.values, R.dec.values), rad)):
    for j in nb:
        if abs(R.z[i] * C - A.Vhel[j]) <= 150:
            s = np.linalg.norm(xyz(R.ra[i], R.dec[i])[0] - xyz(A.ra[j], A.dec[j])[0])
            if s < bsep[i]: best[i], bsep[i] = j, s
M = R[best >= 0].copy(); j = best[best >= 0]
Dm = M.z.values * C / 70.
M["lgHI"] = A.logMHI.values[j] + 2 * np.log10(Dm / A.Dist.values[j]) + (1. if SAB else 0.)
M["fg"] = M.lgHI - M.lgMs
P("FMZ1 addendum 1: the gas-matched row (shown, no vote; the lane's word stays CANNOT TELL). The oxygen does not depend on the footing.%s" % ("  SABOTAGE G2: every control's HI mass x 10." if SAB else ""))
P("  reference dwarfs with N2: %d; matched to ALFALFA within 30 arcsec and 150 km/s: %d" % (len(R), len(M)))
P("  matched controls: log M* %s (5, 50, 95 per cent); gas-to-star ratio %s" % (np.round(np.percentile(M.lgMs, [5, 50, 95]), 2), np.round(np.percentile(M.fg, [5, 50, 95]), 2)))

def matched_ref(lgMs, fg, pool, leave=None):
    for w in np.arange(0.25, 0.5001, 0.05):
        s = (np.abs(pool.lgMs - lgMs) <= w) & (np.abs(pool.fg - fg) <= w)
        if leave is not None: s &= pool.index != leave
        if s.sum() >= 10: return np.median(pool.N2[s]), int(s.sum()), w
    return np.nan, int(s.sum()), np.nan

rel0 = F1.rels["N2"][0]; off = M.N2 - rel0(M.lgMs.values)
P("  the matched controls against the whole reference (star mass only): median %+.3f; gas-to-star ratio 0.2 to 0.6 only: %+.3f (%d)" % (
    np.median(off), np.median(off[(M.fg >= 0.2) & (M.fg <= 0.6)]), int(((M.fg >= 0.2) & (M.fg <= 0.6)).sum())))
# G1: controls against themselves
rng = np.random.default_rng(20270102); idx = rng.choice(M.index, size=min(400, len(M)), replace=False)
g1 = np.array([M.N2[i] - matched_ref(M.lgMs[i], M.fg[i], M, leave=i)[0] for i in idx]); g1 = g1[np.isfinite(g1)]
P("  G1 controls against themselves (%d drawn): median Delta_gas %+.3f  %s" % (len(g1), np.median(g1), "PASS" if abs(np.median(g1)) <= 0.03 else "FAIL"))

rel = F1.rels["N2"][0]
G = [("UGC 8602", 8.181, 8.69, 8.98 - 8.69, "SDSS"), ("AGC 234238", 8.107, 8.288, 8.77 - 8.288, "Tang+2026"), ("UGC 8605", 8.300, 8.76, 9.12 - 8.76, "DESI")]
P(""); P("  galaxy        O/H    log M*  gas/star | star mass only: ref  Delta | same gas too: ref  N  window  Delta_gas  shift")
dl, dg, sh = [], [], []
for n, oh, m, fg, src in G:
    r0 = rel(m); rg, k, w = matched_ref(m, fg, M)
    P("  %-12s %.3f  %.2f    %.2f    |       %.3f  %+.3f |        %s  %3d  %s   %s   %s" % (n, oh, m, fg, r0, oh - r0, "%.3f" % rg if np.isfinite(rg) else "  -  ", k,
      "%.2f" % w if np.isfinite(w) else " -  ", "%+.3f" % (oh - rg) if np.isfinite(rg) else "not matched", "%+.3f" % (r0 - rg) if np.isfinite(rg) else ""))
    dl.append(oh - r0)
    if np.isfinite(rg): dg.append(oh - rg); sh.append(r0 - rg)
mdl, mdg, msh = np.median(dl), np.median(dg) if dg else np.nan, np.median(sh) if sh else np.nan
P("  median: Delta %+.3f; Delta_gas %s (%d matched); shift %s" % (mdl, "%+.3f" % mdg if dg else "-", len(dg), "%+.3f" % msh if sh else "-"))
if not dg: rd = "not read (none matched)"
elif abs(mdg) < 0.10 and msh >= 0.5 * abs(mdl): rd = "GAS MATCHING REMOVES THE OFFSET"
elif mdg <= -0.15: rd = "THE OFFSET SURVIVES"
else: rd = "IN BETWEEN"
P("  READING (shown, no vote; the same on alt and canonical): %s" % rd)

# plane
X = np.c_[np.ones(len(M)), M.lgMs, M.fg]; a, b, c = np.linalg.lstsq(X, M.N2.values, rcond=None)[0]
res = M.N2.values - X @ [a, b, c]
P(""); P("  plane over the %d matched controls: O/H = %.3f + %.3f log M* %+.3f log(M_HI/M*)  (scatter %.3f)" % (len(M), a, b, c, np.std(res)))
for n, oh, m, fg, src in G: P("    %-12s plane %.3f  Delta_plane %+.3f" % (n, a + b * m + c * fg, oh - (a + b * m + c * fg)))
P("    median Delta_plane %+.3f" % np.median([oh - (a + b * m + c * fg) for n, oh, m, fg, src in G]))
# AGC 234238 with Tang's masses
m, fg = 8.02, 0.93; r0 = rel(m); rg, k, w = matched_ref(m, fg, M)
P(""); P("  AGC 234238 with the paper's masses (log M* 8.02, gas/star 0.93): Delta %+.3f; Delta_gas %s (N %d, window %s); plane %+.3f" % (
    8.107 - r0, "%+.3f" % (8.107 - rg) if np.isfinite(rg) else "not matched", k, "%.2f" % w if np.isfinite(w) else "-", 8.107 - (a + b * m + c * fg)))
alt = [dg[0], 8.107 - rg, dg[2]] if (len(dg) == 3 and np.isfinite(rg)) else []
if alt: P("    median Delta_gas with it: %+.3f" % np.median(alt))
P("")
P("FMZ1 addendum 1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
open(os.path.join(HERE, "fmz1_gas_SAB.out" if SAB else "fmz1_gas.out"), "w").write("\n".join(L) + "\n")
