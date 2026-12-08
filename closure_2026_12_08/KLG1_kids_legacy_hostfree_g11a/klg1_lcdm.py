#!/usr/bin/env python3
"""KLG1 LCDM beside (KLG1_CRITERIA.md section 5, information row): LFX1's LCDM G11a chain (lfx1_g11a.py, sha256-checked)
on HF230, graded on this lane's own data form and covariance (klg1_own_<label>.npz, written by klg1_grade.py).
LFX1's source is executed in two verbatim slices: (1) ISO1's definitions and K0(a), KRR1's committed LCDM CENTRAL chi^2
on the SLS1 counts; (2) the LCDM model family L0-L6 with K0(a'), the rebuilt L0 against KRR1's M3_lcdm. The only change
of input: the harness is built as HFG1 built HF230, ISO1's build(sls1_nb.npz, HF230 mask), in place of LFX1's
build(iso1_nb_iso.npz, all lenses). The physics (SHMR, c(M), truncation, neighbour terms, two-halo) is LFX1's, unchanged.
The grade is KRR1's as HFG1 re-implements it (hfg1.py's grade(), sha256-checked), with the covariance as an argument.
  nice -n 17 python3 -I -B klg1_lcdm.py --label K1000|LEGACY   -> klg1_lcdm_<label>.out / .json
Run K1000 first (before the download) to fix the reference number. LCDM's component is LCDM's halo; cold dark energy is
a gravitating field component, never a particle. Footings never pooled. kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import argparse, hashlib, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2 as CHI2

ap = argparse.ArgumentParser(); ap.add_argument("--label", required=True, choices=("K1000", "LEGACY")); ARGS = ap.parse_args(); LABEL = ARGS.label
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar"); OUTD = os.path.join(DATA, "klg1_kids_legacy")
ISO = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection")
KRRD = os.path.join(REPO, "closure_2026_11_24", "KRR1_kids_large_radius_reread")
LFX = os.path.join(REPO, "closure_2026_12_08", "LFX1_like_for_like_fail_ledger", "lfx1_g11a.py")
LFX_SHA = "e611583ee1992d96a688b5cf1bc5c5f1204536763def9abc8ecec653889bcf92"
HFG = os.path.join(REPO, "closure_2026_12_04", "HFG1_host_free_g11a_own_errors", "hfg1.py")
HFG_SHA = "4a85f0ffb174edeb6a124775b55fd815a4b4710d01229be698daed737e33cf86"
MUT = False; STEM = f"klg1_lcdm_{LABEL}"; T0 = time.time(); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
RES = dict(lane="KLG1", row="G11a LCDM beside (information)", label=LABEL, checks={}, runs={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1); RES["log"] = LOG
    json.dump(RES, open(os.path.join(HERE, STEM + ".json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else float(o))
    open(os.path.join(HERE, STEM + ".out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
FOOTS = ["canonical", "alt"]
def src_checked(path, sha):
    raw = open(path, "rb").read()
    if hashlib.sha256(raw).hexdigest() != sha: P(f"{os.path.basename(path)} sha256 differs from the frozen value: NOT RUN."); finish(2)
    return raw.decode()
LSRC = src_checked(LFX, LFX_SHA); HSRC = src_checked(HFG, HFG_SHA)
def sl(S, a, b):
    assert S.count(a) == 1 and S.count(b) == 1, (a, b); i = S.index(a); return S[i:S.index(b, i)]

# ---------------- LFX1 slice 1 (verbatim): ISO1's definitions, K0(a) on the SLS1 counts
exec(compile(sl(LSRC, "# ---------------- ISO1's definitions", "# ---------------- ISO1's inputs"), LFX, "exec"), globals())
if not ok_k0:                                          # LFX1 checks ok_k0 after its ISO1-inputs block, which is not run here
    P("K0(a) failed: NOT RUN."); RES["words"] = {f: "NOT RUN" for f in FOOTS}; finish(1)

# ---------------- the one swapped input: HF230's build, as HFG1 built it
dmin = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"]
HF230 = dmin >= 230.0; assert int(HF230.sum()) == 40667
NS = D["build"](OLD_NB, HF230); GROUPS, FOOTS = NS["GROUPS"], NS["FOOTS"]
RES["checks"]["KRR1_KA_build_HF230"] = bool(NS["KA_OK"]); P(f"HF230 build (sls1_nb.npz, 40,667 lenses): KRR1 KA1-KA5 {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
if not NS["KA_OK"]: RES["words"] = {f: "NOT RUN" for f in FOOTS}; finish(1)

# ---------------- LFX1 slice 2 (verbatim): LCDM model family, K0(a')
exec(compile(sl(LSRC, "# ---------------- LCDM model family", "def show(tag, g):"), LFX, "exec"), globals())

# ---------------- grade: hfg1.py's grade() (verbatim), on this lane's own D and C
GIDX = NS["GIDX"]; ALLIDX = NS["ALLIDX"]
exec(compile(sl(HSRC, "def grade(model, d, C, Cg_override=None):", "def fz(v):"), HFG, "exec"), globals())
OWN = np.load(os.path.join(OUTD, f"klg1_own_{LABEL}.npz")); DV = OWN["D"]; CV = OWN["C"]
def show(tag, g):
    P(f"  {tag}: " + " ".join(f"{gg} {math.log10(g[gg]['A']) if g[gg]['A'] > 0 else float('nan'):+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
      + f" | chi2 {g['chi2']:.1f}/{g['n']} p {g['p']:.2g} -> {'PASS' if g['pass_'] else 'FAIL'}")
VARS = [("L0 primary: KRR1's comparator (Moster13 + Duffy08, NFW cut at R200c)", {}),
        ("L1 SHMR on Chabrier-convention mass (IMF bracket in baryons only)", dict(chab=True)),
        ("L2 Behroozi 2013 SHMR", dict(shmr="B")),
        ("L3 Dutton & Maccio 2014 c(M)", dict(conc="DM")),
        ("L4 NFW cut at 2 R200c", dict(trunc=2.0)),
        ("L5 SHMR scatter 0.15 dex, HMF slope -0.9", dict(scat=True)),
        ("L6 neighbours inside the lens's R200c carry baryons only", dict(nb_in_bary=True))]
BASE = dict(V)
for f in FOOTS:
    ws = {}
    for lab, ch in VARS:
        V.clear(); V.update(BASE); V.update(ch); _cache.clear()
        tag = f"{lab.split()[0]}|{f}"; P(f"[{tag}] {lab}")
        outs, cc = NS["corner_set"]("L", f, 2); r = {}
        for nm in ("UNCORRECTED", "CENTRAL", "FAVOURABLE", "a2 (two-halo), central c"):
            g = grade(np.asarray(outs[nm], float), DV, CV); r[nm] = g; show(nm, g)
        r["fav_choice"] = outs["_fav_choice"]
        ws[tag.split("|")[0]] = word_of(r); r["word"] = ws[tag.split("|")[0]]; RES["runs"][tag] = r
        P(f"  word: {r['word']}  [{time.time() - T0:.0f} s]")
    w0 = ws["L0"]; frag = sorted(k for k, w in ws.items() if w != w0)
    RES["words"][f] = w0 + ("" if not frag else " (FRAGILE: " + ", ".join(f"{k} {ws[k]}" for k in frag) + ")")
    P(f"WORD G11a LCDM on HF230 [{LABEL}|{f}] (information): {RES['words'][f]}")
V.clear(); V.update(BASE)
P(f"done [{time.time() - T0:.0f} s]. Information row; changes no word. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
