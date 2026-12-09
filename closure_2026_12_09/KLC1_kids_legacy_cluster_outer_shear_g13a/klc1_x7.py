#!/usr/bin/env python3
"""KLC1 measurement chain (KLC1_CRITERIA.md section 3): X7's own scripts executed from their committed source text with only
input/output paths substituted, plus two named edits (THELI_INT filled with 0 when the catalogue lacks it; DRRx written).
Outputs go to the given dirs (this lane's folder or session scratch), never into X7's or X2's folders.
    klc1_x7.py extract  --cat FITS --cache CDIR --out ODIR
    klc1_x7.py psf      --cache CDIR --out ODIR
    klc1_x7.py measure  --cache CDIR --out ODIR --scratch SDIR [--zcut 0.3]
    klc1_x7.py build    --out ODIR --scratch SDIR --set SETDIR        # align to ZN4's 326, write the three files' npz parts
    klc1_x7.py analysis --set SETDIR                                    # x7_analysis_results.json into SETDIR (X2 npz redirected)
    klc1_x7.py variant  --set SETDIR --kind LEAK0|RANDOFF|XNULL --new NEWDIR
    klc1_x7.py plant    --set SETDIR --pred JOBJSON --new NEWDIR [--rot R]   # K1 plant (R = -1: noise-free)
    klc1_x7.py k0       --set SETDIR                                    # compare a set with the committed files
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing."""
import os, sys, json, shutil, builtins, io, hashlib
os.environ["MallocMediumZone"] = "0"
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); REB = os.path.join(REPO, "rebuild_2026_10_22")
X7D = os.path.join(REB, "X7_cluster_core_significance"); X2D = os.path.join(REB, "X2_cluster_outskirts")
X7NPZ = os.path.join(X7D, "x7_measure_percluster.npz"); X7AJ = os.path.join(X7D, "x7_analysis_results.json"); X2NPZ = os.path.join(X2D, "x2_replay_percluster.npz")
A = sys.argv[1:]; CMD = A[0]
def arg(k, d=None): return os.path.abspath(A[A.index(k) + 1]) if (k in A and k not in ("--zcut", "--kind", "--rot", "--scale")) else (A[A.index(k) + 1] if k in A else d)
def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()
def src(name): return open(os.path.join(X7D, name)).read()
def sub(T, a, b, n=1):
    assert T.count(a) == n, (a, T.count(a)); return T.replace(a, b)
def run_text(T, fake_file, argv):
    """exec a script text as __main__ with __file__ = fake_file; returns its exit code."""
    sys.argv = [fake_file] + argv; g = {"__file__": fake_file, "__name__": "__main__"}
    try: exec(compile(T, fake_file, "exec"), g); return 0, g
    except SystemExit as e: return (e.code if isinstance(e.code, int) else 1), g
def redirect(m):
    _o = builtins.open
    def op(f, *a, **k):
        if isinstance(f, (str, bytes, os.PathLike)):
            p = os.path.abspath(os.fsdecode(f))
            if p in m: f = m[p]
        return _o(f, *a, **k)
    builtins.open = op; io.open = op
if CMD == "extract":
    cat, cdir, odir = arg("--cat"), arg("--cache"), arg("--out"); os.makedirs(odir, exist_ok=True)
    T = src("x7_extract.py")
    T = sub(T, 'HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))', f'HERE = {odir!r}; REPO = {REPO!r}')
    T = sub(T, 'F = os.path.join(REPO, "..", "_external_data", "kids_lensing_zsplit", "KiDS_DR4.1_ugriZYJHKs_SOM_gold_WL_cat.fits")', f'F = {cat!r}')
    T = sub(T, 'ti = np.asarray(rec["THELI_INT"][ok]).astype(np.int32)', 'ti = (np.asarray(rec["THELI_INT"][ok]).astype(np.int32) if "THELI_INT" in rec.dtype.names else np.zeros(int(ok.sum()), np.int32))')
    rc, _ = run_text(T, os.path.join(odir, "x7_extract.py"), [cdir]); print(f"KLC1 extract exit {rc} (E1 needs F1's cache, not given: E1 FAIL is expected; K0 is end to end)"); sys.exit(0)
if CMD == "psf":
    cdir, odir = arg("--cache"), arg("--out"); os.makedirs(odir, exist_ok=True)
    T = sub(src("x7_psf_regression.py"), 'HERE = os.path.dirname(os.path.abspath(__file__))', f'HERE = {odir!r}')
    rc, _ = run_text(T, os.path.join(odir, "x7_psf_regression.py"), [cdir]); print(f"KLC1 psf exit {rc}"); sys.exit(rc)
if CMD == "measure":
    cdir, odir, sdir = arg("--cache"), arg("--out"), arg("--scratch"); zc = A[A.index("--zcut") + 1] if "--zcut" in A else None
    os.makedirs(odir, exist_ok=True); os.makedirs(sdir, exist_ok=True)
    T = src("x7_measure.py")
    T = sub(T, 'HERE = os.path.dirname(os.path.abspath(__file__)); REB = os.path.dirname(HERE); REPO = os.path.dirname(REB)', f'HERE = {odir!r}; REB = {REB!r}; REPO = {REPO!r}')
    T = sub(T, 'D=ar("t", "D"), E=ar("t", "E"),', 'D=ar("t", "D"), E=ar("t", "E"), DRRx=ar("x", "DRR"),')
    if zc: T = sub(T, 'keep = (zs > zl + 0.2) & (zs <= ZBMAX)', f'keep = (zs > zl + {float(zc)!r}) & (zs <= ZBMAX)')
    rc, _ = run_text(T, os.path.join(odir, "x7_measure.py"), [cdir, sdir]); print(f"KLC1 measure exit {rc} (on a catalogue other than KiDS-1000, M1 against X2's npz FAILS by construction)"); sys.exit(0)
if CMD == "build":
    odir, sdir, setd = arg("--out"), arg("--scratch"), arg("--set"); os.makedirs(setd, exist_ok=True)
    C7 = np.load(X7NPZ); C2 = np.load(X2NPZ); M = np.load(os.path.join(odir, "x7_measure_percluster.npz")); XE = np.load(os.path.join(sdir, "x7_measure_extras.npz"))
    names = [str(x) for x in C7["name"]]; mn = [str(x) for x in M["name"]]; idx = {n: i for i, n in enumerate(mn)}
    have = np.array([n in idx for n in names]); src_i = np.array([idx.get(n, 0) for n in names])
    Mg = np.asarray(C7["Mgas500"], float); T3 = np.digitize(Mg, np.quantile(Mg, [1/3, 2/3]))
    out7 = {}
    for k in C7.files:
        if k in ("name", "ra", "dec", "z", "Mgas500", "M500", "hkeys", "hx", "LKPcoef"):
            out7[k] = M[k] if k == "LKPcoef" else C7[k]
            continue
        v = np.array(M[k])[src_i]; fill = 1e9 if k in ("E", "Ex") else 0
        v[~have] = fill; out7[k] = v.astype(C7[k].dtype)
    v = np.array(M["DRRx"])[src_i]; v[~have] = 0; out7["DRRx"] = v
    np.savez_compressed(os.path.join(setd, "x7_measure_percluster.npz"), **out7)
    out2 = {}
    for k in C2.files:
        out2[k] = C2[k] if k in ("name", "ra", "dec", "z", "Mgas500", "MgL", "MgH", "R500", "off_deg", "hkeys") else out7[k].astype(C2[k].dtype)
    np.savez_compressed(os.path.join(setd, "x2_replay_percluster.npz"), **out2)
    ex = {"name": C7["name"]}
    for k in ("P", "rot"):
        v = np.array(XE[k])[src_i]; v[~have] = 0; ex[k] = v
    v = np.array(XE["rpos"])[src_i]; v[~have] = np.nan; ex["rpos"] = v
    np.savez(os.path.join(setd, "x7_measure_extras.npz"), **ex)
    shutil.copy(os.path.join(odir, "x7_psf_regression_results.json"), os.path.join(setd, "x7_psf_regression_results.json"))
    info = dict(n326_measured=int(have.sum()), n326_dropped=[n for n, h in zip(names, have) if not h], m3_measured=int(have[T3 == 2].sum()), m3_total=int((T3 == 2).sum()),
                m3_dropped=[n for n, h, t in zip(names, have, T3) if t == 2 and not h], extra_measured_not_in_326=len(set(mn) - set(names)), m3_edges=np.quantile(Mg, [1/3, 2/3]).tolist())
    json.dump(info, open(os.path.join(setd, "set_info.json"), "w"), indent=1); print("KLC1 build:", json.dumps(info)); sys.exit(0)
if CMD == "analysis":
    setd = arg("--set"); redirect({X2NPZ: os.path.join(setd, "x2_replay_percluster.npz")})
    T = src("x7_analysis.py")
    T = sub(T, 'HERE = os.path.dirname(os.path.abspath(__file__)); REB = os.path.dirname(HERE); REPO = os.path.dirname(REB)', f'HERE = {setd!r}; REB = {REB!r}; REPO = {REPO!r}')
    rc, _ = run_text(T, os.path.join(setd, "x7_analysis.py"), [setd]); print(f"KLC1 analysis exit {rc} (K0 there reproduces X2's KiDS-1000 JSON: FAILS by construction on another catalogue)"); sys.exit(0)
def copy_set(setd, newd):
    os.makedirs(newd, exist_ok=True)
    for f in ("x7_analysis_results.json", "x7_psf_regression_results.json", "set_info.json"): shutil.copy(os.path.join(setd, f), os.path.join(newd, f))
    return dict(np.load(os.path.join(setd, "x7_measure_percluster.npz"))), dict(np.load(os.path.join(setd, "x2_replay_percluster.npz")))
def save_set(newd, s7, s2, note):
    np.savez_compressed(os.path.join(newd, "x7_measure_percluster.npz"), **s7); np.savez_compressed(os.path.join(newd, "x2_replay_percluster.npz"), **s2)
    json.dump(note, open(os.path.join(newd, "variant.json"), "w"), indent=1)
if CMD == "variant":
    setd, newd, kind = arg("--set"), arg("--new"), A[A.index("--kind") + 1]; s7, s2 = copy_set(setd, newd)
    if kind == "LEAK0": s7["leakP"] = np.zeros_like(s7["leakP"])
    elif kind == "RANDOFF":
        for s in (s7, s2): s["D"] = s7["Draw"].copy() if "Draw" in s7 else None
        s7["Dx"] = s7["Drawx"].copy(); s2["Dx"] = s7["Drawx"].copy()
    elif kind == "XNULL":
        s7["D"] = s7["Dx"].copy(); s2["D"] = s2["Dx"].copy(); s7["leakP"] = np.zeros_like(s7["leakP"])
    else: raise SystemExit("unknown kind")
    save_set(newd, s7, s2, dict(kind=kind, base=os.path.basename(setd))); print(f"KLC1 variant {kind} written"); sys.exit(0)
if CMD == "plant":
    setd, newd, pj = arg("--set"), arg("--new"), arg("--pred"); r = int(A[A.index("--rot") + 1]) if "--rot" in A else -1
    J = json.load(open(pj)); pred = {h: J["cells"]["canonical"][h]["G-OUT-M3"]["pred"] for h in ("h0672", "h0686")}
    if "--scale" in A:   # D4: the grader's template scale, read from the noise-free plant job: A_plantN / pred per h cell
        JN = json.load(open(os.path.abspath(A[A.index("--scale") + 1]))); pred = {h: pred[h] * pred[h] / JN["cells"]["canonical"][h]["G-OUT-M3"]["meas"] for h in pred}
    wd = newd + "_work"; os.makedirs(wd, exist_ok=True)
    for f in ("x7_measure_percluster.npz", "x7_psf_regression_results.json", "x7_measure_extras.npz"): shutil.copy(os.path.join(setd, f), os.path.join(wd, f))
    redirect({X2NPZ: os.path.join(setd, "x2_replay_percluster.npz")})
    T = src("x7_analysis.py")
    T = sub(T, 'HERE = os.path.dirname(os.path.abspath(__file__)); REB = os.path.dirname(HERE); REPO = os.path.dirname(REB)', f'HERE = {wd!r}; REB = {REB!r}; REPO = {REPO!r}')
    T = T[:T.index("# ============================================================== leakage coefficients")]
    rc, g = run_text(T, os.path.join(wd, "x7_analysis.py"), [wd]); PM, DAT, XE = g["PM"], g["DAT"], g["XE"]
    s7, s2 = copy_set(setd, newd); HI = {"h0672": 1, "h0686": 2}; HXI = {"h0672": 0, "h0686": 1}
    for hk in ("h0672", "h0686"):
        B = DAT[hk]["B"]; sig = pred[hk] * PM[("C*", "canonical", hk)] / B[None, :]
        noise = 0.0 if r < 0 else np.asarray(XE["rot"][:, HXI[hk], r, 0, :], float)
        D = sig + noise; s7["D"][:, HI[hk]] = D; s2["D"][:, HI[hk]] = D
    s7["leakP"] = np.zeros_like(s7["leakP"]); shutil.rmtree(wd, ignore_errors=True)
    save_set(newd, s7, s2, dict(kind="PLANT", rot=r, pred_canonical=pred, base=os.path.basename(setd))); print(f"KLC1 plant rot {r} pred {pred} written"); sys.exit(0)
if CMD == "k0":
    setd = arg("--set"); C7 = np.load(X7NPZ); C2 = np.load(X2NPZ); S7 = np.load(os.path.join(setd, "x7_measure_percluster.npz")); S2 = np.load(os.path.join(setd, "x2_replay_percluster.npz"))
    rep = {}; ok = True
    for lab, C, S in (("x7", C7, S7), ("x2", C2, S2)):
        for k in C.files:
            a, b = C[k], S[k]
            if a.dtype.kind in "fi":
                sc = max(float(np.max(np.abs(a))), 1e-300); d = float(np.max(np.abs(a - b))) / sc; good = a.shape == b.shape and d <= 1e-9
            else: d = None; good = a.shape == b.shape and all(str(x) == str(y) for x, y in zip(a.ravel(), b.ravel()))
            rep[f"{lab}:{k}"] = dict(rel=d, ok=bool(good)); ok &= bool(good)
    json.dump(dict(ok=ok, fields=rep), open(os.path.join(HERE, "klc1_k0_npz.json"), "w"), indent=1)
    print("KLC1 K0 npz:", "PASS" if ok else "FAIL", {k: v for k, v in rep.items() if not v["ok"]}); sys.exit(0 if ok else 1)
raise SystemExit("unknown command")
