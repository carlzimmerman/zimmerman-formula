#!/usr/bin/env python3
"""GLX1 K1 (FROZEN_CRITERIA.md section 6): Astra's pair regrade on RAW11's raw-KiDS stack, rebuilt.
(a) midpoint: RAW11's D7 information row (raw11_info.py's chain: W10 against ISO1's R6cX model with W10's own recount,
    CENTRAL-D, GRADE-S) must reproduce Astra's `midpoint` numbers (D7_as_published; RAW11_D8_reweighted with D8's
    random reweighting as raw11_grade.py applies it).
(b) pair-weighted: the same model averaged over each radial bin with GLX1's own pair weights from the staged pair
    counts NN: per mass bin, the pair density in ln R inside bin j is the power law through the neighbouring bins' NN.
    Tolerance: every group logA within 0.005 dex and chi2 within 1.0 of Astra's `pairweighted`.
Also beside (information): GLX1's forced layouts graded the same way on the raw stack.
The 2.7 GB stage files are memory-mapped member by member (stored npz), one variant at a time.
    nice -n 15 python3 -I -B glx1_k1.py   -> glx1_k1.json / .out.   Adopts nothing; kappa = 1/2 and 5.41 FITTED."""
import json, math, os, sys, time, zipfile
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
RAWD = os.path.join(REPO, "closure_2026_12_09", "RAW11_g11a_raw_kids"); ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection")
AST = json.load(open(os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_10", "MUT2", "audit_astra_2026_12_09", "kids_pair_regrade", "raw11_w10_pair_regrade.json")))
T0 = time.time(); LOG = []; RES = dict(lane="GLX1", stage="K1", checks={}, rows={})
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)
def save():
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "glx1_k1.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (float(o) if isinstance(o, (np.floating, np.integer)) else str(o)))
    open(os.path.join(HERE, "glx1_k1.out"), "w").write("\n".join(LOG) + "\n")

# ---------------- RAW11's grader pieces (as raw11_info.py takes them)
GSRC = open(os.path.join(RAWD, "raw11_grade.py")).read()
part1 = GSRC[:GSRC.index("# ---------------- K-model2")]
part2 = GSRC[GSRC.index("def load_stage(label):"):GSRC.index("for f in FOOTS:\n    fi = FOOTS.index(f); d = float(")]
GNS = {"__file__": os.path.join(RAWD, "raw11_grade.py"), "__name__": "raw11_grade_lib"}
exec(compile(part1 + "\n" + part2, "raw11_grade.py", "exec"), GNS); GNS["LOG"] = LOG
grade_S, jk_cov, NPATCH, GROUPS = GNS["grade_S"], GNS["jk_cov"], GNS["NPATCH"], GNS["GROUPS"]

# ---------------- the record's model through GLX1's joint grid (glx1_core.py's machinery up to its K0 block)
CSRC = open(os.path.join(HERE, "glx1_core.py")).read(); CC = {"__file__": os.path.join(HERE, "glx1_core.py"), "__name__": "glx1_core_lib"}
_a = sys.argv; sys.argv = [CC["__file__"]]
exec(compile(CSRC[:CSRC.index("# ================= K0 and the ladder (step 1)")], CC["__file__"], "exec"), CC); sys.argv = _a
NS, LAY, comps, asm, reduce, RF, WF, NK, REDG, RR0 = (CC[k] for k in ("NS", "LAY", "comps", "asm", "reduce", "RF", "WF", "NK", "REDG", "RR0"))
assert np.allclose(RR0, GNS["RR"]), "B21 radii"

# ---------------- memory-mapped npz members
def member(path, name):
    z = zipfile.ZipFile(path); info = z.getinfo(name + ".npy"); assert info.compress_type == zipfile.ZIP_STORED
    with open(path, "rb") as fh:
        fh.seek(info.header_offset); hdr = fh.read(30); nlen = int.from_bytes(hdr[26:28], "little"); elen = int.from_bytes(hdr[28:30], "little")
        off = info.header_offset + 30 + nlen + elen; fh.seek(off)
        ver = np.lib.format.read_magic(fh); shape, fo, dt = (np.lib.format.read_array_header_1_0 if ver == (1, 0) else np.lib.format.read_array_header_2_0)(fh); doff = fh.tell()
    return np.memmap(path, dtype=dt, mode="r", offset=doff, shape=shape, order="F" if fo else "C")
def small(path, name):
    return np.array(member(path, name))

FOOTS = ("canonical", "alt")
for lab in ("K1000", "LEGACY"):
    sp = os.path.join(RAWD, "raw", f"raw11_stage_{lab}.npz")
    V = [str(x) for x in small(sp, "VARS")]; v = V.index("A|0.2|pt|none")
    lb, rb, lp, rp, KG = small(sp, "lbin"), small(sp, "rbin"), small(sp, "patch"), small(sp, "rpatch"), float(small(sp, "KG2SUN"))
    Lm, Rm = member(sp, "L"), member(sp, "Rn"); P(f"[{lab}] L {Lm.shape} Rn {Rm.shape}; variant {V[v]}  [{time.time() - T0:.0f} s]")
    Lv = np.array(Lm[v]); Rv = np.array(Rm[v]); del Lm, Rm
    def grp(arr, bins, patches):
        ok = bins >= 0; idx = bins[ok] * NPATCH + patches[ok]; out = np.zeros((arr.shape[0], 4 * NPATCH, 15))
        for k in range(arr.shape[0]):
            for j in range(15): out[k, :, j] = np.bincount(idx, weights=arr[k][ok][:, j], minlength=4 * NPATCH)
        return out.reshape(arr.shape[0], 4, NPATCH, 15)
    SL = grp(Lv, lb, lp); SR = grp(Rv, rb, rp); del Lv, Rv
    NLp = np.bincount(lb[lb >= 0] * NPATCH + lp[lb >= 0], minlength=4 * NPATCH).reshape(4, NPATCH).astype(float)
    NRp = np.bincount(rb * NPATCH + rp, minlength=4 * NPATCH).reshape(4, NPATCH).astype(float)
    hl = np.stack([NLp[:, :NPATCH // 2].sum(1), NLp[:, NPATCH // 2:].sum(1)], 1); hr = np.stack([NRp[:, :NPATCH // 2].sum(1), NRp[:, NPATCH // 2:].sum(1)], 1)
    fac = (hl / hl.sum(1, keepdims=True)) / (hr / hr.sum(1, keepdims=True))
    fp = np.concatenate([np.repeat(fac[:, :1], NPATCH // 2, 1), np.repeat(fac[:, 1:], NPATCH // 2, 1)], 1)
    DATA = {}
    for dk, (SRx, NRx) in (("D7_as_published", (SR, NRp)), ("RAW11_D8_reweighted", (SR * fp[None, :, :, None], NRp * fp))):
        ST = dict(SL={"x": SL}, SR={"x": SRx}, NLp=NLp, NRp=NRx, KG=KG); reps = GNS["cell_reps"](ST, "x", True, True); DATA[dk] = (reps[0], jk_cov(reps))
    # pair weights from the lens pairs NN (key 3), stacked per mass bin
    NN = SL[3].sum(1)                                                                   # (4, 15)
    lnc = 0.5 * (np.log(REDG[:-1]) + np.log(REDG[1:])); PMs = []
    for b in range(4):
        n = np.maximum(NN[b], 1e-30); ln = np.log(n); M = np.zeros((15, 15 * NK))
        for j in range(15):
            jl, jh = max(j - 1, 0), min(j + 1, 14); s = (ln[jh] - ln[jl]) / (lnc[jh] - lnc[jl])        # d ln(dN/dlnR) / d lnR
            x = np.log(RF[j * NK:(j + 1) * NK]); w = WF[j * NK:(j + 1) * NK] * np.exp(s * (x - lnc[j])); M[j, j * NK:(j + 1) * NK] = w / w.sum()
        PMs.append(M)
        RES["rows"][f"{lab}|slopes_bin{b + 1}"] = [float((np.log(max(NN[b][min(j + 1, 14)], 1e-30)) - np.log(max(NN[b][max(j - 1, 0)], 1e-30))) / (lnc[min(j + 1, 14)] - lnc[max(j - 1, 0)])) for j in range(15)]
    P(f"[{lab}] pair-density log slopes (bin 1): {np.round(RES['rows'][f'{lab}|slopes_bin1'], 2).tolist()}")
    def pair_reduce(vec):
        vv = np.asarray(vec).reshape(4, -1)[:, 15:]; return np.concatenate([PMs[b] @ vv[b] for b in range(4)])
    for f in FOOTS:
        LAY.update(name="C0", scale=1.0); cc = comps("B", f, 3, "R6cX"); vC = asm(cc["central"], "a1", 0.013)
        mid, pw = reduce(vC, "LIN"), pair_reduce(vC)
        for dk, (d, C) in DATA.items():
            for nm, m in (("midpoint", mid), ("pairweighted", pw)):
                g = grade_S(m, d, C); a = AST[lab][dk][f][nm]; RES["rows"][f"{lab}|{dk}|{f}|{nm}"] = g
                dl = max(abs(g[k]["logA"] - a[k]["logA"]) for k in GROUPS); dc = abs(g["chi2"] - a["chi2"])
                if nm == "midpoint": ok = abs(g["chi2"] / a["chi2"] - 1) <= 1e-6 and dl <= 1e-6
                else: ok = dl <= 0.005 and dc <= 1.0
                RES["checks"][f"K1{'a' if nm == 'midpoint' else 'b'}|{lab}|{dk}|{f}"] = dict(chi2=g["chi2"], astra_chi2=a["chi2"], max_dlogA=dl, dchi2=dc, pass_=bool(ok))
                P(f"  K1{'a' if nm == 'midpoint' else 'b'} [{lab}|{dk}|{f}|{nm}] " + " ".join(f"{k} {g[k]['logA']:+.3f}({a[k]['logA']:+.3f})" for k in GROUPS)
                  + f" | chi2 {g['chi2']:.2f} (Astra {a['chi2']:.2f}); max dlogA {dl:.1e} -> {'PASS' if ok else 'FAIL'}")
        # information: GLX1's forced layouts on the raw stack, D7 data, pair weights
        d, C = DATA["D7_as_published"]
        for nm in ("C5r", "C5u", "C5s"):
            LAY.update(name=nm); ccx = comps("B", f, 3, "R6cX")
            for nb in ("a1", "a2"):
                g = grade_S(pair_reduce(asm(ccx["central"], nb, 0.013)), d, C); RES["rows"][f"{lab}|D7|{f}|{nm}|{nb}|pair"] = g
                P(f"  info [{lab}|D7|{f}|{nm}|{'C4a+' if nb == 'a2' else ''}{nm}|pair] " + " ".join(f"{k} {g[k]['logA']:+.3f}" for k in GROUPS) + f" | chi2 {g['chi2']:.1f}/{g['n']} -> {'PASS' if g['pass_'] else 'FAIL'}")
        g = grade_S(pair_reduce(asm(cc["central"], "a2", 0.013)), d, C); RES["rows"][f"{lab}|D7|{f}|C4a|pair"] = g
        P(f"  info [{lab}|D7|{f}|C4a on C0|pair] " + " ".join(f"{k} {g[k]['logA']:+.3f}" for k in GROUPS) + f" | chi2 {g['chi2']:.1f}/{g['n']} -> {'PASS' if g['pass_'] else 'FAIL'}")
        save()
    del SL, SR, DATA
P(f"done [{time.time() - T0:.0f} s]. Information only; adopts nothing.")
save()
