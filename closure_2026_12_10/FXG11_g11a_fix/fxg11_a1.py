#!/usr/bin/env python3
"""FXG11 A1 (AMENDMENT_A1_CRITERIA.md, committed alone first): V1 the own-halo ESD ceiling, V2 the per-bin extra charge
the data demand, V3 which derived quantity scales that way. Reuses fxg11.py's prefix (harness, patch, K0) verbatim,
outputs redirected.   nice -n 15 python3 -I -B fxg11_a1.py -> fxg11_a1.json / .out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED."""
import os, sys, math
HERE = os.path.dirname(os.path.abspath(__file__))
SRC = open(os.path.join(HERE, "fxg11.py")).read().replace('OUTTAG = "fxg11"', 'OUTTAG = "fxg11_a1"', 1)
CUT = SRC.index("# ======================================================================== ARM (b1)")
NSP = {"__file__": os.path.join(HERE, "fxg11.py"), "__name__": "fxg11_a1"}
sys.argv = [NSP["__file__"]]
exec(compile(SRC[:CUT], NSP["__file__"], "exec"), NSP)
np, P, save, RES, chk = NSP["np"], NSP["P"], NSP["save"], NSP["RES"], NSP["chk"]
NS, node, M3_base, build, lin, BASE, FOOTS, BINS, Linv, ALL, dB21, g_krr, gline, gsum, rM_of, RR0 = (NSP[k] for k in (
    "NS", "node", "M3_base", "build", "lin", "BASE", "FOOTS", "BINS", "Linv", "ALL", "dB21", "g_krr", "gline", "gsum", "rM_of", "RR0"))
from scipy.optimize import nnls
RES["A1"] = {}
def Mph(x): return math.sqrt(0.25 + x * x) - 0.5

def lens_info(f):
    out = []
    for b in BINS:
        lgm = b["lmG_med"] + 0.095 + b["fe"] * NS["FIMF"]["central"]; Mb = 10 ** lgm; p = node(f, "c", lgm); rM = rM_of(f, Mb)
        out.append(dict(lgMb=lgm, Mb=Mb, X=p["X"], xta=p["xta"], rta=p["xta"] * rM, rM=rM))
    return out

# ================= V1
P("\n===== V1 the own-halo ceiling: ESD(own rule-6 profile) / ESD(point mass), median lens per bin, B21 radii")
for f in FOOTS:
    L = lens_info(f); V = []; holds = True; mut_holds = True
    for i, l in enumerate(L):
        M3 = M3_base(f, l["Mb"], 0.2, 3, "R6cX")
        e_own = NS["esd_at"](M3, RR0)
        e_pt = NS["esd_at"](lambda r, M=l["Mb"] * (1 + l["X"]): np.full_like(np.asarray(r, float), M), RR0)
        e_ptX = NS["esd_at"](lambda r, M=l["Mb"] * l["X"]: np.full_like(np.asarray(r, float), M), RR0)
        r1, rX, rm = e_own / e_pt, e_own / e_ptX, e_own / (0.9 * e_pt)
        far = RR0 >= 1.2 * l["rta"]
        ok = bool(np.all(np.abs(r1[far] - 1) <= 1e-3) and np.all(r1 <= 1.001)) if far.any() else bool(np.all(r1 <= 1.001))
        okm = bool(np.all(np.abs(rm[far] - 1) <= 1e-3) and np.all(rm <= 1.001)) if far.any() else bool(np.all(rm <= 1.001))
        holds &= ok; mut_holds &= okm
        V.append(dict(r_ta=l["rta"], ratio_1pX=r1, ratio_X=rX, n_far=int(far.sum()), holds=ok))
        P(f"  [{f}] bin {i + 1} (log M_b {l['lgMb']:.3f}, r_ta {l['rta']:.3f} Mpc, X {l['X']:.2f}): own/point(1+X) at R = "
          + " ".join(f"{R:.3g}:{x:.4f}" for R, x in zip(RR0, r1)) + f" | max {r1.max():.5f} | at R >= 1.2 r_ta ({far.sum()} radii): {'HOLDS' if ok else 'fails'}")
        P(f"      own/point(X M_b) at 1.409 Mpc: {np.interp(np.log(1.409), np.log(RR0), rX):.5f}")
    # the stack: base component with the point layout
    word = "CEILING HOLDS" if holds else "CEILING FAILS"
    RES["A1"][f"V1|{f}"] = dict(per_bin=V, word=word, mutate_0p9_word="CEILING HOLDS" if mut_holds else "CEILING FAILS")
    P(f"  [{f}] V1 WORD: {word}; MUTATE (point mass x 0.9): {'CEILING HOLDS (mutant not caught)' if mut_holds else 'CEILING FAILS (bites)'}")
save()

# stack-level check: base component of the rule-6 build vs a point-mass build ((1+X) M_b, every body)
M3_save = NS["M3_formB"]
def M3_point(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if not str(sup).startswith("R6"): return M3_save(f, Mb, z, k, sup, mult, t1)
    X = node(f, "c", math.log10(Mb))["X"]; return lambda r, M=Mb * (1 + X): np.full_like(np.asarray(r, float), M)
for f in FOOTS:
    cl0 = build(f)[0]; NS["M3_formB"] = M3_point
    try: clp = build(f)[0]
    finally: NS["M3_formB"] = M3_save
    b0 = lin(np.concatenate([c["base"] for c in cl0])); bp = lin(np.concatenate([c["base"] for c in clp]))
    rr = (b0 / bp).reshape(4, 15); RES["A1"][f"V1_stack|{f}"] = rr
    for i in range(4): P(f"  [{f}] stack base / point-stack, bin {i + 1}: " + " ".join(f"{R:.3g}:{x:.4f}" for R, x in zip(RR0, rr[i])))
save()

# ================= V2
P("\n===== V2 extra charge per bin (q_b X M_b, uniform in 0.8-1.0 r_ta), fitted to G11a")
for f in FOOTS:
    v0 = lin(BASE[f]); m = np.zeros(11); m[5] = 1.0; c1 = lin(build(f, mode="A", m=m)[1]) - v0
    m[5] = 2.0; c2 = lin(build(f, mode="A", m=m)[1]) - v0
    rel = float(np.max(np.abs(c2 - 2 * c1)) / np.max(np.abs(c1))); chk(f"A1_linearity|{f}", rel <= 1e-9, rel=rel)
    cols = []
    for b in range(4):
        msk = np.zeros(60); msk[b * 15:(b + 1) * 15] = 1.0; cols.append(c1 * msk)
    B = np.array(cols).T; A_ = Linv @ B[ALL]; y = Linv @ (dB21[ALL] - v0[ALL])
    qpl = np.array([0.5, 0.3, 0.2, 0.1]); ypl = Linv @ (B @ qpl)[ALL]; qr, _ = nnls(A_, ypl)
    chk(f"A1_K1|{f}", float(np.max(np.abs(qr - qpl))) <= 1e-6, got=qr)
    qn, _ = nnls(A_, y); qf = np.linalg.lstsq(A_, y, rcond=None)[0]
    L = lens_info(f); lg = np.array([l["lgMb"] for l in L]); out = {}
    for tag, q in (("q >= 0", qn), ("q free", qf)):
        g = g_krr(v0 + B @ q); s = float(np.polyfit(lg, np.log10(np.maximum(1 + q, 1e-6)), 1)[0])
        out[tag] = dict(q=q, slope=s, grade=gsum(g))
        P(f"  [{f}] {tag}: q per bin {np.round(q, 3).tolist()} (extra charge = q X M_b = {np.round(q * L[0]['X'], 1).tolist()} M_b); slope d log(1+q)/d log M_b {s:+.3f}")
        P(f"      {gline(g)}")
    RES["A1"][f"V2|{f}"] = out
    # V3
    qq = out["q >= 0"]["q"]; s = out["q >= 0"]["slope"]; cand = {}
    vals = {"(i) Mph(x_ta)/X": [Mph(l["xta"]) / l["X"] for l in L], "(ii) x_ta": [l["xta"] for l in L], "(iii) X": [l["X"] for l in L]}
    for k, v in vals.items():
        v = np.array(v, float); sk = float(np.polyfit(lg, np.log10(v), 1)[0])
        same = (np.sign(sk) == np.sign(s)) and (sk != 0.0) and (0.5 <= v[0] / (1 + qq[0]) <= 2.0)
        cand[k] = dict(values=v, slope=sk, word="SAME DIRECTION" if same else "DIFFERENT")
        P(f"  [{f}] V3 {k}: per bin {np.round(v, 4).tolist()}, log-slope {sk:+.4f} (demand {s:+.3f}) -> {cand[k]['word']}")
    RES["A1"][f"V3|{f}"] = cand; save()
P("A1 done. Information only; adopts nothing; changes no gate word.")
save()
