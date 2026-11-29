#!/usr/bin/env python3
"""FRD1 grader, frozen with the prediction (PREDICTION.md, "Grading rule"). Run ONLY when FRIDA II rotation curves exist.
  python3 frd1_grade.py DATA.csv        (columns: galaxy,R_kpc,V_kms,eV_kms,i_deg,ei_deg,D_Mpc,eD_Mpc)
      V_kms must be FRIDA II's circular speed (asymmetric-drift corrected) when they give one.
  python3 frd1_grade.py --mock          (known answers: law-made data HOLDS; Newton-made data FAILS LOW; law x 0.5 FAILS LOW)
Writes nothing unless DATA.csv is given (then frd1_grade.out). Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, math, csv
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
import io, contextlib
src = open(os.path.join(HERE, "frd1.py")).read(); src = src[:src.index("RES = dict(lane=")]
F = {"__file__": os.path.join(HERE, "frd1.py"), "__name__": "frd1_lib"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src, "frd1.py", "exec"), F)   # frd1's known answers run silently
assert not F["KAFAIL"], F["KAFAIL"]
T2, ML, EACT, FOOTS, curve, outer_mask = F["T2"], F["ML"], F["EACT"], F["FOOTS"], F["curve"], F["outer_mask"]
I_MIN, SIG_FLOOR, Z_GAL, Z_MEAN_HOLD, Z_MEAN_FAIL, N_MIN = 35.0, 0.05, 3.0, 2.0, 3.0, 4

def pred(nm, ft, f, ml="central", ea="central", he=None):
    kw = {} if he is None else dict(he=he)
    R, vl, vn = curve(nm, ft, ml, ea, "actual", f, **kw)
    return R, vl, vn

def grade(data, ft, model="law", shift_i=0.0, ml="central", ea="central", he=None, shiftD=0.0, drop=()):
    per = {}
    for nm, d in data.items():
        if nm in drop or nm not in T2: continue
        i = d["i"] + shift_i * d["ei"]
        if i < I_MIN: continue
        D = d["D"] + shiftD * d["eD"]; f = D / T2[nm][0]
        R, vl, vn = pred(nm, ft, f, ml, ea, he)
        vm = vl if model == "law" else vn
        Rd, Vd, eVd = d["R"], d["V"] * math.sin(math.radians(d["i"])) / math.sin(math.radians(i)), d["eV"]
        m = (Rd >= T2[nm][7] * f - 1e-9) & (Rd <= R[-1] + 1e-9)
        if m.sum() < 2: continue
        Vobs = float(np.mean(Vd[m])); eobs = float(math.sqrt(np.sum(eVd[m] ** 2)) / m.sum())
        Vp = float(np.mean(np.interp(Rd[m], R, vm)))
        # frozen prediction width: half the ln-span over the M/L x e_act x distance corners at this distance
        cs = []
        for a in ML:
            for b in EACT:
                for s in (-1, 0, 1):
                    fD = (D + s * d["eD"]) / T2[nm][0]; Rr, vv, nn = pred(nm, ft, fD, a, b, he)
                    cs.append(float(np.mean(np.interp(Rd[m] * fD / f, Rr, vv if model == "law" else nn))))
        sp = max(0.5 * math.log(max(cs) / min(cs)), SIG_FLOOR)
        si = math.radians(d["ei"]) / math.tan(math.radians(i))
        sig = math.sqrt(si ** 2 + (eobs / Vobs) ** 2 + sp ** 2)
        lq = math.log(Vobs / Vp); z = lq / sig
        sreq = math.sin(math.radians(i)) * Vobs / Vp
        per[nm] = dict(Q=Vobs / Vp, z=z, sig=sig, i_req=(math.degrees(math.asin(sreq)) if sreq <= 1 else float("nan")),
                       label="AGREES" if abs(z) <= 2 else ("LOW" if z < 0 else "HIGH"))
    n = len(per)
    if n < N_MIN: return dict(word="NO POWER (fewer than four graded galaxies)", per=per, n=n)
    w = np.array([1 / p["sig"] ** 2 for p in per.values()]); x = np.array([math.log(p["Q"]) for p in per.values()])
    mu = float((w * x).sum() / w.sum()); chi2 = float((w * (x - mu) ** 2).sum()); sm = math.sqrt(1 / w.sum()) * math.sqrt(max(1.0, chi2 / (n - 1)))
    nlo = sum(p["z"] < -Z_GAL for p in per.values()); nhi = sum(p["z"] > Z_GAL for p in per.values()); nout = sum(abs(p["z"]) > Z_GAL for p in per.values())
    if abs(mu) > Z_MEAN_FAIL * sm or nlo >= 3 or nhi >= 3:
        side = "LOW" if (mu < 0 if abs(mu) > Z_MEAN_FAIL * sm else nlo >= 3) else "HIGH"
        word = f"FAILS ON FRIDA ({side})"
    elif abs(mu) <= Z_MEAN_HOLD * sm and nout <= 1:
        word = "HOLDS ON FRIDA"
    else:
        word = "TENSION ON FRIDA"
    return dict(word=word, per=per, n=n, mean_lnQ=mu, sig_mean=sm, chi2=chi2, n_low3=nlo, n_high3=nhi)

def run(data, out):
    for ft in FOOTS:
        main = grade(data, ft); newt = grade(data, ft, model="newton")
        frag = []
        for lab, kw in (("i+1sigma", dict(shift_i=1)), ("i-1sigma", dict(shift_i=-1)), ("M/L low", dict(ml="low")), ("M/L high", dict(ml="high")),
                        ("e_act 0", dict(ea="none")), ("e_act 0.05", dict(ea="high")), ("helium 1.36", dict(he=1.36)),
                        ("D+1sigma", dict(shiftD=1)), ("D-1sigma", dict(shiftD=-1)), ("drop AGC 242019", dict(drop=("AGC 242019",)))):
            if grade(data, ft, **kw)["word"].split(" (")[0] != main["word"].split(" (")[0]: frag.append(lab)
        word = main["word"] + (f"; FRAGILE ({', '.join(frag)})" if frag else "")
        if main["word"].startswith("HOLDS") and newt["word"].startswith("HOLDS"): word = "NO POWER (Newton also holds)"
        out(f"[{ft}] LAW: {word}   (n {main['n']}, mean ln Q {main.get('mean_lnQ', float('nan')):+.3f} +- {main.get('sig_mean', float('nan')):.3f})")
        out(f"[{ft}] NEWTON TWIN: {newt['word']}")
        for nm, p in main["per"].items():
            out(f"[{ft}]   {nm}: Q {p['Q']:.3f} z {p['z']:+.2f} ({p['label']}); inclination that would reconcile: {p['i_req']:.1f} deg")

def mock(kind):
    data = {}
    for nm in T2:
        R, vl, vn = pred(nm, "canonical", 1.0)
        V = vl if kind == "law" else (vn if kind == "newton" else 0.5 * vl)
        data[nm] = dict(R=R, V=V.copy(), eV=np.full_like(V, 3.0), i=float(T2[nm][4]), ei=float(T2[nm][5]), D=T2[nm][0], eD=T2[nm][1])
    return data

if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "--mock":
        ok = True
        for kind, want in (("law", "HOLDS"), ("newton", "FAILS ON FRIDA (LOW)"), ("half", "FAILS ON FRIDA (LOW)")):
            g = grade(mock(kind), "canonical"); hit = g["word"].startswith(want); ok &= hit
            print(f"mock {kind:6s}: {g['word']}  [{'PASS' if hit else 'FAIL'}; expected {want}]")
        print("MOCK KNOWN ANSWERS", "PASS" if ok else "FAIL"); sys.exit(0 if ok else 1)
    rows = list(csv.DictReader(open(sys.argv[1]))); data = {}
    for r in rows:
        d = data.setdefault(r["galaxy"], dict(R=[], V=[], eV=[], i=float(r["i_deg"]), ei=float(r["ei_deg"]), D=float(r["D_Mpc"]), eD=float(r["eD_Mpc"])))
        d["R"].append(float(r["R_kpc"])); d["V"].append(float(r["V_kms"])); d["eV"].append(float(r["eV_kms"]))
    for d in data.values():
        for k in ("R", "V", "eV"): d[k] = np.array(d[k])
    L = []
    def out(s): print(s); L.append(s)
    run(data, out)
    open(os.path.join(HERE, "frd1_grade.out"), "w").write("\n".join(L) + "\n")
