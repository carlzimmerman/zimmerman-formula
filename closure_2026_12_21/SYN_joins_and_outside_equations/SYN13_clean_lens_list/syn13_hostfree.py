#!/usr/bin/env python3
"""SYN13 information row, added after the words (DEPARTURES.md D1): the 40,667 host-free lenses (LTP1 / SLS1). (1) How many have a blank galaxy that breaks the host-free rule (at least 0.3 dex heavier in baryons, inside R_h, |dchi| < 230 Mpc)?
(2) RAW11's HF230 row with stored and refilled neighbour counts. Sets no word. python3 -B syn13_hostfree.py -> syn13_hostfree.out"""
import os, sys, io, contextlib
HERE = os.path.dirname(os.path.abspath(__file__)); sys.argv = ["x", "A"]; g = {"__file__": os.path.join(HERE, "syn13_model.py"), "__name__": "m"}
exec(compile(open(g["__file__"]).read(), "syn13_model.py", "exec"), g); np, I, X, REPO = g["np"], g["I"], g["X"], g["REPO"]; OUT = []; say = lambda s: (print(s, flush=True), OUT.append(s))
s = open(os.path.join(g["ISOD"], "iso1_nb.py")).read(); N = {"__file__": os.path.join(g["ISOD"], "iso1_nb.py"), "__name__": "n"}
with contextlib.redirect_stdout(io.StringIO()): exec(compile(s[:s.index("# ---------------- (a) the isolation flag")], "iso1_nb.py", "exec"), N)
H = N["fits"].open(os.path.join(N["DATA"], "KiDS_DR4_brightsample_LePhare.fits"), memmap=True); B = np.array(H[1].data["MASS_BEST"], "f8") + .15; ln = N["ln"]; hf = np.load(os.path.join(N["EVID"], "hostfree.npz"))["dmin"] >= 230.
i = np.flatnonzero(hf); chi, z, Mg = ln["chi"][i], ln["z"][i], ln["Mgal"][i]; Rh = np.minimum(3., np.sqrt(N["G"] * Mg * N["Msun"] / 1e-15) / N["Mpc"]); ang = Rh / (chi / (1 + z)); x = N["unitvec"](ln["ra"][i], ln["dec"][i])
def share(w0, w1, blank=True):
    lM = B if blank else N["lM_"]; k = np.flatnonzero((N["r_"] < 20) & (N["z_"] >= .02) & (N["z_"] <= .8) & (B > 7) & ((~(N["lM_"] > 7)) if blank else (N["lM_"] > 7))); t = N["cKDTree"](N["unitvec"](N["ra_"][k], N["dec_"][k])); ck = N["DC"](N["z_"][k]); m = N["mgal_of"](lM[k]); o = np.zeros(len(i), bool)
    for j, q in enumerate(t.query_ball_point(x, 2 * np.sin(ang / 2))):
        q = np.asarray(q, int); d = np.abs(ck[q] - chi[j]) if len(q) else np.zeros(0); o[j] = np.any((d >= w0) & (d < w1) & (m[q] > 10 ** .3 * Mg[j])) if len(q) else False
    return o.mean()
say(f"host-free lenses {len(i):,}: counted galaxies that break the rule {share(0, 230, False):.4f} (known answer, about 0); blank galaxies that break it {share(0, 230):.3f}; the same blanks 300 to 530 Mpc away {share(300, 530):.3f}")
a = open(os.path.join(HERE, "syn13_partA.py")).read(); A = {"__file__": os.path.join(HERE, "syn13_partA.py"), "__name__": "a"}; sys.argv = ["a"]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(a[:a.index("nan = {}")], "syn13_partA.py", "exec"), A)
MO = {}
for t in ("old_HF", "fill_HF"):
    NS = I["build"](g["nbf"](t), hf)
    for f in g["FOOTS"]: MO[t, f] = NS["assemble"](NS["components"]("B", f, 3, "central", "R6cX"), a="a1", cF=.013)
b = a[a.index("    p = os.path.join(RD, \"raw\""):a.index("    SR = grp(R, rb")]
for lab in ("K1000", "LEGACY"):
    A["lab"] = lab; exec(compile("if 1:\n" + b, "a", "exec"), A); al = np.ones(len(A["rb"]), bool); NP = A["NP"]
    r = A["G"]["cell_reps"](dict(SL={"x": A["grp"](A["L"], A["lb"], A["lp"], hf)}, SR={"x": A["grp"](A["R"], A["rb"], A["rp"], al)}, NLp=A["cnt"](A["lb"], A["lp"], hf), NRp=A["cnt"](A["rb"], A["rp"], al), KG=A["KG"]), "x", True, True); C = A["G"]["jk_cov"](r)
    for f in g["FOOTS"]:
        for t in ("old_HF", "fill_HF"): q = A["grade_S"](MO[t, f], r[0], C); say(f"  {lab} {f:9s} {t:8s} " + " ".join(f"{y} {q[y]['logA']:+.3f} ({q[y]['nsig']:+.1f})" for y in A["GR"]) + f" | chi2 {q['chi2']:.1f} {'PASS' if q['pass_'] else 'FAIL'}; RAW11 stored chi2 {A['REF'][f'{lab}|HF230|{f}']['grade']['chi2']:.1f}")
open(os.path.join(HERE, "syn13_hostfree.out"), "w").write("\n".join(OUT) + "\nInformation only; sets no word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
