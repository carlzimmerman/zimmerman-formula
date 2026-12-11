#!/usr/bin/env python3
"""FDP1 (3a) (FROZEN_CRITERIA.md, criteria d8fe4b59a8): galaxy-galaxy lensing at 1 Mpc and beyond (G11a) with Model U and
the depleted field: every body (lens and neighbour) keeps U's charge Mph(min(x, x_ta)) inside r_ta and gives up the extra
M_b (Mph(x_ta) - X) from a uniform shell r_ta < r < R_d, R_d = r_ta (1 + |f - 1| Delta_ta / (rho_f |D|))^(1/3), with D,
rho_f at z 0.3 from fdp1.json (the consistent z rule). Brackets tight (D = 1) and wide (2 R_d). FXG11 A2's harness
(fxg11_a2.py up to its K0, which runs fxg11.py's prefix) exec'd read-only; nothing of FXG11's is written.
    nice -n 15 python3 -I -B fdp1_g11a.py -> fdp1_g11a.json / .out
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import os, sys, io, math, json, contextlib, resource, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
FX = os.path.join(REPO, "closure_2026_12_10", "FXG11_g11a_fix"); T0 = time.time()
import tempfile
SCR = os.path.join(tempfile.mkdtemp(prefix="fdp1_"), "fxg11_prefix_dump")   # the borrowed prefix's save() writes here, never in FXG11's folder
SRC = open(os.path.join(FX, "fxg11_a2.py")).read()
assert SRC.count("'OUTTAG = \"fxg11_a2\"'") == 1
SRC = SRC.replace("'OUTTAG = \"fxg11_a2\"'", "'OUTTAG = \"" + SCR + "\"'", 1)
CUT = SRC.index("# ======================================================================== K0")
# fxg11_a2's own prefix (it reads fxg11.py and execs fxg11.py's prefix); its save() would write fxg11_a2.json: redirected.
A = {"__file__": os.path.join(FX, "fxg11_a2.py"), "__name__": "fdp1_a2_prefix"}
argv0, sys.argv = sys.argv, [A["__file__"]]
with contextlib.redirect_stdout(io.StringIO()): exec(compile(SRC[:CUT], A["__file__"], "exec"), A)
sys.argv = argv0
np = A["np"]; NS, node, rM_of, M3_base, EDG, NE, shell_frac, Mph = (A[k] for k in ("NS", "node", "rM_of", "M3_base", "EDG", "NE", "shell_frac", "Mph"))
g_krr, g_S, dK, CK, gsum, gline, GROUPS, FOOTS, bld, U2 = (A[k] for k in ("g_krr", "g_S", "dK", "CK", "gsum", "gline", "GROUPS", "FOOTS", "bld", "U2"))
NSP = A["NSP"]
# no file of FXG11 may be written: make every save() in the borrowed namespaces a no-op
for ns in (A, NSP):
    if "save" in ns: ns["save"] = lambda *a, **k: None

OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
RES = dict(lane="FDP1 (3a)", criteria="d8fe4b59a8", checks={}, cells={}, words={},
           note="Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
def save():
    RES["peak_rss_GB"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30; RES["wall_s"] = time.time() - T0
    json.dump(RES, open(os.path.join(HERE, "fdp1_g11a.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, "fdp1_g11a.out"), "w").write("\n".join(OUT) + "\n")
def chk(name, ok, **kw):
    RES["checks"][name] = dict(ok=bool(ok), **kw); P(f"  CHECK {name}: {'PASS' if ok else 'FAIL'} {kw}")

FD = json.load(open(os.path.join(HERE, "fdp1.json")))
A2J = json.load(open(os.path.join(FX, "fxg11_a2.json")))["A2"]
DTA = 11.81
SH = dict(on=False, mode="primary", sign=1.0, f=None)
def M3_fdp(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if U2["mode"] is None or not str(sup).startswith("R6"): return M3_base(f, Mb, z, k, sup, mult, t1)
    p = node(f, "c", math.log10(Mb)); rM = rM_of(f, Mb); xta = p["xta"]; X = p["X"]; rta = xta * rM
    m = U2.get("m"); fac = float(Mph(xta)) / X; dM = Mb * (float(Mph(xta)) - X)
    if SH["on"]:
        b = FD["budget"][f"z|{f}"]["rows"]["0.3"]; Dz = 1.0 if SH["mode"] == "tight" else b["D"]
        Rd = rta * (1 + abs(fac - 1) * DTA / (b["rho_f"] * max(abs(Dz), 1e-6))) ** (1 / 3)
        if SH["mode"] == "wide": Rd = 2 * Rd
    def M(r):
        x = np.asarray(r, float) / rM; out = Mb * (1.0 + Mph(np.minimum(x, xta)))
        if m is not None:
            e = EDG * rta; out = out + Mb * X * sum(m[j] * shell_frac(r, e[j], e[j + 1]) for j in range(NE) if m[j] != 0.0)
        if SH["on"]:
            out = out - SH["sign"] * dM * shell_frac(r, rta, Rd)
        return out
    return M
NS["M3_formB"] = M3_fdp

def grade(f, tag, **u):
    v1 = bld(f, "W1", mode="U", **u); v0 = bld(f, "W0", mode="U", **u); o = {}
    for nm, v, gr in (("KRR W1 (registered)", v1, "krr"), ("KRR W0", v0, "krr"), ("raw K1000 D7 W1", v1, "raw"), ("raw K1000 D7 W0", v0, "raw")):
        g = g_krr(v) if gr == "krr" else g_S(v, dK, CK); o[nm] = gsum(g)
        o[nm]["group_words"] = {k: ("PASSES" if g[k]["pass_"] else "FAILS") for k in GROUPS}
        o[nm]["G1M"] = dict(word=o[nm]["group_words"]["G1M"], **{kk: g["G1M"][kk] for kk in g["G1M"] if isinstance(g["G1M"][kk], (int, float, bool))})
        P(f"  [{f}] {tag} | {nm}: {gline(g)} -> {'PASSES' if g['pass_'] else 'FAILS'}")
    return o

P("FDP1 (3a): G11a with Model U and the depleted field. Information only; adopts nothing; changes no gate word.")
for f in FOOTS:
    SH.update(on=False); base = grade(f, "U, no shell (K0)")
    ref = A2J[f"U|{f}"]["KRR W1 (registered)"]["chi2"]; rel = abs(base["KRR W1 (registered)"]["chi2"] / ref - 1)
    chk(f"K0_U|{f}", rel <= 1e-6, chi2=base["KRR W1 (registered)"]["chi2"], ref=ref, rel=rel)
    RES["cells"][f"U|{f}"] = base
    for mode in ("primary", "tight", "wide"):
        SH.update(on=True, mode=mode, sign=1.0); RES["cells"][f"U+depletion {mode}|{f}"] = grade(f, f"U + depletion ({mode})"); save()
    SH.update(on=True, mode="primary", sign=-1.0); mu_ = grade(f, "MUTATE shell sign flipped")
    c1, c2 = mu_["KRR W1 (registered)"]["chi2"], RES["cells"][f"U+depletion primary|{f}"]["KRR W1 (registered)"]["chi2"]
    chk(f"MUTATE_sign_bites|{f}", abs(c1 - c2) > 1e-6, mutate_chi2=c1, primary_chi2=c2)
    u = np.array(A2J[f"U+a0|{f}"]["u"]); Dm = np.eye(NE) - np.eye(NE, k=-1); m3 = Dm @ u
    SH.update(on=False); ka = grade(f, "U + (a0), no shell", m=m3)
    ra = A2J[f"U+a0|{f}"]["KRR W1 (registered)"]["chi2"]; rela = abs(ka["KRR W1 (registered)"]["chi2"] / ra - 1)
    chk(f"K0_Ua0|{f}", rela <= 1e-6, chi2=ka["KRR W1 (registered)"]["chi2"], ref=ra, rel=rela)
    SH.update(on=True, mode="primary", sign=1.0); RES["cells"][f"U+a0+depletion primary|{f}"] = grade(f, "U + (a0) + depletion (primary)", m=m3)
    SH.update(on=False)
    reg = RES["cells"][f"U+depletion primary|{f}"]["KRR W1 (registered)"]; reg0 = base["KRR W1 (registered)"]
    RES["words"][f] = dict(G11a="PASSES" if reg["row_pass"] else "FAILS", G1M=reg["group_words"]["G1M"], chi2=reg["chi2"],
                           G11a_without_depletion="PASSES" if reg0["row_pass"] else "FAILS", G1M_without_depletion=reg0["group_words"]["G1M"])
    P(f"WORD [{f}] G11a with the depleted field (registered KRR W1): {RES['words'][f]['G11a']} (chi2 {reg['chi2']:.2f}); "
      f"G1M {RES['words'][f]['G1M']}; without the depletion: {RES['words'][f]['G11a_without_depletion']}, G1M {RES['words'][f]['G1M_without_depletion']}")
    save()
P(f"\nFDP1 (3a) done ({time.time() - T0:.0f} s, peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2 ** 30:.2f} GB).")
save()
sys.exit(0 if all(c["ok"] for c in RES["checks"].values()) else 1)
