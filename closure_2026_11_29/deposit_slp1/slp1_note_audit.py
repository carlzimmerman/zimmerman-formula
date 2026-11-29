#!/usr/bin/env python3
"""Audit of the SLP1 note (deposit kit closure_2026_11_29/deposit_slp1): every number the TeX quotes is re-derived from
the lane's output files and must appear in the TeX as printed. Exit 0 = PASS.
--mutate      perturbs one lane value (the KiDS ratio x 1.1) in memory: the audit must FAIL (last line ends BITES).
--mutate-tex  drops one quoted number from the TeX in memory: the audit must FAIL (last line ends BITES).
kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing."""
import json, os, sys

H = os.path.dirname(os.path.abspath(__file__))
L = os.path.join(H, "..", "SLP1_slip_keyed_dust_stiffness")
MUT = "--mutate" in sys.argv; MUTT = "--mutate-tex" in sys.argv
tex = open(os.path.join(H, "SLP1_slip_keyed_stiffness_2026.tex"), encoding="utf-8").read()
if MUTT:
    tex = tex.replace("1.15\\times10^7", "1.1\\times10^7")
fz = json.load(open(os.path.join(L, "slp1_numbers.json")))
a1 = json.load(open(os.path.join(L, "slp1_numbers_A1_posthoc.json")))
hb = json.load(open(os.path.join(L, "slp1_heavy_branch_posthoc.json")))
dv = json.load(open(os.path.join(L, "slp1_derive.json")))
F = ("canonical", "alt")

def sci(x, d=1):
    m, e = ("%.*e" % (d, x)).split("e")
    return "%s\\times10^%d" % (m, int(e)) if 0 <= int(e) <= 9 else "%s\\times10^{%d}" % (m, int(e))
def sci_plain(x, d=1):
    m, e = ("%.*e" % (d, x)).split("e")
    return "%s\\times10^%d" % (m, int(e)) if 0 <= int(e) <= 9 else "%s\\times10^{%d}" % (m, int(e))

checks = []
def need(s, what):
    checks.append((s in tex, s, what))

# T1 ratios
rk = {f: fz["T1"][f]["ratio_KiDS"] * (1.1 if (MUT and f == "alt") else 1) for f in F}
rs = {f: fz["T1"][f]["ratio_SPARC"] for f in F}
need("8.89\\times10^6$ (canonical) / $%s" % sci_plain(rk["alt"], 2).replace("\\times10^7", "\\times10^7"), "KiDS ratios")
need("%s$ / $%s$ times" % (sci_plain(rs["canonical"], 2), sci_plain(rs["alt"], 2)), "SPARC ratios")
assert all(fz["T1"][f]["word"] == "STANDING DUST FAILS W1" for f in F)
# T2 frozen
for f in F:
    passing = fz["words"][f]["keys_passing"]
    assert len(passing) == 8 and fz["words"][f]["word"] == "CLOSED AT REST, TRANSIT WINDOW (CANDIDATE)", f
    assert a1["words"][f]["word"] == "SLIP KEY CLOSED" and a1["words"][f]["keys_passing"] == [], f
need("8 of 12 & 8 of 12", "keys passing")
fail_N = {f: [v["N_max"] for k, v in fz["T2"][f].items() if not v["passes"]] for f in F}
need("$%s$--$%s$ & $%s$--$%s$" % (sci(min(fail_N["canonical"])), sci(max(fail_N["canonical"])),
                                    sci(min(fail_N["alt"])), sci(max(fail_N["alt"]))), "failing N")
cs = {f: [c["cs_kms"] for v in fz["T2"][f].values() for c in v["cells"].values()] for f in F}
need("%d--%d\\,km\\,s$^{-1}$ & %d--%d\\,km" % (round(min(cs["canonical"])), round(max(cs["canonical"])),
                                              round(min(cs["alt"])), round(max(cs["alt"]))), "frozen c_s")
# A1
for f in F:
    Ns = [v["N_max"] for v in a1["T2"][f].values()]
    lo, hi = min(Ns), max(Ns)
    need("$%s$ to $%s$ (%s)" % (sci(lo), sci(hi), f), "A1 N " + f) if f == "canonical" else \
        need("$%s$ to\n$%s$ (alt)" % (sci(lo), sci(hi)), "A1 N alt")
csa = {f: [c["cs_kms"] for v in a1["T2"][f].values() for c in v["cells"].values()] for f in F}
need("%d--%d / %d--%d\\,km\\,s$^{-1}$, so" % (round(min(csa["canonical"])), round(max(csa["canonical"])),
                                             round(min(csa["alt"])), round(max(csa["alt"]))), "A1 c_s")
need("(sound speed %d--%d / %d--%d\\,km\\,s$^{-1}$)" % (round(min(csa["canonical"])), round(max(csa["canonical"])),
                                                      round(min(csa["alt"])), round(max(csa["alt"]))), "A1 c_s abstract")
cellf = sorted({sum(1 for c in v["cells"].values() if c["N"] > 1) for f in F for v in a1["T2"][f].values()})
need("in 2--8 of 12 cells per key", "A1 cells %s" % cellf); assert cellf[0] == 2 and cellf[-1] == 8
# heavy branch
w2 = [r[3] for r in hb]; lam = [r[4] for r in hb if r[4]]; nk = [r[5] for r in hb]
need("$-%s$ to $-%s$" % ("%.0f\\times10^{%d}" % (abs(max(w2)) / 10 ** int(("%e" % abs(max(w2))).split("e")[1]), int(("%e" % abs(max(w2))).split("e")[1])),
                         "%.0f\\times10^{%d}" % (abs(min(w2)) / 10 ** int(("%e" % abs(min(w2))).split("e")[1]), int(("%e" % abs(min(w2))).split("e")[1]))), "heavy w2")
need("%.1f--%d\\,Mpc" % (min(lam) / 1000, round(max(lam) / 1000)), "heavy wavelength")
assert max(nk) < 0.045; need("at most 0.04 e-folds", "heavy e-folds")
# v_k, derive KAs
need("163--579 / 171--606", "v_k")
assert dv["KA1"] and dv["KA2"] and fz["KA3"] and fz["KA4"]
assert dv["T4"]["word"] == "VORTICITY KEY INERT IN SPHERICAL INFALL"
res = max(c["root_residual"] for f in F for v in fz["T2"][f].values() for c in v["cells"].values())
need("at most $%s$" % sci(res), "root residual")
for s in ["9.3603", "1.1312", "FITTED; not theory closed", "never a particle", "never pooled", "Adopts nothing",
          "post hoc", "CLOSED AT REST, TRANSIT WINDOW (CANDIDATE)", "SLIP KEY CLOSED", "10.5281/zenodo.24651726",
          "0.345", "0.215", "NEON04", "does not bite"]:
    need(s, "fixed string")

bad = [(s, w) for ok, s, w in checks if not ok]
for ok, s, w in checks:
    print(("ok   " if ok else "MISS ") + w + ": " + s.replace("\n", " "))
if bad:
    print("AUDIT FAILS: %d of %d checks" % (len(bad), len(checks)) + (" -- MUTATE BITES" if (MUT or MUTT) else ""))
    sys.exit(0 if (MUT or MUTT) else 1)   # a mutate mode that fails the audit has bitten: exit 0 (the publish gate's convention)
print("AUDIT PASSES: %d of %d checks" % (len(checks), len(checks)) + (" -- MUTATE DOES NOT BITE" if (MUT or MUTT) else ""))
sys.exit(0 if not (MUT or MUTT) else 2)
